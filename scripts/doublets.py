#!/usr/bin/env python3
"""Run the two-seed PCR-wise scDblFinder workflow on UMI-filtered raw counts."""
import argparse
import os
from pathlib import Path
import sys
import tempfile

for thread_var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(thread_var, "2")

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


SEEDS = (111, 112)
CELL_FIELDS = ["sample_id", "total_counts", "n_genes_by_counts", "RT_barcode",
               "ligation_barcode", "pct_counts_is_ribosomal"]


def validate(adata, dbr, workers):
    if not 0 < dbr < 1 or workers < 1:
        raise ValueError("Expected 0 < dbr < 1 and at least one worker")
    if not adata.n_obs or not adata.n_vars:
        raise ValueError("No cells or genes after UMI filtering")
    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("Duplicate cell or gene identifiers")
    for key in CELL_FIELDS:
        if key not in adata.obs or adata.obs[key].isna().any():
            raise ValueError(f"Missing cell annotation: {key}")
    samples = adata.obs["sample_id"].astype(str)
    if (samples.str.strip() == "").any():
        raise ValueError("Empty sample_id")
    sizes = samples.value_counts()
    if (sizes < 2).any():
        raise ValueError(f"Too few cells to model PCR samples: {sizes[sizes < 2].to_dict()}")
    ribo = adata.var.get("is_ribosomal")
    if ribo is None or ribo.isna().any() or not pd.api.types.is_bool_dtype(ribo.dtype):
        raise ValueError("Expected a complete boolean var.is_ribosomal annotation")
    adata.var["is_ribosomal"] = ribo.to_numpy(dtype=bool)
    x = adata.X
    if not sparse.isspmatrix_csr(x) or not np.issubdtype(x.dtype, np.integer) or x.data.min(initial=0) < 0:
        raise ValueError("Expected raw nonnegative integer CSR counts in adata.X")
    if max(*x.shape, x.nnz) > np.iinfo(np.int32).max:
        raise ValueError("Matrix exceeds dgCMatrix's 32-bit indexing limit")
    x.sum_duplicates()
    x.eliminate_zeros()
    umi = np.asarray(x.sum(axis=1)).ravel()
    if (umi <= 0).any():
        raise ValueError("UMI-filtered cells must have positive counts")
    for key, expected in [("total_counts", umi), ("n_genes_by_counts", np.diff(x.indptr))]:
        if not np.array_equal(adata.obs[key].to_numpy(), expected):
            raise ValueError(f"Cell annotation {key} disagrees with raw X")


def fit(adata, dbr, workers):
    from rpy2 import robjects as ro
    from rpy2.robjects import numpy2ri
    from rpy2.robjects.conversion import localconverter

    # CSR cell rows are precisely the CSC columns needed by R. Keep all genes.
    x = adata.X
    run = ro.r(r"""
    function(x, i, p, dims, sample_ids, cell_ids, seeds, dbr, workers) {
      suppressPackageStartupMessages({
        library(Matrix)
        library(SingleCellExperiment)
        library(scDblFinder)
        library(BiocParallel)
      })
      counts <- new("dgCMatrix", Dim=as.integer(dims), x=as.numeric(x),
                    i=as.integer(i), p=as.integer(p), Dimnames=list(NULL, cell_ids))
      sce <- SingleCellExperiment(list(counts=counts))
      fits <- lapply(seeds, function(seed) {
        cat("Running scDblFinder seed", seed, "\n")
        set.seed(seed)
        fit <- scDblFinder(sce, samples=sample_ids, clusters=TRUE, dbr=dbr,
                           BPPARAM=MulticoreParam(workers=workers, RNGseed=seed))
        classes <- as.character(fit$scDblFinder.class)
        stopifnot(identical(colnames(fit), cell_ids),
                  all(classes %in% c("singlet", "doublet")))
        list(score=as.numeric(fit$scDblFinder.score), doublet=classes=="doublet")
      })
      list(scores=do.call(cbind, lapply(fits, "[[", "score")),
           calls=do.call(cbind, lapply(fits, "[[", "doublet")),
           version=as.character(packageVersion("scDblFinder")),
           biocparallel=as.character(packageVersion("BiocParallel")),
           r_version=R.version.string, dims=formals(scDblFinder)$dims,
           mode=eval(formals(scDblFinder)$multiSampleMode)[1])
    }
    """)
    with localconverter(ro.default_converter + numpy2ri.converter) as converter:
        data = converter.py2rpy(x.data.astype(np.float64, copy=False))
        indices = converter.py2rpy(x.indices.astype(np.int32, copy=False))
        ptr = converter.py2rpy(x.indptr.astype(np.int32, copy=False))
    result = run(data, indices, ptr, ro.IntVector(x.shape[::-1]),
                 ro.StrVector(adata.obs["sample_id"].astype(str).tolist()),
                 ro.StrVector(adata.obs_names.tolist()), ro.IntVector(SEEDS),
                 ro.FloatVector([dbr]), ro.IntVector([workers]))
    params = {
        "version": str(result.rx2("version")[0]),
        "BiocParallel_version": str(result.rx2("biocparallel")[0]),
        "R_version": str(result.rx2("r_version")[0]),
        "n_pcs": int(result.rx2("dims")[0]),
        "multiSampleMode": str(result.rx2("mode")[0]),
        "sample_key": "sample_id", "clusters": True,
        "doublet_rate": dbr, "doublet_rate_sd": "automatic",
        "n_input_genes": adata.n_vars,
        "parallel_backend": f"MulticoreParam({workers})",
        "random_seeds": list(SEEDS), "call_rule": "doublet_in_all_seeds",
    }
    return (np.array(result.rx2("scores"), dtype=float),
            np.array(result.rx2("calls"), dtype=bool), params)


def annotate(adata, scores, calls, params):
    shape = adata.n_obs, len(SEEDS)
    if (scores.shape != shape or calls.shape != shape or calls.dtype != bool
            or not np.isfinite(scores).all()):
        raise ValueError(f"Expected finite scores and boolean calls of shape {shape}")
    seed_fields = []
    for j, seed in enumerate(SEEDS):
        score_key = f"scDblFinder_score_seed_{seed}"
        call_key = f"predicted_doublet_seed_{seed}"
        adata.obs[score_key] = scores[:, j]
        adata.obs[call_key] = calls[:, j]
        seed_fields.extend([score_key, call_key])
    consensus = calls.all(axis=1)
    if consensus.all():
        raise ValueError("Both seeds called every cell a doublet. No singlets to retain.")
    adata.obs["scDblFinder_score"] = scores.mean(axis=1)
    adata.obs["scDblFinder_class"] = pd.Categorical(
        np.where(consensus, "doublet", "singlet"), categories=["singlet", "doublet"])
    adata.obs["predicted_doublet"] = consensus
    adata.uns["scDblFinder"] = params
    columns = CELL_FIELDS + ["scDblFinder_score", "scDblFinder_class", "predicted_doublet"]
    return adata.obs[columns + seed_fields].rename_axis("cell")


def summarize(cells):
    """All rates use post-UMI, pre-doublet cell counts as their denominator."""
    def row(scope, sample, group):
        keep = group.loc[~group["predicted_doublet"]]
        stats = {
            "scope": scope, "sample_id": sample, "n_cells": len(group),
            "n_doublets": len(group) - len(keep), "n_singlets": len(keep),
            "predicted_doublet_rate": group["predicted_doublet"].mean(),
            "mean_score": group["scDblFinder_score"].mean(),
            "median_score": group["scDblFinder_score"].median(),
        }
        for seed in SEEDS:
            stats[f"n_doublets_seed_{seed}"] = group[f"predicted_doublet_seed_{seed}"].sum()
        for prefix, frame in [("", group), ("singlet_", keep)]:
            stats[prefix + "umi_total"] = frame["total_counts"].sum()
            for label, key in [("umi", "total_counts"), ("genes", "n_genes_by_counts")]:
                stats[prefix + label + "_mean"] = frame[key].mean()
                stats[prefix + label + "_median"] = frame[key].median()
        return stats

    rows = [row("pcr", sid, group) for sid, group in cells.groupby("sample_id", observed=True)]
    rows.append(row("all", "ALL", cells))
    return pd.DataFrame(rows)


def save(adata, cells, matrix, output):
    import scanpy as sc

    metadata = dict(adata.uns["scDblFinder"], input_h5ad=str(matrix), n_cells=adata.n_obs,
                    n_samples=cells["sample_id"].nunique(), python_environment=sys.prefix)
    metadata["random_seeds"] = ", ".join(map(str, SEEDS))
    pd.Series(metadata, name="value").rename_axis("parameter").to_csv(
        output / "doublet_parameters.tsv", sep="\t")
    cells.to_csv(output / "doublet_calls.tsv.gz", sep="\t", compression="gzip")
    summarize(cells).to_csv(output / "doublet_summary.tsv", sep="\t", index=False)
    adata.write_h5ad(output / "adata_scored.h5ad", compression="gzip")
    keep = ~adata.obs["predicted_doublet"].to_numpy()
    singlets = adata[keep].copy()
    sc.pp.calculate_qc_metrics(singlets, qc_vars=["is_ribosomal"], percent_top=None, inplace=True)
    singlets.var["n_cells"] = singlets.var["n_cells_by_counts"]
    singlets.write_h5ad(output / "adata_singlets.h5ad", compression="gzip")
    print(f"Consensus doublets removed: {(~keep).sum()} of {len(cells)}. Singlets: {keep.sum()}")


def run(matrix, dbr, workers, out):
    if out.exists() or out.is_symlink():
        raise ValueError(f"Output path already exists: {out}")
    ad.settings.allow_write_nullable_strings = True
    adata = ad.read_h5ad(matrix)
    validate(adata, dbr, workers)
    sizes = adata.obs["sample_id"].astype(str).value_counts()
    print(f"scDblFinder: {adata.n_obs} cells, {len(sizes)} PCR samples, "
          f"{adata.n_vars} genes, dbr={dbr}, workers={workers}", flush=True)
    try:
        scores, calls, params = fit(adata, dbr, workers)
    except Exception as exc:
        raise RuntimeError(f"scDblFinder failed with clusters=TRUE and dbr={dbr}. "
                           f"Cells per PCR: {sizes.to_dict()}. {exc}") from exc
    cells = annotate(adata, scores, calls, params)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent, prefix=".doublets-") as tmp:
        staged = Path(tmp) / "outputs"
        staged.mkdir()
        save(adata, cells, matrix, staged)
        staged.rename(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", type=Path, required=True, help="UMI-filtered raw h5ad")
    parser.add_argument("--dbr", type=float, default=0.10, help="Expected doublet rate")
    parser.add_argument("--workers", type=int, default=4, help="BiocParallel workers")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.matrix, args.dbr, args.workers, args.out)
