#!/usr/bin/env python3
"""Run notebook 05's joint Scanpy analysis on scWPS singlet counts."""
import argparse
from importlib.metadata import version
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


SEED = 111
TARGET_SUM = 1e4
N_HVG, MIN_CELLS = 2000, 3
N_COMPS, N_PCS, N_NEIGHBORS = 50, 30, 15
MIN_DIST, SPREAD = 0.1, 1.2
RESOLUTIONS = (0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.6, 2.0)
FIELDS = ["sample_id", "RT_barcode", "ligation_barcode", "total_counts",
          "n_genes_by_counts", "pct_counts_is_ribosomal"]


def validate(adata):
    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("Duplicate cell or gene identifiers")
    for field in FIELDS + ["predicted_doublet"]:
        if field not in adata.obs or adata.obs[field].isna().any():
            raise ValueError(f"Missing singlet metadata: {field}")
    calls = adata.obs["predicted_doublet"]
    if not pd.api.types.is_bool_dtype(calls) or calls.any():
        raise ValueError("Expected only singlets with boolean predicted_doublet=False")
    if not sparse.issparse(adata.X) or "log1p" in adata.uns:
        raise ValueError("Expected sparse raw counts in X")
    counts = adata.X.tocsr()
    values = counts.data
    if (np.any(values < 0) or not np.isfinite(values).all()
            or (not np.issubdtype(values.dtype, np.integer) and np.any(values != np.floor(values)))):
        raise ValueError("Expected finite nonnegative integer counts in X")
    counts.sum_duplicates()
    counts.eliminate_zeros()
    totals = np.asarray(counts.sum(axis=1)).ravel()
    if not np.array_equal(totals, adata.obs["total_counts"]) or (totals <= 0).any():
        raise ValueError("Expected positive counts matching obs.total_counts")
    if not np.array_equal(np.diff(counts.indptr), adata.obs["n_genes_by_counts"]):
        raise ValueError("Raw counts disagree with obs.n_genes_by_counts")
    if adata.n_obs <= N_COMPS:
        raise ValueError(f"Notebook PCA needs more than {N_COMPS} singlets, found {adata.n_obs}")
    adata.X = counts


def cluster(matrix, out, workers):
    if workers < 1:
        raise ValueError("Expected at least one worker")
    # Limit Numba before importing Scanpy, including its UMAP dependencies.
    os.environ["NUMBA_NUM_THREADS"] = str(workers)
    import scanpy as sc

    ad.settings.allow_write_nullable_strings = True
    sc.settings.n_jobs = workers
    sc.settings.verbosity = 2
    adata = ad.read_h5ad(matrix)
    validate(adata)
    n_loaded, n_genes = adata.shape
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=TARGET_SUM)
    sc.pp.log1p(adata)
    # Preserve all genes, including those removed below, for notebook 07's SingleR.
    adata.raw = adata
    sc.pp.filter_genes(adata, min_cells=MIN_CELLS)
    if adata.n_vars <= N_COMPS:
        raise ValueError(f"Notebook PCA needs more than {N_COMPS} genes detected in "
                         f"at least {MIN_CELLS} cells, found {adata.n_vars}")
    sc.pp.highly_variable_genes(adata, n_top_genes=N_HVG, flavor="seurat_v3", layer="counts")
    adata = adata[:, adata.var["highly_variable"].to_numpy()].copy()
    sc.tl.pca(adata, n_comps=N_COMPS, random_state=SEED)
    sc.pp.neighbors(adata, n_neighbors=N_NEIGHBORS, n_pcs=N_PCS, random_state=SEED)
    sc.tl.umap(adata, min_dist=MIN_DIST, spread=SPREAD, random_state=SEED)
    if not np.isfinite(adata.obsm["X_umap"]).all():
        raise ValueError("Nonfinite UMAP coordinates")

    rows = []
    coords = adata.obs[FIELDS].copy()
    coords[["UMAP_1", "UMAP_2"]] = adata.obsm["X_umap"]
    for resolution in RESOLUTIONS:
        key = "leiden_r" + str(resolution).replace(".", "_")
        sc.tl.leiden(adata, resolution=resolution, key_added=key, random_state=SEED,
                     flavor="igraph", n_iterations=2, directed=False)
        coords[key] = adata.obs[key]
        rows.append({"resolution": resolution, "cluster_key": key,
                     "n_clusters": coords[key].nunique(), "n_cells": adata.n_obs})

    adata.uns["preprocessing_and_cluster"] = {
        "input_h5ad": str(matrix), "singlets_only": True, "n_loaded": n_loaded,
        "n_singlets": adata.n_obs, "n_input_genes": n_genes, "target_sum": TARGET_SUM,
        "min_cells": MIN_CELLS, "n_top_genes": N_HVG, "n_hvgs": adata.n_vars,
        "hvg_flavor": "seurat_v3", "n_comps": N_COMPS, "n_pcs_neighbors": N_PCS,
        "n_neighbors": N_NEIGHBORS, "umap_min_dist": MIN_DIST, "umap_spread": SPREAD,
        "leiden_resolutions": list(RESOLUTIONS), "random_seed": SEED,
        "scanpy_version": version("scanpy"), "igraph_version": version("igraph"),
    }
    adata.uns["count_convention"] = (
        "X = log1p normalized HVGs, layers['counts'] = raw HVG counts, "
        "raw.X = log1p normalized expression for all input genes")
    out.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(out / "adata_clustered.h5ad", compression="gzip")
    pd.DataFrame(rows).to_csv(out / "cluster_summary.tsv", sep="\t", index=False)
    coords.to_csv(out / "umap.tsv", sep="\t", index_label="cell_id")
    print(f"Saved {adata.n_obs:,} singlets × {adata.n_vars:,} HVGs and {n_genes:,} genes in .raw")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=Path("cluster"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    try:
        cluster(args.matrix, args.out, args.workers)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
