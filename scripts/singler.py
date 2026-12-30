#!/usr/bin/env python3
"""Run notebook 07's Wilcoxon SingleR annotation on clustered scWPS singlets."""
import argparse
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


def write_query(adata, dest):
    if adata.raw is None or "gene_id" not in adata.raw.var:
        raise ValueError("Expected full-gene log-normalized .raw and .raw.var['gene_id']")
    if "X_umap" not in adata.obsm:
        raise ValueError("Expected X_umap from clustering")
    if "sample_id" not in adata.obs or adata.obs["sample_id"].isna().any():
        raise ValueError("Expected a sample_id for each cell")
    if "predicted_doublet" in adata.obs:
        calls = adata.obs["predicted_doublet"]
        if calls.isna().any() or not pd.api.types.is_bool_dtype(calls) or calls.any():
            raise ValueError("SingleR requires the clustered singlets, check predicted_doublet")
    genes = adata.raw.var["gene_id"]
    if not adata.n_obs or genes.isna().any() or not adata.raw.obs_names.equals(adata.obs_names):
        raise ValueError("Missing cells or inconsistent .raw identifiers")
    for name, ids in (("genes", pd.Index(genes)), ("cells", adata.obs_names)):
        labels = ids.astype(str)
        if not labels.is_unique or labels.str.contains(r"^\s*$|[\t\r\n]").any():
            raise ValueError(f"Expected unique, nonempty {name} without tabs or newlines")
        (dest / f"{name}.txt").write_text("\n".join(labels) + "\n")
    if not sparse.issparse(adata.raw.X):
        raise ValueError("Expected sparse full-gene log-normalized expression in .raw")
    query = adata.raw.X.tocsr()
    if not query.has_canonical_format:
        query = query.copy()
        query.sum_duplicates()
    if query.nnz > np.iinfo(np.int32).max:
        raise ValueError("Query exceeds the R dgCMatrix limit")
    if not np.isfinite(query.data).all() or np.any(query.data < 0):
        raise ValueError("Invalid expression in .raw")
    # A CSR matrix and its transposed CSC matrix share the same buffers.
    # Native arrays avoid a large Matrix Market text file and preserve precision.
    query.indices.astype("<i4", copy=False).tofile(dest / "indices")
    query.indptr.astype("<i4", copy=False).tofile(dest / "indptr")
    with (dest / "data").open("wb") as handle:
        for start in range(0, query.nnz, 2**20):
            query.data[start:start + 2**20].astype("<f8", copy=False).tofile(handle)


def save_annotations(adata, out, wormbase):
    ann = pd.read_csv(out / "singleR_cell_annotations.tsv", sep="\t", index_col="cell",
                      keep_default_na=False, na_values={"singleR_delta_next": ["NA", "NaN"]})
    # TSV uses object strings, while h5ad may store a pandas StringDtype index.
    if not np.array_equal(ann.index.astype(str), adata.obs_names.astype(str)):
        raise ValueError("SingleR cell IDs or order differ from the query")
    for key in ("singleR_label", "singleR_pruned_label"):
        if ann[key].isna().any() or ann[key].eq("").any():
            raise ValueError(f"Missing values in {key}")
        adata.obs[key] = pd.Categorical(ann[key])
    adata.obs["singleR_delta_next"] = ann["singleR_delta_next"].to_numpy(dtype=float)
    adata.obs["tissue"] = adata.obs["singleR_pruned_label"].copy()
    info = pd.read_csv(out / "singleR_input_summary.tsv", sep="\t").iloc[0]
    adata.uns["SingleR"] = {
        "annotation_level": "cell",
        "query_assay": "raw/X log-normalized full-gene matrix",
        "reference": str(info["reference"]),
        "reference_label": "tissue",
        "reference_samples": ["N2D1", "N2D1R", "N2OPD1"],
        "wormbase_id_file": str(wormbase.resolve()),
        "de_method": str(info["de_method"]),
        "excluded_gene_pattern": "^rp[ls]-",
        "version": str(info["SingleR_version"]),
        "tissue_source": "singleR_pruned_label, missing pruned labels become Unassigned",
        **{k: int(info[k]) for k in ["n_shared_genes", "n_excluded_rp", "n_eligible_genes",
                                      "n_markers", "n_workers", "random_seed"]},
    }
    tissue = adata.obs["tissue"]
    total = tissue.value_counts().rename_axis("tissue").rename("n_cells").to_frame()
    total["fraction"] = total["n_cells"] / adata.n_obs
    total.to_csv(out / "singleR_tissue_summary.tsv", sep="\t")
    by_sample = pd.crosstab(adata.obs["sample_id"], tissue)
    tab = by_sample.stack().rename("n_cells").reset_index()
    tab["fraction"] = tab["n_cells"] / tab.groupby("sample_id", observed=True)["n_cells"].transform("sum")
    tab.to_csv(out / "singleR_tissue_by_sample.tsv", sep="\t", index=False)
    ad.settings.allow_write_nullable_strings = True
    adata.write_h5ad(out / "adata_singleR_annotated.h5ad", compression="gzip")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", type=Path, required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--day1", type=Path, help="Extracted CAWA day-1 RNA RDS")
    source.add_argument("--reference", type=Path, help="Full CAWA Seurat RDS")
    parser.add_argument("--wormbase", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--out", type=Path, default=Path("singler"))
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    args.out.mkdir(parents=True, exist_ok=True)
    r = [Path(sys.prefix) / "bin/Rscript", "--vanilla", Path(__file__).with_suffix(".R")]
    with TemporaryDirectory(dir=args.out.parent, prefix=".singler-") as temp:
        temp = Path(temp)
        day1 = args.day1
        if args.reference:
            day1 = temp / "day1.rds"
            subprocess.run([*r, "extract", args.reference, day1], check=True)
        adata = ad.read_h5ad(args.matrix)
        write_query(adata, temp)
        subprocess.run([*r, "annotate", day1, args.wormbase, temp, args.out,
                        str(args.workers), args.matrix], check=True)
    save_annotations(adata, args.out, args.wormbase)
    print(f"Saved {adata.n_obs:,} annotated singlets in {args.out}")


if __name__ == "__main__":
    main()
