#!/usr/bin/env python3
"""Summarize raw scWPS counts by cell and by PCR sample, without filtering."""
import gzip
from pathlib import Path
import re

import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


def _gene_groups(gtf, genes):
    """Use WS298 gene IDs, never gene-name prefixes. The groups can overlap."""
    annotations = {}
    attributes = re.compile(r'(?:^|;)[ \t]*(gene_id|gene_biotype|gene_type)\s+"([^"]+)"')
    opener = gzip.open if gtf.suffix == ".gz" else open
    with opener(gtf, "rt") as handle:
        for line in handle:
            if line.startswith("#") or "\tgene\t" not in line:
                continue
            fields = line.rstrip("\n").split("\t", 8)
            if fields[2] != "gene":
                continue
            attrs = dict(attributes.findall(fields[8]))
            gene = attrs.get("gene_id")
            kind = attrs.get("gene_biotype") or attrs.get("gene_type")
            if not gene or not kind or gene in annotations:
                raise ValueError(f"Invalid or duplicate gene in {gtf}: {gene}")
            annotations[gene] = (fields[0] in {"MtDNA", "chrM", "MT"},
                                 kind in {"rRNA", "Mt_rRNA"}, kind == "protein_coding")
    missing = genes.difference(annotations)
    if len(missing):
        raise ValueError(f"{len(missing)} matrix genes absent from GTF, including {missing[0]}")
    return np.asarray([annotations[g] for g in genes], dtype=np.int64)


def _summarize_csr(matrix, owners, n_samples, groups):
    # matrix.py writes CSR. Read contiguous chunks directly because backed CSR
    # slicing in anndata 0.12.6 uses an API removed in SciPy 1.18.
    counts = np.zeros((len(owners), 4), dtype=np.int64)
    detected = np.zeros(len(owners), dtype=np.int64)
    seen = np.zeros((n_samples, len(groups)), dtype=bool)
    weights = np.column_stack([np.ones(len(groups), dtype=np.int64), groups])
    with h5py.File(matrix, "r") as f:
        x = f["X"]
        if x.attrs.get("encoding-type") != "csr_matrix" or tuple(x.attrs["shape"]) != (len(owners), len(groups)):
            raise ValueError("Expected the cell-by-gene CSR matrix written by scWPS matrix.py")
        ptr = x["indptr"][:]
        data, indices = x["data"], x["indices"]
        for start in range(0, len(owners), 2048):
            end = min(start + 2048, len(owners))
            span = slice(ptr[start], ptr[end])
            values = data[span]
            if not np.issubdtype(values.dtype, np.integer) or np.any(values < 0):
                raise ValueError("Expected nonnegative integer scWPS counts in X")
            block = sparse.csr_matrix(
                (values, indices[span], ptr[start:end + 1] - ptr[start]),
                shape=(end - start, len(groups)))
            block.sum_duplicates()
            block.eliminate_zeros()
            counts[start:end] = block @ weights
            detected[start:end] = np.diff(block.indptr)
            # Count each detected gene once per PCR sample, including across chunks.
            owner = np.repeat(owners[start:end], detected[start:end])
            seen[owner, block.indices] = True
    return counts, detected, seen.sum(axis=1)


def cell_metrics(matrix: Path, gtf: Path, samples: list[str], out_dir: Path):
    """Write cell_metrics.tsv.gz and cell_summary.tsv. Percentages use assigned counts."""
    sample_index = pd.Index(samples, name="sample")
    if not samples or not sample_index.is_unique:
        raise ValueError("Expected a nonempty list of distinct PCR samples")
    adata = sc.read_h5ad(matrix, backed="r")
    try:
        if adata.uns.get("count_convention") != "adata.X = exon + intron combined counts":
            raise ValueError("Expected the raw exon + intron count matrix from scWPS")
        if not adata.obs_names.is_unique or not adata.var_names.is_unique:
            raise ValueError("Duplicate cell or gene identifiers")
        genes = adata.var_names.copy()
        obs = adata.obs
    finally:
        adata.file.close()

    cells = pd.DataFrame({"cell": obs.index})
    parts = cells["cell"].str.extract(r"^(.+)\.([ACGT]{9,10})([ACGT]{10})$")
    if parts.isna().any().any():
        raise ValueError("Expected cell IDs of the form sample.ligationRT")
    cells[["sample", "ligation", "rt"]] = parts
    cells["barcode"] = cells["ligation"] + cells["rt"]
    owners = sample_index.get_indexer(cells["sample"])
    if (owners < 0).any():
        raise ValueError("Matrix contains a PCR sample absent from sample_ID.txt")

    counts, detected, pooled = _summarize_csr(matrix, owners, len(samples), _gene_groups(gtf, genes))
    cells[["assigned_counts", "mt_counts", "rrna_counts", "coding_counts"]] = counts
    cells["detected_genes"] = detected
    # Legacy nearest-match totals include ambiguous assignments. Subtract each
    # ambiguous category once before reporting mutually exclusive read classes.
    ex_amb = obs["ambiguous_match_for_exons"].to_numpy()
    in_amb = obs["ambiguous_match_for_genes"].to_numpy()
    cells["exon_counts"] = obs["all_exon"].to_numpy() - ex_amb
    cells["intron_counts"] = obs["all_intron"].to_numpy() - in_amb
    cells["ambiguous"] = ex_amb + in_amb
    cells["no_match"] = obs["no_match"].to_numpy()
    classes = ["exon_counts", "intron_counts", "ambiguous", "no_match"]
    if ((cells[classes] < 0).any().any()
            or not np.array_equal(cells["exon_counts"] + cells["intron_counts"], cells["assigned_counts"])
            or not np.array_equal(cells[classes].sum(axis=1), obs["all_reads"])):
        raise ValueError("Cell assignment classes disagree with the matrix or read totals")

    grouped = cells.groupby("sample", sort=False)
    totals = ["assigned_counts", *classes, "mt_counts", "rrna_counts", "coding_counts"]
    summary = grouped[totals].sum().reindex(sample_index)
    summary.insert(0, "cells", np.bincount(owners, minlength=len(samples)))
    summary["detected_genes"] = pd.Series(pooled, index=sample_index).where(summary["cells"] > 0)
    summary["median_counts"] = grouped["assigned_counts"].median()
    summary["median_genes"] = grouped["detected_genes"].median()
    summary = summary.reset_index()
    for frame in (cells, summary):
        denominator = frame["assigned_counts"].where(frame["assigned_counts"] > 0)
        for group in ("mt", "rrna", "coding"):
            frame[f"pct_{group}"] = 100 * frame[f"{group}_counts"] / denominator
    cells.to_csv(out_dir / "cell_metrics.tsv.gz", sep="\t", index=False, float_format="%.10g")
    summary.to_csv(out_dir / "cell_summary.tsv", sep="\t", index=False, float_format="%.10g")
    return cells, summary


if __name__ == "__main__":
    dest = Path("extended_qc")
    dest.mkdir(exist_ok=True)
    sample_ids = [s.strip() for s in Path("sample_ID.txt").read_text().splitlines() if s.strip()]
    cell_metrics(Path("matrices/sci_summary.h5ad"), Path("genes.gtf.gz"), sample_ids, dest)
