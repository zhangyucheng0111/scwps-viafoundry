"""Compare an end-to-end run with the two-sample baseline on this server."""
import argparse
import filecmp
import json
import os
from pathlib import Path
import subprocess
import tempfile
import anndata
import numpy as np
from scipy import sparse, io


def verify(current, baseline, strict):
    compared = []
    different = []
    for folder in ["report/celegans_count", "report/QC_pipeline_steps_readable"]:
        for reference in sorted((baseline / "output" / folder).iterdir()):
            relative = reference.relative_to(baseline)
            if not filecmp.cmp(reference, current / relative, shallow=False):
                different.append(str(relative))
            else:
                compared.append(str(relative))
    original = anndata.read_h5ad(baseline / "matrices/sci_summary.h5ad")
    new = anndata.read_h5ad(current / "matrices/sci_summary.h5ad")
    assert new.obs_names.equals(original.obs_names) and new.var.equals(original.var)
    assert new.obs.columns.equals(original.obs.columns)
    obs_diff = {field: int((new.obs[field] != original.obs[field]).sum())
                for field in new.obs if not new.obs[field].equals(original.obs[field])}
    assert new.uns == original.uns and (new.X != original.X).nnz == 0
    count = np.loadtxt(current / "output/report/celegans_count/count.MM", delimiter=",", dtype=np.int64)
    rows, cols, values = count.T
    independent = sparse.coo_matrix((values, (cols - 1, (rows - 1) // 2)), shape=new.shape).tocsr()
    assert (independent != new.X).nnz == 0
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        # sc_env_r's Python can export R libraries incompatible with sci3_py2.
        env = {k: v for k, v in os.environ.items()
               if k not in {"R_HOME", "R_LIBS", "R_LIBS_USER", "R_LIBS_SITE"}}
        subprocess.run([Path.home() / ".conda/envs/sci3_py2/bin/Rscript", "--vanilla", "-e", """
            suppressMessages(library(Matrix))
            load(commandArgs(TRUE)[1])
            stopifnot(identical(rownames(gene_count), as.character(df_gene$gene_id)),
                      identical(colnames(gene_count), as.character(df_cell$sample)))
            old = new.env()
            load(commandArgs(TRUE)[2], envir=old)
            stopifnot(identical(df_gene, old$df_gene),
                      identical(df_cell, old$df_cell),
                      identical(dim(gene_count), dim(old$gene_count)),
                      identical(colnames(gene_count), colnames(old$gene_count)),
                      nnzero(gene_count - old$gene_count) == 0)
            # Older R exports could leave a gene's matrix row label empty.
            labels = rownames(old$gene_count)
            stopifnot(length(labels) == nrow(gene_count),
                      all(labels == "" | labels == rownames(gene_count)))
            writeLines(rownames(gene_count)[labels == ""], "filled.txt")
            writeLines(rownames(gene_count), "genes.txt")
            writeLines(colnames(gene_count), "cells.txt")
            invisible(writeMM(gene_count, "R.mtx"))
        """, str((current / "matrices/sci_summary.RData").resolve()),
             str((baseline / "matrices/sci_summary.RData").resolve())], cwd=tmp, env=env, check=True)
        filled_labels = (path / "filled.txt").read_text().splitlines()
        assert (path / "genes.txt").read_text().splitlines() == new.var_names.tolist()
        assert (path / "cells.txt").read_text().splitlines() == new.obs_names.tolist()
        assert (io.mmread(path / "R.mtx").T.tocsr() != independent).nnz == 0
    print(json.dumps(dict(cells=new.n_obs, genes=new.n_vars, counts=int(new.X.sum()),
                          nonzero=int(new.X.nnz), identical_files=compared,
                          different_files=different, obs_fields_changed=obs_diff,
                          expression_matrix_equal=True, rdata_counts_equal=True,
                          rdata_axes_match_h5ad=True,
                          rdata_filled_gene_labels=filled_labels), indent=2))
    # STAR can output equal-coordinate reads in a different order. Never
    # accept a change to expression values or a non-category QC table.
    if any(Path(f).name not in {"report.MM", "gene_count_category_summary.tsv"} for f in different):
        raise ValueError("Non-category files changed")
    if set(obs_diff) - {"perfect_intersect_exon_match", "perfect_combine_exon_match"}:
        raise ValueError("Unexpected cell metadata difference")
    if strict and (different or obs_diff):
        raise ValueError("Strict comparison detected differences")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("current", type=Path)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("--strict", action="store_true", help="Fail also on read classification differences")
    args = parser.parse_args()
    verify(args.current, args.baseline, args.strict)
