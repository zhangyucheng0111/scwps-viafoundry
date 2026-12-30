import anndata as ad
import numpy as np
import pandas as pd
import os
from scipy import sparse

processing_dir = os.getcwd()
os.makedirs(f"{processing_dir}/matrices", exist_ok=True)

# 1. Define input and output paths.=======================
count_dir = f"{processing_dir}/output/report/celegans_count"
output_h5ad = f"{processing_dir}/matrices/sci_summary.h5ad"

gene_file = f"{count_dir}/gene_name_annotate.txt"
cell_file = f"{count_dir}/cell_annotate.txt"
count_file = f"{count_dir}/count.MM"
report_file = f"{count_dir}/report.MM"
report_annot_file = f"{count_dir}/report_annotate.txt"


# 2. Read gene and cell annotation.
# gene_name_annotate.txt:
#   gene_id,gene_type,exon_or_intron,gene_name,index
genes = pd.read_csv(
    gene_file,
    header=None,
    names=["gene_id", "gene_type", "exon_intron", "gene_name", "index"],
)

# cell_annotate.txt:
#   cell_barcode,index
cells = pd.read_csv(
    cell_file,
    header=None,
    names=["sample", "index"],
)
for table, key in [(genes, "gene_id"), (cells, "sample")]:
    if not table[key].is_unique or table[key].isna().any():
        raise ValueError(f"Duplicate or missing {key} in annotations")
    if not np.array_equal(table["index"], np.arange(1, len(table) + 1)):
        raise ValueError(f"Invalid annotation indices for {key}")


# 3. Read count.MM and rebuild the sparse count matrix.
# count.MM:
#   gene_index,cell_index,count
#
# The indices in count.MM start from 1, but Python matrix indices start from 0,
# so we subtract 1 from gene_index and cell_index.
counts = pd.read_csv(
    count_file,
    header=None,
    names=["gene_index", "cell_index", "count"],
    dtype=np.int64,
)
if counts.empty or (counts["count"] < 0).any():
    raise ValueError("Expected nonempty count.MM with nonnegative counts")

gene_index = counts["gene_index"].to_numpy() - 1 # subtract 1 from gene_index and cell_index.
cell_index = counts["cell_index"].to_numpy() - 1 # subtract 1 from gene_index and cell_index.
count_value = counts["count"].to_numpy()

gene_by_cell = sparse.coo_matrix(
    (count_value, (gene_index, cell_index)),
    shape=(len(genes), len(cells)),
).tocsr()


# 4. Split the matrix into exon rows and intron rows.
exon_rows = genes["exon_intron"] == "exon"
intron_rows = genes["exon_intron"] == "intron"

exon_counts = gene_by_cell[exon_rows.values, :]
intron_counts = gene_by_cell[intron_rows.values, :]

exon_genes = genes.loc[exon_rows].copy().reset_index(drop=True)


# 5. Combine exon + intron counts for each gene.
# The sci-RNA-seq pipeline writes gene rows like this:
#   geneA exon
#   geneA_intron
#   geneB exon
#   geneB_intron
#
# The annotations include both rows, even for genes with no assigned reads.
if not (exon_rows | intron_rows).all() or not np.array_equal(
    exon_genes["gene_id"] + "_intron", genes.loc[intron_rows, "gene_id"]
):
    raise ValueError("Expected matching exon/intron pairs in gene_name_annotate.txt")
combined_counts = exon_counts + intron_counts


# 6. Build adata.var: gene metadata.
var = exon_genes[["gene_id", "gene_type", "gene_name"]].copy()
var.index = var["gene_id"].astype(str)


# 7. Build adata.obs: cell metadata.
obs = cells.copy()
obs.index = obs["sample"].astype(str)


# 8. Add per-cell mapping/count summary from report.MM.
# report.MM:
#   report_metric_index,cell_index,count
#
# report_annotate.txt:
#   report_metric_index,metric_name
report = pd.read_csv(
    report_file,
    header=None,
    names=["metric_index", "cell_index", "count"],
    dtype=np.int64,
)
report_annot = pd.read_csv(
    report_annot_file,
    header=None,
    names=["metric_index", "metric_name"],
)
if (not np.array_equal(report_annot["metric_index"], np.arange(1, 12))
        or len(report) != 11 * len(cells)
        or report.duplicated(["metric_index", "cell_index"]).any()
        or (report["count"] < 0).any()):
    raise ValueError("Expected 11 distinct nonnegative report metrics per cell")

metric_names = (
    report_annot["metric_name"]
    .str.strip()
    .str.replace(" ", "_", regex=False)
    .str.replace(".", "", regex=False)
    .str.lower()
)

report_matrix = sparse.coo_matrix(
    (
        report["count"].to_numpy(),
        (
            report["cell_index"].to_numpy() - 1,
            report["metric_index"].to_numpy() - 1,
        ),
    ),
    shape=(len(cells), len(metric_names)),
).toarray()

report_df = pd.DataFrame(report_matrix, index=obs.index, columns=metric_names)
obs = pd.concat([obs, report_df], axis=1)


# 9. Calculate simple cell QC columns, same idea as the R script.
exon_columns = [
    "perfect_intersect_exon_match",
    "nearest_intersect_exon_match",
    "perfect_combine_exon_match",
    "nearest_combine_exon_match",
]

intron_columns = [
    "perfect_intersect_gene_match",
    "nearest_intersect_gene_match",
    "perfect_combine_gene_match",
    "nearest_combine_gene_match",
]

obs["all_exon"] = obs[exon_columns].sum(axis=1)
obs["all_intron"] = obs[intron_columns].sum(axis=1)
obs["UMI_count"] = obs["all_exon"] + obs["all_intron"]
obs["all_reads"] = obs["UMI_count"] + obs["no_match"]
obs["unmatched_rate"] = obs["no_match"] / obs["all_reads"]

# The original nearest-match categories include ambiguous assignments.
assigned = obs["UMI_count"] - obs["ambiguous_match_for_exons"] - obs["ambiguous_match_for_genes"]
if not np.array_equal(np.asarray(combined_counts.sum(axis=0)).ravel(), assigned):
    raise ValueError("Per-cell counts differ between count.MM and report.MM")


# 10. Create AnnData.
# AnnData/Scanpy expects:
#   rows = cells
#   columns = genes
#
# But our matrix is gene x cell, so we transpose it with .T.
adata = ad.AnnData(
    X=combined_counts.T.tocsr(),
    obs=obs,
    var=var,
)

adata.uns["count_convention"] = "adata.X = exon + intron combined counts"


# 11. Write h5ad.
if hasattr(ad, "settings") and hasattr(ad.settings, "allow_write_nullable_strings"):
    ad.settings.allow_write_nullable_strings = True

adata.write_h5ad(output_h5ad, compression="gzip")

print(f"Wrote: {output_h5ad}")
print(f"Shape: {adata.n_obs} cells x {adata.n_vars} genes")
print(f"Total count: {adata.X.sum():.0f}")
