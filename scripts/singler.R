#!/usr/bin/env Rscript
# Reproduce 07_singleR_annotation.ipynb. Load the complete CAWA object only
# during extraction, in a separate process from Wilcoxon marker selection.
args <- commandArgs(trailingOnly = TRUE)
reference_samples <- c("N2D1", "N2D1R", "N2OPD1")

read_reference <- function(path) {
  gz_header <- as.raw(c(0x1f, 0x8b))
  if (!identical(readBin(path, "raw", 2), gz_header)) return(readRDS(path))
  # The downloaded CAWA RDS has a second gzip wrapper.
  probe <- gzfile(path, open = "rb")
  inner <- readBin(probe, "raw", 2)
  close(probe)
  con <- gzfile(path, open = "rb")
  if (identical(inner, gz_header)) con <- gzcon(con)
  on.exit(close(con))
  readRDS(con)
}

extract_reference <- function(source, target) {
  suppressPackageStartupMessages(library(SeuratObject))
  message("Extracting CAWA RNA data from ", source)
  obj <- read_reference(source)
  meta <- obj@meta.data
  ids <- as.character(meta$orig.ident)
  labels <- as.character(meta$tissue)
  keep <- ids %in% reference_samples & !is.na(labels) & nzchar(labels)
  assay <- obj[["RNA"]]
  rna <- if (inherits(assay, "Assay5")) LayerData(assay, layer = "data") else slot(assay, "data")
  stopifnot(identical(colnames(rna), rownames(meta)),
            length(labels) == ncol(rna), all(reference_samples %in% ids[keep]))
  day1 <- list(expression = rna[, keep, drop = FALSE], labels = labels[keep],
               sample = ids[keep], source = normalizePath(source))
  print(table(day1$sample))
  tmp <- tempfile(tmpdir = dirname(target))
  on.exit(unlink(tmp))
  saveRDS(day1, tmp, compress = FALSE)
  if (!file.rename(tmp, target)) stop("Could not publish reference ", target)
}

if (length(args) == 3L && args[1] == "extract") {
  extract_reference(args[2], args[3])
  quit(status = 0L)
}

if (length(args) != 7L || args[1] != "annotate") {
  stop("Expected extract REFERENCE DAY1 or annotate DAY1 WORMBASE QUERY_DIR OUT WORKERS H5AD")
}
wormbase <- args[3]
query <- args[4]
out <- args[5]
workers <- as.integer(args[6])
seed <- 111L
if (!requireNamespace("scrapper", quietly = TRUE)) {
  # Use notebook 07's sibling R 4.5 environment even under a different run account.
  .libPaths(c(.libPaths(), file.path(R.home(), "../../../sce_r/lib/R/library")))
}
if (!requireNamespace("scrapper", quietly = TRUE)) stop("Wilcoxon requires scrapper")
suppressPackageStartupMessages({
  library(Matrix)
  library(SingleR)
  library(BiocParallel)
})
write_tsv <- function(x, name) {
  write.table(x, file.path(out, name), sep = "\t", row.names = FALSE, quote = FALSE)
}

day1 <- readRDS(args[2])
ref <- day1$expression
labels <- as.character(day1$labels)
source_path <- if (is.null(day1$source)) normalizePath(args[2]) else day1$source
stopifnot(ncol(ref) == length(labels), ncol(ref) == length(day1$sample),
          setequal(day1$sample, reference_samples), !anyNA(labels), all(nzchar(labels)))
rm(day1)
reference_counts <- as.data.frame(table(labels))
names(reference_counts) <- c("tissue", "n_cells")
write_tsv(reference_counts, "reference_tissue_counts.tsv")

# Match the first gene name in the WormBase map and retain the first row for
# each mapped ID. Exclusions use names from the entire map, as in notebook 07.
gene_map <- read.csv(wormbase, check.names = FALSE)
names(gene_map) <- sub("^\ufeff", "", names(gene_map))
stopifnot(all(c("WormBase Gene ID", "Gene Name") %in% names(gene_map)))
ids <- gene_map[["WormBase Gene ID"]]
gene_names <- gene_map[["Gene Name"]]
mapped <- ids[match(rownames(ref), gene_names)]
keep <- !is.na(mapped) & nzchar(mapped) & !duplicated(mapped)
ref <- ref[keep, , drop = FALSE]
rownames(ref) <- mapped[keep]
rp <- unique(data.frame(gene_id = ids, gene_name = gene_names)[
  grepl("^rp[ls]-", gene_names, ignore.case = TRUE), , drop = FALSE])

# The Python CSR buffers transpose directly into a gene-by-cell dgCMatrix.
genes <- readLines(file.path(query, "genes.txt"))
cells <- readLines(file.path(query, "cells.txt"))
ptr <- readBin(file.path(query, "indptr"), "integer", length(cells) + 1L, endian = "little")
nnz <- tail(ptr, 1L)
test <- new("dgCMatrix", Dim = c(length(genes), length(cells)),
            x = readBin(file.path(query, "data"), "double", nnz, endian = "little"),
            i = readBin(file.path(query, "indices"), "integer", nnz, endian = "little"),
            p = ptr, Dimnames = list(genes, cells))
common <- intersect(genes, rownames(ref))
excluded <- rp[match(intersect(common, rp$gene_id), rp$gene_id), , drop = FALSE]
allowed <- setdiff(common, excluded$gene_id)
if (!nrow(excluded)) stop("No shared rpl/rps IDs, check the WormBase gene map")
if (length(allowed) < 100L) stop("Too few eligible genes: ", length(allowed))
write_tsv(excluded, "excluded_rpl_rps.tsv")
message("SingleR Wilcoxon on ", ncol(test), " cells with ", length(allowed),
        " eligible genes after excluding ", nrow(excluded), " rpl/rps genes")
set.seed(seed)
backend <- if (workers == 1L) {
  SerialParam(RNGseed = seed, progressbar = FALSE)
} else {
  MulticoreParam(workers = workers, RNGseed = seed, progressbar = FALSE)
}
prediction <- SingleR(
  test = test[common, , drop = FALSE],
  ref = ref[common, , drop = FALSE],
  labels = labels, de.method = "wilcox", restrict = allowed,
  BPPARAM = backend
)
markers <- unique(unlist(metadata(prediction)$de.genes, use.names = FALSE))
stopifnot(length(markers) > 0, all(markers %in% allowed),
          identical(rownames(prediction), cells), !anyNA(prediction$labels))
write_tsv(data.frame(gene_id = markers), "singleR_markers.tsv")
annotations <- data.frame(
  cell = rownames(prediction), singleR_label = as.character(prediction$labels),
  singleR_pruned_label = ifelse(is.na(prediction$pruned.labels), "Unassigned",
                                as.character(prediction$pruned.labels)),
  singleR_delta_next = as.numeric(prediction$delta.next)
)
write_tsv(annotations, "singleR_cell_annotations.tsv")
saveRDS(prediction, file.path(out, "singleR_cell_prediction.rds"))
write_tsv(data.frame(
  query_h5ad = args[7], n_query_cells = ncol(test), n_query_genes = nrow(test),
  n_reference_cells = ncol(ref), n_reference_genes = nrow(ref),
  n_shared_genes = length(common), de_method = "wilcox", n_excluded_rp = nrow(excluded),
  n_eligible_genes = length(allowed), n_markers = length(markers),
  scrapper_version = as.character(packageVersion("scrapper")),
  SingleR_version = as.character(packageVersion("SingleR")),
  R_version = R.version.string, n_workers = workers, random_seed = seed,
  reference = source_path
), "singleR_input_summary.tsv")
