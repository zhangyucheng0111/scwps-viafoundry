# scWPS for ViaFoundry

This Nextflow DSL2 workflow processes paired scWPS FASTQ files from *C. elegans* using the WS298 reference. It reads barcodes and UMIs from R1, trims and aligns R2 with Trim Galore and STAR, removes duplicates, and counts reads with HTSeq. The default run produces raw H5AD and RData matrices, stepwise QC, and a comparison of UMI cutoffs.

## Run in ViaFoundry

1. Open the shared **scWPS C. elegans WS298** pipeline on ViaFoundry. Use the server deployment with workflow version 1.3.0.
2. Create a new run with the local execution profile. ViaFoundry copies the workflow into each run and assigns the output directory. A previous run may still contain an older workflow.
3. Choose one input method below. For routine FASTQ processing, leave **Check Only** off, **QC Mode** at `standard`, **Downstream** at `metrics`, and **UMI Cutoffs** at `0,250,500`.
4. Start the run. Open **QC steps** to review read retention, then **UMI cutoffs** to compare cell retention and gene distributions. The **scWPS QC** and **MultiQC** reports provide additional metrics for each PCR sample.

### Input files

| Method | Fields to fill in |
|---|---|
| Server FASTQ files | Set **Reads** to a directory such as `/data/run/fastq` or a pattern matching both mates, such as `/data/run/*_R{1,2}.fastq.gz`. |
| One uploaded pair | Upload **R1** and **R2** together. Leave **Reads** blank. |
| Existing matrix | Set **Matrix Input** to the original `sci_summary.h5ad` from this workflow. Leave the FASTQ and barcode fields blank. This skips read processing and read QC. |

Each FASTQ pair represents one PCR sample. Supported mate suffixes include `_1/_2`, `_R1/_R2`, `.R1/.R2` and `_R1_001/_R2_001`. Files may end in `.fq` or `.fastq`, with optional gzip compression. The local executor links to server FASTQ files in the work directory. Uploads and intermediate files use additional storage.

For FASTQ input, blank **RT Barcode** and **Ligation Barcode** fields reuse the server's full lookup tables for 96 RT and 192 ligation barcodes. To replace either list, provide a plain text file with one uppercase A/C/G/T sequence per line in design order, without a header. RT sequences are 10 bp long. Ligation sequences are 9 or 10 bp long.

Use **Check Only** to validate inputs without generating matrices or reports. FASTQ checks cover tools, references, barcode lookups and the first 100 read pairs from each PCR sample. Matrix checks validate the input matrix.

## CPU allocation

The defaults assume a 128-CPU execution profile. **STAR Threads** defaults to 64 per PCR sample, allowing up to two alignments at once. **Count Workers** defaults to 128 for one HTSeq task across all PCR samples. Both settings accept integers from 1 to 128. If the profile has fewer CPUs, lower each setting to fit the available CPU budget.

## QC and filtering

| QC Mode | FASTQ processing and reports |
|---|---|
| `standard` | Runs FastQC on barcode-matched R2 reads. MultiQC summarizes FastQC, Cutadapt and STAR. Includes the stepwise, scWPS and UMI reports. |
| `full` | Adds FastQC on raw R1, raw R2 and trimmed R2. Picard and RSeQC use single-end alignments after MAPQ filtering and before deduplication. |
| `legacy` | Stops after raw matrices and stepwise QC. Requires FASTQ input and `downstream=metrics`. |

**Cutoff** sets the minimum number of deduplicated alignments before gene assignment, with a default of 100. The raw matrix contains assigned exonic and intronic UMIs. Its row sums give the UMI counts per cell.

**Max Ribo Pct** excludes cells above the specified ribosomal UMI percentage before comparing thresholds. The default is 10%. Cells with undefined percentages are retained. Set the value to 100 to disable this filter.

**UMI Cutoffs** accepts one or more comma-separated nonnegative integers. A cutoff of 0 includes every cell that passed the earlier filters. Each threshold is applied independently to the same cells. The report shows retention rates relative to the totals after ribosomal filtering, plus one page of UMI and gene distributions per threshold.

## Optional downstream analysis

**Downstream** selects the last step to run. Each option includes the preceding steps. From `filter` onward, **UMI Min** selects a single cutoff for downstream analysis and adds it to the comparison if needed. The default is 500.

| Option | Result |
|---|---|
| `metrics` | Compare UMI thresholds and retain the original raw matrix. |
| `filter` | Save raw counts for cells passing the selected filters. |
| `doublets` | Run scDblFinder by PCR sample using seeds 111 and 112. Remove a cell only if both runs call it a doublet. **Doublet Rate** sets the prior fraction, default 0.10. Save cell scores and metrics before and after removal. |
| `cluster` | Use Scanpy for normalization, highly variable gene selection, PCA, UMAP and Leiden clustering at eight resolutions. Keep log1p expression for all genes. |
| `SingleR` | Annotate cells using the CAWA Day 1 reference and Wilcoxon marker selection, excluding rpl- and rps- genes from marker selection. Save original and pruned labels and tissue summaries. |

## Output files

Paths are relative to the run's results directory. The tables retain their original field names. HTML tables use thousands separators for readability.

| Path | Contents |
|---|---|
| `matrices/sci_summary.h5ad` and `matrices/sci_summary.RData` | Raw exon and intron counts combined. The RData gene labels follow `df_gene` and match the H5AD gene index. |
| `output/report/QC_pipeline_steps_readable/` | Four TSVs covering total and per-sample read retention, cell counts and gene assignment categories. |
| `output/report/qc_steps.html` | Overall QC and expandable PCR tables. Matrix input can reuse validated step tables if the original directory structure is available. |
| `output/report/umi_qc/` | HTML and PDF distributions, cutoff summaries, metrics by PCR sample, RT and ligation barcode, and cell-level counts. |
| `output/report/extended_qc/` | Barcode matching, trimming, alignment, deduplication, gene assignment and single-cell metrics. |
| `output/report/multiqc/` | MultiQC report and a table of source file coverage. |
| `input/`, `output/stats/` and `output/report/celegans_count/` | Input records, barcode lookup snapshots, step counts, sparse matrices and annotations. |

Large intermediate FASTQ and SAM files remain in the Nextflow work directory. Multithreaded STAR can change the order of reads at the same position and occasionally affect deduplication. Use **STAR Order** to control output order when comparing runs.

## Server resources

The server runs Nextflow 25.04.8 on Java 21 with the local executor. The execution account needs read access to the selected inputs and shared references, and write access to its own work and output directories.

- Docker runs the local image `scwps-local/runtime:1.3.0-r1` as the submitting user with network access disabled. It contains the processing scripts, Python and R environments, and QC software. The image is installed on this server and never pulled during a run.
- Accounts without write access to the local Docker socket automatically run the same image files under Bubblewrap. The launcher at `/data/resource/files/scwps-v1.3.0/launch` mounts the software read-only. Users can keep their existing group memberships and do not need personal Conda environments.
- The shared resource directory defaults to `/data/resource/files/scwps-v1.3.0`. It provides the validated barcode lists, precomputed lookups and manifest under `full/`, and the SingleR reference under `qc/`. The WS298 index, annotation, ribosomal gene list and WormBase mappings are under `/data/resource/`.
- Operators can set `SCWPS_ENGINE` to `auto` (default), `docker` or `bwrap` for diagnostics. `SCWPS_HOME` selects a compatible shared resource directory for barcodes and QC references. Keep the matching image, launcher and extracted filesystem installed together.

## Command line and testing

From a fresh working directory on the configured server, replace the example paths with your own.

```bash
bash /path/to/scwps-viafoundry/run-local.sh --reads /data/run/fastq \
  --QC_mode standard --UMI_cutoffs '0,250,500' --outdir results
```

The [examples](examples) directory includes parameter files for standard QC, full QC and matrix input. Version 1.2 uses conventional capitalization in the form and parameter keys. Previous command-line and parameter file spellings such as `read1`, `read2`, `rt_barcode`, `qc_mode`, `umi_cutoffs` and `star_threads` remain supported. Use one spelling per parameter.

Maintainers can run the unit tests from the repository root in a development environment with the analysis dependencies installed.

```bash
cache_dir=$(mktemp -d)
XDG_CACHE_HOME="$cache_dir" NUMBA_CACHE_DIR="$cache_dir/numba" MPLCONFIGDIR="$cache_dir/mpl" \
  ~/.conda/envs/sc_env_r/bin/python -B -m unittest discover -s tests -v
```

To compare a small run with a previous result, supply the two directories containing `matrices/` and `output/`.

```bash
~/.conda/envs/sc_env_r/bin/python tests/compare_smoke.py results baseline --strict
```

The laboratory's deduplication and counting scripts are adapted for *C. elegans* from [sci-RNA-seq3_pipeline](https://github.com/JunyueC/sci-RNA-seq3_pipeline).
