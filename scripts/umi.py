"""Compare raw exon + intron UMI cutoffs after the notebook's ribosomal filter."""
import argparse
from pathlib import Path
import re

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from matplotlib import ticker
from matplotlib.backends.backend_pdf import PdfPages

from qc_report import apply_figure_style, display, document, plt, save, section
from reporting import step_report


def parse_cutoffs(text):
    items = re.split(r"[,\uff0c]", text)
    if any(not re.fullmatch(r"[0-9]{1,9}", item.strip()) for item in items):
        raise ValueError("Expected comma-separated nonnegative UMI cutoffs, for example 0,250,500")
    return sorted(set(int(item) for item in items))


def metadata(adata, ribosomal):
    if adata.uns.get("count_convention") != "adata.X = exon + intron combined counts":
        raise ValueError("Use scWPS matrices/sci_summary.h5ad with original exon + intron counts")
    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("Cell and gene identifiers must be unique")
    if (not adata.n_obs or not adata.n_vars or 'unmatched_rate' not in adata.obs
            or 'gene_id' not in adata.var or not np.issubdtype(adata.X.dtype, np.integer)):
        raise ValueError("Expected unmodified scWPS counts and annotations")
    parts = adata.obs_names.to_series().str.extract(r"^(.+)\.([ACGT]{9,10})([ACGT]{10})$")
    if parts.isna().any().any():
        raise ValueError("Invalid sample.ligationRT cell name")
    ids = pd.read_csv(ribosomal, sep="\t", dtype=str)["WormBase Gene ID"].dropna()
    mask = adata.var["gene_id"].isin(ids).to_numpy(dtype=bool)
    if not mask.any():
        raise ValueError("No ribosomal WormBase gene IDs match this matrix")
    return parts, mask


def check_matrix(matrix, ribosomal, steps=None):
    with h5py.File(matrix) as f:
        if f["X"].attrs.get("encoding-type") != "csr_matrix":
            raise ValueError("Expected a sparse CSR scWPS matrix")
    a = sc.read_h5ad(matrix, backed="r")
    try:
        parts, mask = metadata(a, ribosomal)
        print(f"Validated {a.n_obs} cells, {a.n_vars} genes, {mask.sum()} ribosomal genes")
        if steps and (steps / 'step_read_summary.tsv').is_file():
            # Only show adjacent historical tables when the final counts can be reconciled.
            df = pd.read_csv(steps / 'step_read_summary.tsv', sep='\t', dtype={'sample':str}, keep_default_na=False)
            total = pd.read_csv(steps / 'step_read_summary_total.tsv', sep='\t')
            per_pcr = df.loc[df.tag == 'final total counts'].set_index('sample').reads
            assigned = a.obs.UMI_count - a.obs.ambiguous_match_for_exons - a.obs.ambiguous_match_for_genes
            expected = assigned.groupby(parts[0]).sum()
            if (not expected.index.difference(per_pcr.index).empty or not per_pcr.index.is_unique
                    or not np.array_equal(expected.reindex(per_pcr.index, fill_value=0), per_pcr)
                    or total.loc[total.tag == 'final total counts', 'reads'].tolist() != [int(assigned.sum())]):
                raise ValueError('Saved QC steps do not match the supplied matrix')
            step_report(steps, Path('qc_steps.html'))
    finally:
        a.file.close()


def prepare(adata, ribosomal, max_ribo_pct):
    """Read the original integer count convention, preserving every original gene."""
    parts, mask = metadata(adata, ribosomal)
    if not sparse.isspmatrix_csr(adata.X) or np.any(adata.X.data < 0):
        raise ValueError("Expected nonnegative raw integer CSR counts")
    for i, col in enumerate(["sample_id", "ligation_barcode", "RT_barcode"]):
        adata.obs[col] = parts[i].astype("category")
    adata.var["is_ribosomal"] = mask
    adata.X.sum_duplicates()
    adata.X.eliminate_zeros()
    counts = np.asarray(adata.X.sum(axis=1)).ravel()
    rr = np.asarray(adata.X @ mask.astype(np.int64)).ravel()
    pct = np.divide(100. * rr, counts, out=np.full(len(counts), np.nan), where=counts > 0)
    obs = adata.obs
    obs["n_counts"] = counts
    obs["n_genes"] = adata.X.getnnz(axis=1)
    obs["ribosomal_counts"] = rr
    obs["pct_counts_is_ribosomal"] = pct
    obs["pass_ribo"] = (pct <= max_ribo_pct) | np.isnan(pct)
    obs["unmatched_pct"] = 100 * obs["unmatched_rate"]
    adata.uns["ribosomal_filter"] = dict(max_ribo_pct=float(max_ribo_pct),
        n_cells_before=len(obs), n_cells_after=int(obs.pass_ribo.sum()), n_matched_genes=int(mask.sum()))
    return obs


def summarize(data, group, cutoffs):
    """Every input group has a row at every threshold, even if no cells survive."""
    def grouped(frame):
        return frame.groupby(group, sort=False, observed=True)
    eligible = data.loc[data.pass_ribo]
    base = grouped(data).agg(raw_cells=("n_counts","size"), raw_UMI=("n_counts","sum")).join(
        grouped(eligible).agg(eligible_cells=("n_counts","size"), eligible_UMI=("n_counts","sum")))
    tables = []
    for cutoff in cutoffs:
        kept = eligible.loc[eligible.n_counts >= cutoff]
        stats = grouped(kept).agg(n_cells=("n_counts","size"), total_UMI=("n_counts","sum"),
            UMI_mean=("n_counts","mean"), UMI_median=("n_counts","median"),
            detected_genes_mean=("n_genes","mean"), detected_genes_median=("n_genes","median"),
            median_ribo_pct=("pct_counts_is_ribosomal","median"),
            median_unmatched_pct=("unmatched_pct","median"))
        frame = base.join(stats)
        for key in ("n_cells","total_UMI","eligible_cells","eligible_UMI"):
            frame[key] = frame[key].fillna(0).astype("int64")
        for denominator, suffix in (("eligible","retained_pct"), ("raw","pct_of_raw")):
            for name, num, den in (("cell","n_cells","cells"), ("UMI","total_UMI","UMI")):
                d = frame[denominator + "_" + den]
                frame[name + "_" + suffix] = 100 * frame[num] / d.where(d > 0)
        frame.insert(0, "cutoff", cutoff)
        tables.append(frame.reset_index())
    return pd.concat(tables, ignore_index=True)


def distributions(out, data, summary, max_ribo_pct, title="scWPS"):
    apply_figure_style()
    body = section("Cells and UMIs retained at each cutoff", (
        f'<p>Of {len(data):,} cells in the raw matrix, {int(data.pass_ribo.sum()):,} passed the ribosomal '
        f'filter (ribosomal UMIs ≤ {max_ribo_pct:g}%). This includes cells with zero counts, for which the '
        'percentage is undefined. Retention rates use the cell and UMI totals after this filter.</p>'
        + display(summary, {
            "cutoff": "Minimum UMIs", "n_cells": "Cells", "cell_retained_pct": "Cells retained (%)",
            "total_UMI": "Total UMIs", "UMI_retained_pct": "UMIs retained (%)",
            "UMI_median": "Median UMIs", "UMI_mean": "Mean UMIs",
            "detected_genes_median": "Median genes", "detected_genes_mean": "Mean genes"
        }) + '<p>UMIs include exonic and intronic counts assigned to genes in the raw matrix. A gene counts '
              'as detected if it has at least one UMI in that cell. Means and medians are per cell. '
              'A cutoff of 0 keeps all cells that passed the earlier read and ribosomal filters. '
              'Each row applies its cutoff independently, so the rows overlap.</p>'))
    fields = ("n_counts", "n_genes")
    titles = ("UMIs per cell", "Detected genes per cell")
    eligible = data.loc[data.pass_ribo, list(fields)]
    discrete = []
    # Same stacked panels, binning and colour as notebook 02. The red line is a
    # UMI threshold only. Cells at zero remain in TSVs and in retention statistics.
    body += '<nav>' + ''.join(f'<a href="#umi{int(c)}">UMI ≥ {int(c):,}</a>' for c in summary.cutoff) + '</nav>'
    with PdfPages(out / "umi_distributions.pdf") as pdf:
        for row in summary.itertuples():
            kept = eligible.loc[eligible.n_counts >= row.cutoff]
            fig, axes = plt.subplots(2, 1, figsize=(8, 7), layout="constrained")
            for ax, col, xlabel in zip(axes, fields, titles):
                counts = kept[col].value_counts().sort_index()
                if len(counts):
                    discrete.append(pd.DataFrame(dict(cutoff=row.cutoff, metric=col,
                                                      value=counts.index, cells=counts.values)))
                values = kept.loc[kept[col] > 0, col].to_numpy()
                if not len(values):
                    ax.text(.5, .5, "No positive counts" if len(kept) else "No cells at this threshold",
                            ha="center", va="center", transform=ax.transAxes, color="#526979")
                    ax.set_xticks([])
                    ax.set_yticks([])
                else:
                    lo, hi = values.min(), values.max()
                    if lo == hi:
                        # A single bin around the one observed value.
                        edges = [lo / 1.08, hi * 1.08]
                    else:
                        edges = np.geomspace(lo, hi, 51)
                    heights, _, _ = ax.hist(values, bins=edges, color="#5F8CBB", edgecolor="white", linewidth=.5)
                    if int(heights.sum()) != len(values):
                        raise ValueError(f"Unbinned {col} observations at UMI >= {row.cutoff}")
                    ax.set_xscale("log", base=2)
                    ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=7, integer=True))
                    ax.yaxis.set_major_formatter(ticker.StrMethodFormatter("{x:,.0f}"))
                    if col == "n_counts" and row.cutoff > 0:
                        ax.axvline(row.cutoff, color="red", linestyle="--", linewidth=1.5,
                                   label=f"UMI cutoff = {row.cutoff:,}")
                        ax.legend(loc="best", fontsize=9)
                ax.set(xlabel=xlabel, ylabel="Cell count")
            fig.suptitle(f"{title} | UMI ≥ {row.cutoff:,} ({len(kept):,} cells)", fontsize=12, parse_math=False)
            pdf.savefig(fig)
            chart = save(fig, out / f"04_umi_gene_histograms_filtered_{row.cutoff}",
                         f"UMIs and detected genes per cell at a minimum of {row.cutoff:,} UMIs")
            zeros = int((kept.n_counts == 0).sum())
            note = (f"<p>Cells with zero counts appear only in the tables ({zeros:,}).</p>" if zeros else "")
            body += f'<section id="umi{row.cutoff}">{chart}{note}</section>'
    body += ("<p>Each histogram groups positive counts into 50 bins on a log₂ scale, or one bin if all values "
             "are identical. Bar heights show cell counts. Axis ranges vary by cutoff. "
             "The dashed red line marks the UMI cutoff when it is greater than zero.</p>")
    freq = pd.concat(discrete, ignore_index=True) if discrete else pd.DataFrame(columns=['cutoff','metric','value','cells'])
    freq.to_csv(out / "umi_distribution.tsv.gz", sep="\t", index=False)
    document(out / "umi_qc.html", "UMI cutoff comparison", body)


def run(matrix, ribosomal, cutoffs, max_ribo_pct, keep=-1):
    thresholds = parse_cutoffs(cutoffs)
    if keep >= 0 and keep not in thresholds:
        thresholds = sorted([*thresholds, keep])
    out = Path("umi_qc")
    out.mkdir()
    adata = sc.read_h5ad(matrix)
    obs = prepare(adata, ribosomal, max_ribo_pct)
    data = obs[["sample_id","RT_barcode","ligation_barcode","n_counts","n_genes",
                "pct_counts_is_ribosomal","pass_ribo","unmatched_pct"]].copy()
    data.to_csv(out / "umi_cells.tsv.gz", index_label="cell", sep="\t")
    data["pooled"] = "All"
    for group, suffix in (("pooled","cutoffs.tsv"),("sample_id","by_PCR.tsv"),
                          ("RT_barcode","by_RT.tsv.gz"),("ligation_barcode","by_ligation.tsv.gz")):
        stats = summarize(data, group, thresholds)
        if group == "pooled":
            summary = stats
        else:
            for metric in ["n_cells","total_UMI"]:
                if not np.array_equal(stats.groupby("cutoff")[metric].sum(), summary[metric]):
                    raise ValueError(f"Inconsistent {group} / {metric} totals")
        stats.to_csv(out / ("UMI_" + suffix), index=False, sep="\t")
    parent = matrix.resolve().parent
    label = parent.parent.name if parent.name == "matrices" else ""
    if not re.fullmatch(r"(?:[0-9]+_)?SEQ[0-9]+[A-Za-z0-9_-]*", label):
        label = "scWPS"
    distributions(out, data, summary, max_ribo_pct, title=label)
    if keep >= 0:
        retained = (obs.pass_ribo & (obs.n_counts >= keep)).to_numpy(dtype=bool)
        if not retained.any():
            raise ValueError(f"No cells retained by UMI >= {keep}. Run metrics first or lower --UMI_min.")
        filtered = adata[retained, :].copy()
        sc.pp.calculate_qc_metrics(filtered, qc_vars=["is_ribosomal"], percent_top=None, inplace=True)
        if not np.array_equal(filtered.obs["n_counts"], filtered.obs["total_counts"]):
            raise ValueError("Totals changed during UMI filtering")
        filtered.uns["umi_filter"] = dict(min_umi=keep, n_cells_after=filtered.n_obs)
        ad.settings.allow_write_nullable_strings = True
        filtered.write_h5ad("filtered.h5ad", compression="gzip")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", type=Path, required=True)
    parser.add_argument("--ribosomal", type=Path, required=True)
    parser.add_argument("--cutoffs", required=True)
    parser.add_argument("--max-ribo-pct", type=float, required=True)
    parser.add_argument("--keep", type=int, default=-1)
    run(**vars(parser.parse_args()))
