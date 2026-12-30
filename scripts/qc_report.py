"""Plotting and HTML helpers shared by scWPS reports."""
import warnings

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

from reporting import picture, section, table, document


def apply_figure_style():
    # Keep the workflow portable without depending on an interactive session.
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10, "axes.titlesize": 10,
        "axes.labelsize": 10, "legend.fontsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
        "xtick.direction": "out", "ytick.direction": "out", "axes.linewidth": 0.6,
        "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
        "axes.titlelocation": "left", "axes.titleweight": "normal", "lines.linewidth": 1.2,
        "pdf.fonttype": 42, "savefig.dpi": 300, "figure.dpi": 140,
    })


def save(fig, path, alt):
    """Check the drawn labels, and preserve the same canvas in print and HTML."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = []
    # Axis locators also allocate labels beyond the interval, which never render.
    visible = set(fig.texts)
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            low, high = sorted(axis.get_view_interval())
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                if low <= tick.get_loc() <= high:
                    visible.update([tick.label1, tick.label2])
        visible.update([ax.xaxis.label, ax.yaxis.label, *ax.texts])
        if ax.get_legend() is not None:
            visible.update(ax.get_legend().get_texts())
    for text in fig.findobj(matplotlib.text.Text):
        if text not in visible and not any(text.get_text() == ax.get_title(loc='left') for ax in fig.axes):
            continue
        if not text.get_visible() or not text.get_text().strip():
            continue
        bounds = text.get_window_extent(renderer)
        if bounds.width < 1 or bounds.height < 1:
            continue
        if not all(fig.bbox.contains(*p) for p in bounds.get_points()):
            warnings.warn(f"Outside {path}: {text.get_text()}")
        for other, bbox in boxes:
            if bounds.overlaps(bbox):
                warnings.warn(f"Review {path}: {text.get_text()} / {other}")
        boxes.append((text.get_text(), bounds))
    fig.savefig(path.with_suffix(".pdf"))
    fig.savefig(path.with_suffix(".png"))
    plt.close(fig)
    return picture(path.with_suffix(".png"), alt)


def display(data, columns):
    rows = data.loc[:, list(columns)].copy()
    for key in columns:
        if rows[key].dtype.kind == 'f':
            rows[key] = rows[key].map(lambda v: f'{v:,.2f}' if np.isfinite(v) else '—')
        elif rows[key].dtype.kind in 'iu':
            rows[key] = rows[key].map(lambda v: f'{v:,}')
    return table([columns.values(), *rows.itertuples(index=False, name=None)])


def render_extended(out, summary, ranks, cutoff, mapq):
    apply_figure_style()
    values = np.sort(np.concatenate(list(ranks.values())))[::-1]
    fig, ax = plt.subplots(figsize=(8, 4.4), layout="constrained")
    ax.loglog(np.arange(1, len(values) + 1), values, color="#5F8CBB", linewidth=1.8,
              marker="." if len(values) < 10 else None)
    ax.axhline(cutoff, linestyle="--", color="red", linewidth=1.4, label=f"Read cutoff = {cutoff:,}")
    ax.set(xlabel="PCR–barcode rank", ylabel="Deduplicated alignments")
    fig.suptitle(f"scWPS | {len(values):,} nonzero PCR–barcode pairs", fontsize=12)
    ax.legend(loc="best")
    rank_image = save(fig, out / "barcode_rank",
                      f"Deduplicated reads by PCR–barcode rank, with a cutoff of {cutoff:,} reads")
    body = section("Barcode matching and correction", display(summary, {
        "sample": "PCR sample", "raw": "Raw read pairs", "pct_lig_corrected": "Ligation corrected (%)",
        "pct_lig_unmatched": "Ligation unmatched (%)", "pct_rt_corrected": "RT corrected (%)",
        "pct_rt_unmatched": "RT unmatched (%)", "pct_attached": "Both matched (%)",
        "pct_umi_n": "UMIs with N (%)",
    }) + "<p>Ligation barcode rates and the overall match rate use all raw read pairs. "
         "RT rates use pairs with a matched ligation barcode. The percentage of UMIs containing N "
         "uses pairs with both barcodes matched.</p>")
    body += section("Trimming, alignment and deduplication", display(summary, {
        "sample": "PCR sample", "pct_adapter": "With adapter (%)", "star_input": "STAR input reads",
        "pct_unique": "Uniquely mapped (%)", "pct_multimap": "Multimapped (%)", "pct_unmapped": "Unmapped (%)",
        "pct_mismatch": "Mismatches per base (%)", "pct_removed": "Duplicates removed (%)",
    }) + "<p>Adapter frequency uses R2 reads entering Cutadapt. STAR mapping rates use trimmed R2 reads. "
         "The <code>read_metrics.tsv</code> file lists reads that map to too many loci separately. "
         f"The duplicate rate uses alignments with MAPQ ≥ {mapq}.</p>")
    body += section("Barcode distribution after deduplication", display(summary, {
        "sample": "PCR sample", "combinations": "Barcode pairs", "zero_combinations": "Pairs with no reads",
        "kept_cells": "Cells retained", "dedup_reads": "Deduplicated reads", "kept_reads": "Reads retained",
    }) + rank_image + f"<p>The plot ranks {len(values):,} nonzero PCR–barcode pairs across all samples. "
                      "The same barcode in different PCR samples counts separately. "
                      "See <code>barcode_usage.tsv</code> for individual RT and ligation barcode counts.</p>")
    body += section("Single-cell expression matrix", display(summary, {
        "sample": "PCR sample", "cells": "Cells", "assigned_counts": "Assigned UMIs", "median_counts": "Median UMIs",
        "median_genes": "Median genes", "pct_mt": "Mitochondrial (%)", "pct_rrna": "rRNA (%)",
        "pct_coding": "Protein-coding (%)",
    }) + "<p>These metrics use the raw matrix before ribosomal and UMI filtering. "
         "Percentages use all assigned UMIs in each PCR sample. Mitochondrial genes are identified by "
         "chromosome and rRNA genes by GTF gene type, so these categories can overlap.</p>")
    body += section("Gene assignment", display(summary, {
        "sample": "PCR sample", "exon_counts": "Exonic", "intron_counts": "Intronic",
        "ambiguous": "Ambiguous", "no_match": "Unmatched",
    }) + "<p>Each read belongs to one category. Exonic and intronic counts sum to the matrix total.</p>")
    document(out / "scwps_qc.html", "From barcodes to the expression matrix", body)
