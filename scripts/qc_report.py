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


def save(fig, path):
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
    return picture(path.with_suffix(".png"), path.name)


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
    ax.axhline(cutoff, linestyle="--", color="red", linewidth=1.4, label=f"threshold = {cutoff:,}")
    ax.set(xlabel="PCR–barcode rank", ylabel="Deduplicated alignments")
    fig.suptitle(f"scWPS | {len(values):,} nonzero PCR–barcode pairs", fontsize=12)
    ax.legend(loc="best")
    rank_image = save(fig, out / "barcode_rank")
    body = section("Barcode 匹配与纠错", display(summary, {
        "sample":"PCR","raw":"原始 reads","pct_lig_corrected":"Ligation 纠正 %",
        "pct_lig_unmatched":"Ligation 未命中 %","pct_rt_corrected":"RT 纠正 %",
        "pct_rt_unmatched":"RT 未命中 %","pct_attached":"成功附加 %","pct_umi_n":"UMI 含 N %"
    }) + "<p>Ligation 和成功附加以原始 reads 为分母。RT 只统计已匹配 ligation 的 reads。UMI 只统计两端 barcode 都匹配的 reads。</p>")
    body += section("修剪、比对和去重", display(summary, {
        "sample":"PCR","pct_adapter":"含接头 %","star_input":"STAR 输入","pct_unique":"唯一比对 %",
        "pct_multimap":"多位置 %","pct_unmapped":"未比对 %","pct_mismatch":"每碱基错配 %",
        "pct_removed":"去重移除 %"
    }) + f"<p>接头比例基于进入 Cutadapt 的 R2。STAR 比例基于修剪后的 R2，超出多位置上限单列在 TSV。去重移除比例以 MAPQ ≥ {mapq} 的 alignment 数为分母。</p>")
    body += section("去重后 barcode 分布", display(summary, {
        "sample":"PCR", "combinations":"全部组合", "zero_combinations":"零 reads",
        "kept_cells":"达标细胞", "dedup_reads":"去重后 reads", "kept_reads":"达标 reads"
    }) + rank_image + f"<p>将所有 PCR 中 {len(values):,} 个非零组合合并排序。同一 barcode 在不同 PCR 中分别计数。每条 RT 和 ligation 的使用情况见 barcode_usage.tsv。</p>")
    body += section("单细胞表达矩阵", display(summary, {
        "sample":"PCR","cells":"细胞数","assigned_counts":"已分配 UMI","median_counts":"UMI 中位数",
        "median_genes":"检出基因中位数","pct_mt":"线粒体 %","pct_rrna":"rRNA %","pct_coding":"蛋白编码 %"
    }) + "<p>基于原始矩阵，尚未应用核糖体或 UMI 筛选。比例按各 PCR 已分配 UMI 加权。线粒体按染色体识别，rRNA 按 GTF 类型识别，两者可能重叠。</p>")
    body += section("基因分配", display(summary, {
        "sample":"PCR","exon_counts":"外显子","intron_counts":"内含子","ambiguous":"歧义","no_match":"未匹配"
    }) + "<p>四类互斥。外显子和内含子之和等于表达矩阵总计数。</p>")
    document(out / "scwps_qc.html", "从 barcode 到表达矩阵", body)
