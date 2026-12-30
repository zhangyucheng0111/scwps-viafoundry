#!/usr/bin/env python3
"""Render a stored two-dimensional UMAP with a separate, measured legend."""
import argparse
from math import ceil
from pathlib import Path

import anndata as ad
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scanpy.plotting.palettes import default_20, default_102

# Keep notebook 07's tissue colors and display names without relabeling cells.
TISSUE = dict(zip(
    "Germline Gonadal_sheath_cell Intestine Muscle Coelomocyte Hypodermis Embroynic_cells "
    "Sperms ARSC Spermatheca singleton Excretory_gland_cell_and_DTC Neuron Pharynx Vulva_uterus "
    "Glia Uterine_seam_cell Unassigned".split(),
    "#0072B2 #D55E00 #009E73 #E69F00 #00BFC4 #7B3294 #A6A600 #C51B7D #E15759 #6B6B00 "
    "#777777 #8C564B #332288 #111111 #CC79A7 #003C30 #AA99FF #BDBDBD".split(), strict=True))
DISPLAY = {"Embroynic_cells": "Embryonic cells", "Sperms": "Sperm",
           "Excretory_gland_cell_and_DTC": "Excretory gland / DTC"}


def apply_figure_style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 11, "legend.fontsize": 9,
        "legend.frameon": False, "text.color": "#172F40", "pdf.fonttype": 42,
        "xtick.direction": "out", "ytick.direction": "out", "savefig.dpi": 300,
        "text.parse_math": False,
    })


def plot(matrix, key, out):
    apply_figure_style()
    data = ad.read_h5ad(matrix, backed="r")
    try:
        xy = np.asarray(data.obsm["X_umap"])
        labels = data.obs[key].astype("category")
        stored = data.uns.get(key + "_colors", [])
    finally:
        data.file.close()
    if not len(labels) or xy.shape != (len(labels), 2) or not np.isfinite(xy).all():
        raise ValueError("Expected finite, nonempty two-dimensional UMAP coordinates")
    colors = dict(zip(labels.cat.categories, stored))
    labels = labels.cat.remove_unused_categories()
    if labels.isna().any():
        labels = labels.cat.add_categories(["Missing label"]).fillna("Missing label")
        colors["Missing label"] = "#7D8993"
    names = labels.cat.categories
    palette = default_20 if len(names) <= 20 else default_102
    fallback = [palette[i] if i < len(palette) else plt.cm.turbo(i / len(names))
                for i in range(len(names))]
    if key == "tissue":
        colors.update(TISSUE)
    rgba = mpl.colors.to_rgba_array([colors.get(k, fallback[i]) for i, k in enumerate(names)])
    counts = np.bincount(labels.cat.codes)
    handles = [plt.Line2D([], [], marker="o", ls="", color=color, markersize=6,
                          label=f"{DISPLAY.get(k, str(k).replace('_', ' '))}  ({n:,})")
               for k, color, n in zip(names, rgba, counts)]

    # Size the canvas around the actual legend and the unchanged UMAP aspect.
    fig = plt.figure()
    legend = fig.legend(handles=handles, loc="center left", ncols=ceil(len(names) / 23),
                        handlelength=1, handletextpad=.5, columnspacing=1.3, labelspacing=.6)
    fig.canvas.draw()
    lw, lh = legend.get_window_extent().size / fig.dpi
    span = np.ptp(xy, axis=0)
    w, h = np.maximum(3.0, 5.7 * span / max(span.max(), 1e-12))
    height = max(lh, h)
    fw, fh = w + lw + 1.25, height + 1.1
    fig.set_size_inches(fw, fh)
    legend.set_bbox_to_anchor(((w + .82) / fw, .5))
    ax = fig.add_axes([.57 / fw, (.55 + (height-h)/2) / fh, w / fw, h / fh])
    ax.set_axis_off()
    ax.set_aspect("equal")
    ax.margins(.05)
    order = np.random.default_rng(111).permutation(len(xy))
    ax.scatter(*xy[order].T, c=rgba[labels.cat.codes.to_numpy()[order]], lw=0,
               s=np.clip(36000 / len(xy), 1.2, 18), rasterized=True)
    title = "SingleR tissue assignments" if key == "tissue" else (
        "Leiden clusters at resolution " + key.removeprefix("leiden_r").replace("_", "."))
    fig.text(.26/fw, 1-.3/fh, f"{title}    ·    {len(xy):,} cells", va="center")
    for target in ((.13, -.02), (-.02, .13)):
        ax.annotate("", target, (-.02, -.02), xycoords="axes fraction", annotation_clip=False,
                    arrowprops=dict(arrowstyle="->", color="#344E5D", lw=.9))
    ax.text(.055, -.044, "UMAP 1", transform=ax.transAxes, ha="center", va="top", fontsize=9)
    ax.text(-.044, .055, "UMAP 2", transform=ax.transAxes, ha="right", va="center",
            rotation=90, fontsize=9)
    fig.canvas.draw()
    boxes = [t.get_window_extent() for t in fig.findobj(mpl.text.Text)
             if t.get_visible() and t.get_text().strip()]
    if (legend.get_window_extent().overlaps(ax.bbox)
            or any(not fig.bbox.contains(*p) for box in boxes for p in box.get_points())
            or any(box.overlaps(other) for i, box in enumerate(boxes) for other in boxes[:i])):
        raise ValueError(f"Overlapping or clipped UMAP labels for {key}")
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--matrix", type=Path, required=True)
    p.add_argument("--key", required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    plot(args.matrix, args.key, args.out)
