"""Summarize pre-cutoff deduplicated alignments from sci3 sam_split reports."""
import re
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd


def _whitelist(path, pattern):
    records = path.read_text(encoding="ascii").splitlines()
    if not records or not all(re.fullmatch(pattern, x) for x in records):
        raise ValueError(f"Invalid or empty barcode whitelist: {path}")
    if len(set(records)) != len(records):
        raise ValueError(f"Duplicate barcode in {path}")
    return records


def _counts(path, indices):
    # sam_split emits *all* combinations in arbitrary dictionary order.
    # A missing line indicates incomplete input, not an observed zero.
    counts = np.full(len(indices), -1, dtype=np.int64)
    total = 0
    max_count = np.iinfo(np.int64).max
    with path.open(encoding="ascii") as stream:
        for n, line in enumerate(stream, 1):
            barcode, _, value = line.partition(",")
            index = indices.get(barcode)
            if index is None:
                raise ValueError(f"{path}:{n}: unknown barcode combination {barcode!r}")
            if counts[index] != -1:
                raise ValueError(f"{path}:{n}: duplicate barcode combination {barcode!r}")
            value = value.strip()
            if not value.isdecimal():
                raise ValueError(f"{path}:{n}: expected a nonnegative integer read count")
            count = int(value)
            total += count
            if total > max_count:
                raise ValueError(f"{path}:{n}: read count exceeds int64 range")
            counts[index] = count
    missing = np.count_nonzero(counts < 0)
    if missing:
        raise ValueError(f"{path}: missing {missing} barcode combinations")
    return counts


def barcode_metrics(dist_dir: Path, barcodes: Path, samples: list[str],
                    cutoff: int, out_dir: Path):
    """Return per-PCR totals, per-barcode usage and descending positive read counts.

    Coverage is the fraction of possible partners with at least one deduplicated
    read. Each axis includes every whitelist entry. Sum within a single axis to
    recover the per-PCR totals. Kept cells are measured before gene assignment.
    """
    if not samples or len(set(samples)) != len(samples):
        raise ValueError("Expected a nonempty list of unique PCR samples")
    if not isinstance(cutoff, int) or cutoff < 1:
        raise ValueError("Expected a positive integer cutoff")
    rt = _whitelist(barcodes / "RT_2_bc.txt", r"[ACGT]{10}")
    lig = _whitelist(barcodes / "ligation_1_bc.txt", r"[ACGT]{9,10}")
    indices = {a + b: i for i, (a, b) in enumerate(product(lig, rt))}
    rows, tables, ranks = [], [], {}
    for sid in samples:
        flat = _counts(dist_dir / f"{sid}.txt", indices)
        counts = flat.reshape(len(lig), len(rt))
        kept = counts >= cutoff
        ranks[sid] = np.sort(flat[flat > 0])[::-1]
        nonzero = ranks[sid].size
        rows.append({
            "sample": sid, "combinations": counts.size,
            "zero_combinations": counts.size - nonzero,
            "nonzero_combinations": nonzero, "kept_cells": kept.sum(),
            "dedup_reads": counts.sum(), "kept_reads": counts[kept].sum(),
        })
        for kind, labels, axis in (("RT", rt, 0), ("ligation", lig, 1)):
            covered = np.count_nonzero(counts, axis=axis)
            partners = counts.shape[axis]
            tables.append(pd.DataFrame({
                "sample": sid, "barcode_type": kind, "barcode": labels,
                "combinations": partners, "nonzero_combinations": covered,
                "coverage": covered / partners, "kept_cells": kept.sum(axis=axis),
                "dedup_reads": counts.sum(axis=axis),
                "kept_reads": counts.sum(axis=axis, where=kept),
            }))
    usage = pd.concat(tables, ignore_index=True)
    usage.to_csv(out_dir / "barcode_usage.tsv", sep="\t", index=False)
    return pd.DataFrame(rows), usage, ranks
