"""Reconcile barcode matching, STAR, deduplication and raw counts per PCR."""
import argparse
import csv
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

from barcode_metrics import barcode_metrics
from cell_metrics import cell_metrics
from qc_report import render_extended


def percent(a, b):
    return 100 * a / b if b else np.nan


def parse_star(path):
    fields = {}
    for line in path.read_text().splitlines():
        if "|" in line:
            k, v = line.split("|", 1)
            fields[k.strip()] = v.strip().replace(",", "").rstrip("%")
    stats = {k: int(fields[label]) for k, label in {
        "star_input":"Number of input reads", "unique":"Uniquely mapped reads number",
        "multimap":"Number of reads mapped to multiple loci",
        "too_many_loci":"Number of reads mapped to too many loci",
        "splices":"Number of splices: Total", "annotated_splices":"Number of splices: Annotated (sjdb)",
    }.items()}
    n = stats['star_input']
    stats['unmapped'] = n - stats['unique'] - stats['multimap'] - stats['too_many_loci']
    if min(stats.values()) < 0:
        raise ValueError(f"Inconsistent STAR mapping totals in {path}")
    for k in ('unique','multimap','too_many_loci','unmapped'):
        stats['pct_' + k] = percent(stats[k], n)
    stats["pct_mismatch"] = float(fields["Mismatch rate per base, %"])
    return stats


def reads(sid, steps, mapq):
    with Path(f"diagnostics/{sid}.barcode_qc.tsv").open() as handle:
        row, = csv.DictReader(handle, delimiter="\t")
    if row.pop("sample") != sid:
        raise ValueError(f"Wrong barcode diagnostic file for {sid}")
    counts = {k: int(v) for k, v in row.items()}
    lig = counts["lig_exact"] + counts["lig_corrected"]
    if (min(counts.values()) < 0 or lig + counts["lig_unmatched"] != counts["raw"] or
            counts["rt_exact"] + counts["rt_corrected"] != counts["attached"] or
            counts["attached"] + counts["rt_unmatched"] != lig or counts["umi_with_n"] > counts["attached"]):
        raise ValueError(f"Bad barcode partition for {sid}")
    for stage, total in [("lig", counts["raw"]), ("rt", lig)]:
        for key in ("exact","corrected","unmatched"):
            name = stage + "_" + key
            counts["pct_" + name] = percent(counts[name], total)
    counts["pct_umi_n"] = percent(counts["umi_with_n"], counts["attached"])
    counts["pct_attached"] = percent(counts["attached"], counts["raw"])
    trim = Path(f"trim/{sid}.R2.fastq.gz_trimming_report.txt").read_text()
    found = re.search(r"^Reads with adapters:\s+([\d,]+)", trim, re.M)
    counts["adapter_reads"] = int(found[1].replace(",", "")) if found else np.nan
    counts["pct_adapter"] = percent(counts["adapter_reads"], counts["attached"])
    counts.update(parse_star(Path(f"star/{sid}Log.final.out")))
    for field, tag in [('raw','00_raw_R2'), ('attached','01_barcode_UMI_attached'),
                       ('star_input','03_STAR_input'), ('unique','04_STAR_uniquely_mapped')]:
        if counts[field] != steps[tag]:
            raise ValueError(f"{sid}: {field} disagrees with QC steps")
    counts["filtered"] = steps[f"05_samtools_q{mapq}_mapped"]
    counts["exact"] = steps["06_rmdup_exact_UMI"]
    counts["pct_removed"] = percent(counts["filtered"] - steps["07_rmdup_UMI_mismatch"], counts["filtered"])
    return dict(sample=sid, **counts)


def main(cutoff, mapq):
    out = Path("extended_qc")
    out.mkdir()
    samples = Path("sample_ID.txt").read_text().splitlines()
    steps = pd.read_csv("steps/step_read_summary.tsv", sep="\t", dtype={"sample":str},
                        keep_default_na=False).pivot(index="sample", columns="tag", values="reads").loc[samples]
    diagnostic = pd.DataFrame([reads(sid, steps.loc[sid], mapq) for sid in samples])
    diagnostic.to_csv(out / "read_metrics.tsv", sep="\t", index=False, float_format="%.8g")
    dist, _, ranks = barcode_metrics(Path("dist"), Path("barcodes"), samples, cutoff, out)
    _, cell = cell_metrics(Path("matrices/sci_summary.h5ad"), Path("genes.gtf.gz"), samples, out)
    summary = diagnostic.merge(dist, validate="1:1").merge(cell, validate="1:1")
    for field, tag in [("dedup_reads","07_rmdup_UMI_mismatch"), ("kept_reads","08_cells_after_barcode_cutoff"),
                       ("assigned_counts","final total counts")]:
        if not np.array_equal(summary[field].fillna(0), steps[tag]):
            raise ValueError(f"{field} disagrees with QC steps")
    if (summary["sample"].tolist() != samples or not summary.cells.equals(summary.kept_cells)
            or not np.array_equal(summary[["assigned_counts","ambiguous","no_match"]].sum(axis=1),
                                  summary.kept_reads)):
        raise ValueError("Inconsistent barcode and cell counts")
    summary.to_csv(out / "sample_metrics.tsv", sep="\t", index=False, float_format="%.8g")
    render_extended(out, summary, ranks, cutoff, mapq)
    totals = {field: int(summary[field].sum()) for field in ("raw","attached","dedup_reads","cells","assigned_counts")}
    (out / 'validation.json').write_text(json.dumps(dict(samples=len(samples), **totals), indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cutoff", type=int, required=True)
    parser.add_argument("--mapq", type=int, required=True)
    main(**vars(parser.parse_args()))
