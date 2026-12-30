#!/usr/bin/env python3
"""Run MultiQC on staged scWPS outputs and check its per-sample source ledger."""
import argparse
import csv
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path
from typing import NamedTuple


TAGS = {"standard": ("taggedR2",), "full": ("rawR1", "rawR2", "taggedR2", "trimmedR2")}
# Strip exactly one known terminal suffix. MultiQC's default rules can otherwise
# truncate PCR identifiers at internal strings such as ".sam" or "_trimmed".
SUFFIX = (r"(?:_fastqc\.zip|Log\.final\.out|\.R2\.fastq\.gz_trimming_report\.txt|"
          r"\.(?:alignment_summary|base_distribution_by_cycle|quality_by_cycle|quality_distribution)_metrics|"
          r"\.(?:infer_experiment|read_distribution)\.txt)$")


class Source(NamedTuple):
    sample: str
    module: str
    component: str
    name: str
    path: Path
    skipped: bool = False


def inputs(root, mode):
    samples = (root / "sample_ID.txt").read_text().splitlines()
    if (not samples or len(samples) != len(set(samples))
            or not all(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", sid) for sid in samples)):
        raise ValueError("Expected unique PCR sample IDs in sample_ID.txt")
    sources, extra = [], []
    for sid in samples:
        for tag in TAGS[mode]:
            name = f"{sid}.{tag}"
            if name in samples:
                raise ValueError(f"PCR sample {name} collides with the FastQC label of {sid}")
            sources.append(Source(sid, "FastQC", tag, name, root / "fastqc" / f"{name}_fastqc.zip"))
        sources.append(Source(sid, "STAR", "alignment", sid, root / "star" / f"{sid}Log.final.out"))
        sources.append(Source(sid, "Cutadapt", "trim", sid, root / "trim" / f"{sid}.R2.fastq.gz_trimming_report.txt"))
        if mode == "full":
            picard = root / "picard" / f"{sid}.picard"
            rseqc = root / "rseqc" / f"{sid}.rseqc"
            pic_skip = picard / f"{sid}.skipped.txt"
            rseq_skip = rseqc / f"{sid}.skipped.txt"
            if pic_skip.is_file() != rseq_skip.is_file():
                raise ValueError(f"{sid}: Picard and RSeQC disagree on empty filtered SAM")
            if pic_skip.is_file():
                sources.append(Source(sid, "Picard", "alignment_summary", sid, pic_skip, True))
                sources.append(Source(sid, "RSeQC", "read_distribution", sid, rseq_skip, True))
                sources.append(Source(sid, "RSeQC", "infer_experiment", sid, rseq_skip, True))
                continue
            summary = picard / f"{sid}.alignment_summary_metrics"
            sources.append(Source(sid, "Picard", "alignment_summary", sid, summary))
            # MultiQC stores several Picard histograms under the same section
            # in its source ledger. Verify the separate alignment summary.
            extra.extend(p for p in sorted(picard.glob(f"{sid}.*_metrics")) if p != summary)
            sources.append(Source(sid, "RSeQC", "read_distribution", sid, rseqc / f"{sid}.read_distribution.txt"))
            skip = rseqc / f"{sid}.infer_skipped.txt"
            infer = skip if skip.is_file() else rseqc / f"{sid}.infer_experiment.txt"
            sources.append(Source(sid, "RSeQC", "infer_experiment", sid, infer, infer == skip))
    for src in sources:
        if not src.path.is_file() or not src.path.stat().st_size:
            raise ValueError(f"Missing or empty {src.module} input: {src.path}")
    return sources, [s.path for s in sources if not s.skipped] + extra


def check_coverage(sources, output):
    ledger = output / "multiqc_data/multiqc_sources.txt"
    found = set()
    with ledger.open(newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        if not {"Module", "Sample Name", "Source"}.issubset(rows.fieldnames or []):
            raise ValueError(f"Invalid MultiQC source ledger: {ledger}")
        for row in rows:
            found.add((row["Module"].lower(), row["Sample Name"], Path(row["Source"]).absolute()))
    missing = []
    with (output / "source_coverage.tsv").open("w", newline="") as handle:
        table = csv.writer(handle, delimiter="\t", lineterminator="\n")
        table.writerow(("sample", "module", "component", "multiqc_sample", "source", "status"))
        for src in sources:
            key = (src.module.lower(), src.name, src.path.absolute())
            if src.skipped:
                status = "skipped"
            elif key in found:
                status = "included"
            else:
                status = "missing"
                missing.append(f"{src.sample}/{src.module}/{src.component}")
            table.writerow((src.sample, src.module, src.component, src.name, src.path.name, status))
    if missing:
        raise ValueError("Missing or mislabelled MultiQC sources: " + ", ".join(missing))


def run(mode):
    root = Path.cwd()
    output = root / "multiqc"
    if output.exists() or output.is_symlink():
        raise ValueError(f"MultiQC output already exists: {output}")
    sources, files = inputs(root, mode)
    # A dedicated cwd and HOME keep user configuration and unrelated logs out
    # of the report. Absolute staged paths preserve Nextflow's symlink labels.
    with tempfile.TemporaryDirectory(dir=root, prefix=".multiqc-") as work:
        paths = Path(work) / "files.txt"
        paths.write_text("".join(f"{p}\n" for p in files))
        env = {k: v for k, v in os.environ.items() if not k.startswith(("MULTIQC_", "MEGAQC_"))}
        env.update(HOME=work, XDG_CONFIG_HOME=work, PYTHONNOUSERSITE="1")
        config = {
            "use_filename_as_sample_name": True, "fn_clean_trim": [],
            "fn_clean_exts": [{"type": "regex", "pattern": SUFFIX}],
            "megaqc_url": None, "ai_summary": False, "ai_summary_full": False,
            "table_sample_merge": None,
        }
        cmd = [str(Path(os.environ["QC_BIN"]).absolute() / "multiqc"), "--no-version-check",
               "--no-megaqc-upload", "--no-ai", "--no-ansi", "--outdir", str(output),
               "--cl-config", json.dumps(config), "--file-list", str(paths)]
        for module in sorted({s.module.lower() for s in sources if not s.skipped}):
            cmd.extend(["--module", module])
        subprocess.run(cmd, env=env, cwd=work, stdin=subprocess.DEVNULL, check=True)
    if not (output / "multiqc_report.html").stat().st_size:
        raise ValueError("MultiQC produced an empty HTML report")
    check_coverage(sources, output)
    print(f"MultiQC verified {sum(not s.skipped for s in sources)} sources across "
          f"{len(set(s.sample for s in sources))} PCR samples")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=TAGS)
    try:
        run(parser.parse_args().mode)
    except (ValueError, KeyError, OSError, subprocess.CalledProcessError) as exc:
        parser.error(str(exc))
