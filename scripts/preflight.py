"""Resolve user-supplied local read paths before any alignment work starts."""
import csv
import glob
import gzip
import json
import os
from contextlib import closing
from itertools import islice
from pathlib import Path
import re
import sys

from attach import decode, lookups, read_pairs

FASTQ = re.compile(r"\.(?:fastq|fq)(?:\.gz)?$", re.I)
MATE = re.compile(r"^(.+)[._-][Rr]?([12])(?:_001)?$")


def sample_mate(path):
    stem = FASTQ.sub("", path.name)
    match = MATE.fullmatch(stem)
    if match:
        return match[1], int(match[2])
    return stem, None


def local(path, root):
    return Path(os.path.abspath(root / path))


def discover(options):
    root = Path(options["launch_dir"])
    reads, one, two = (options.get(k) for k in ("reads", "read1", "read2"))
    pairs = {}
    if reads and not one and not two:
        source = local(reads, root)
        if source.is_dir():
            paths = sorted(p for p in source.iterdir() if FASTQ.search(p.name) and not p.name.startswith("."))
        else:
            # Also accept brace pairs from a Nextflow-style pattern.
            match = re.search(r"\{([^{}]+)\}", str(source))
            masks = ([str(source).replace(match[0], s) for s in match[1].split(",")]
                     if match else [str(source)])
            paths = sorted(Path(p) for mask in masks for p in glob.glob(mask))
        if not paths:
            raise ValueError(f"No FASTQ files found for {reads}")
        for path in paths:
            sid, mate = sample_mate(path)
            if not mate or not FASTQ.search(path.name):
                raise ValueError(f"Cannot infer sample and mate for {path}. Use --read1 and --read2 for a single pair.")
            mates = pairs.setdefault(sid, {})
            if mate in mates:
                raise ValueError(f"Duplicate R{mate} for {sid}. Each PCR sample needs a unique name.")
            mates[mate] = path
    elif not reads and one and two:
        r1, r2 = local(one, root), local(two, root)
        sid, left = sample_mate(r1)
        other, right = sample_mate(r2)
        if left == 2 or right == 1 or (left and right and sid != other):
            raise ValueError(f"Conflicting FASTQ names or mate directions: {r1.name}, {r2.name}")
        pairs[sid] = {1: r1, 2: r2}
    else:
        raise ValueError("Use either --reads DIR/PATTERN or both --read1 FILE --read2 FILE")
    seen = set()
    for sid, mates in sorted(pairs.items()):
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", sid):
            raise ValueError(f"Unsupported sample name {sid!r}")
        if sid == "All_samples" or sid + ".sample_list" in pairs:
            raise ValueError(f"Sample name collides with a report name: {sid}")
        if set(mates) != {1, 2}:
            raise ValueError(f"Missing mate for {sid}, found R{next(iter(mates))}")
        for path in mates.values():
            if not path.is_file() or not path.stat().st_size or re.search(r'[\t\n\r"]', str(path)):
                raise ValueError(f"Invalid or empty read file: {path}")
            key = (path.stat().st_dev, path.stat().st_ino)
            if key in seen:
                raise ValueError(f"Duplicate FASTQ file: {path}")
            seen.add(key)
        yield sid, mates[1], mates[2]


def main():
    config = json.loads(Path("parameters.json").read_text())
    for name in ["Genome", "SA", "SAindex", "genomeParameters.txt", "chrName.txt"]:
        path = Path(config["star_index"]) / name
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f"Incomplete STAR index, check {path}")
    if not Path(config["gtf"]).is_file() or not Path(config["gtf"]).stat().st_size:
        raise ValueError("Missing or empty GTF")
    chroms = set((Path(config["star_index"]) / "chrName.txt").read_text().splitlines())
    with gzip.open(config["gtf"], "rt") as fh:
        gene = next((line.split("\t") for line in fh if "\tgene\t" in line), None)
    if (not gene or len(gene) != 9 or gene[0] not in chroms or
            not all(key + ' "' in gene[8] for key in ("gene_id", "gene_biotype", "gene_name"))):
        raise ValueError("Check the first gene record, GTF attributes and STAR chromosome names")
    pairs = list(discover(config))
    if Path("previous.tsv").exists():
        with open("previous.tsv") as stream:
            previous = [(r["sample"], Path(r["read1"]), Path(r["read2"]))
                        for r in csv.DictReader(stream, delimiter="\t")]
        if previous != pairs:
            raise ValueError("FASTQ list changed. Use a fresh output directory to avoid stale reports.")
    dictionaries = lookups(Path("barcodes"))
    with open("fastqs.tsv", "w") as stream, open("sample_ID.txt", "w") as sample_list:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "read1", "read2", "pairs_previewed", "barcode_hits_preview"])
        for sid, r1, r2 in pairs:
            try:
                with closing(read_pairs(r1, r2)) as stream_pairs:
                    preview = [seq for seq, _ in islice(stream_pairs, 100)]
                if all(len(seq) < 33 for seq in preview):
                    raise ValueError("R1 shorter than the barcode layout (minimum 33 bp)")
                hits = sum(decode(seq, *dictionaries) is not None for seq in preview)
                if not hits:
                    print(f"Warning: {sid} has no barcode matches in preview", file=sys.stderr)
            except (ValueError, EOFError, OSError) as exc:
                raise ValueError(f"{sid}: {exc}") from exc
            writer.writerow([sid, r1, r2, len(preview), hits])
            print(sid, file=sample_list)
    print(f"Validated {len(pairs)} FASTQ pairs (up to 100 records per pair)")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as exc:
        sys.exit(str(exc))
