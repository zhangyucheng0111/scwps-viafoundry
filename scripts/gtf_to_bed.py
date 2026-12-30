#!/usr/bin/env python3
"""Build a transcript-level BED12 from the same GTF used for scWPS counting."""
import argparse
import gzip
import re
from collections import defaultdict
from pathlib import Path


TRANSCRIPT = re.compile(r'(?:^|;)\s*transcript_id\s+"([^"\s]+)"')


def bed_rows(lines):
    exons = defaultdict(set)
    coding = defaultdict(list)
    loci = {}
    for n, line in enumerate(lines, 1):
        if line.startswith("#") or not line.strip():
            continue
        fields = line.rstrip("\r\n").split("\t")
        if len(fields) != 9:
            raise ValueError(f"line {n}: expected nine GTF columns")
        chrom, _, feature, start, end, _, strand, _, attributes = fields
        if feature not in {"exon", "CDS", "start_codon", "stop_codon"}:
            continue
        match = TRANSCRIPT.search(attributes)
        if not match:
            raise ValueError(f"line {n}: missing transcript_id")
        name = match[1]
        # GTF intervals are 1-based inclusive. BED intervals are 0-based half-open.
        start, end = int(start) - 1, int(end)
        if start < 0 or start >= end or strand not in {"+", "-"}:
            raise ValueError(f"line {n}: invalid coordinates or strand for {name}")
        if loci.setdefault(name, (chrom, strand)) != (chrom, strand):
            raise ValueError(f"line {n}: conflicting loci for {name}")
        if feature == "exon":
            exons[name].add((start, end))
        else:
            # WormBase GTF annotates the stop codon separately from the CDS.
            coding[name].append((start, end))

    if not exons:
        raise ValueError("no transcript exons in GTF")
    if coding.keys() - exons.keys():
        raise ValueError("coding sequence without transcript exons")
    for name, intervals in exons.items():
        chrom, strand = loci[name]
        blocks = sorted(intervals)  # BED blocks ascend even on the negative strand.
        if any(a[1] > b[0] for a, b in zip(blocks, blocks[1:])):
            raise ValueError(f"overlapping exons for {name}")
        start, end = blocks[0][0], blocks[-1][1]
        thick_start = thick_end = start
        if name in coding:
            for lo, hi in coding[name]:
                if not any(left <= lo and hi <= right for left, right in blocks):
                    raise ValueError(f"coding interval outside exons for {name}")
            thick_start = min(lo for lo, _ in coding[name])
            thick_end = max(hi for _, hi in coding[name])
        sizes = ",".join(str(b - a) for a, b in blocks)
        starts = ",".join(str(a - start) for a, _ in blocks)
        yield (chrom, start, end, name, 0, strand, thick_start, thick_end, 0,
               len(blocks), sizes, starts)


def convert(gtf, bed):
    with gzip.open(gtf, "rt", encoding="utf-8") as source:
        rows = sorted(bed_rows(source))
    with bed.open("w", encoding="utf-8") as output:
        for row in rows:
            print(*row, sep="\t", file=output)
    print(f"BED12: {len(rows)} transcripts, {sum(r[6] < r[7] for r in rows)} coding")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gtf", type=Path, help="Gzip-compressed GTF")
    parser.add_argument("bed", type=Path, help="BED12 output path")
    args = parser.parse_args()
    convert(args.gtf, args.bed)
