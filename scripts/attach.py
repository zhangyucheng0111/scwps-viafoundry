#!/usr/bin/env python3
"""Validate paired FASTQ streams and tag R2 with corrected sci3 barcodes and UMI."""
import argparse
import gzip
import hashlib
import io
import json
import pickle
import re
import tempfile
import zlib
from contextlib import closing, contextmanager
from itertools import islice
from pathlib import Path


def _barcode_bytes(value, encoding):
    if type(value) is not str or encoding != "latin1":
        raise pickle.UnpicklingError("unexpected barcode encoding")
    return value.encode("ascii")


class _LookupReader(pickle.Unpickler):
    def find_class(self, module, name):
        # Python 3 writes bytes in protocol 2 as _codecs.encode(text, 'latin1').
        # The original Python 2 lookups need no globals.
        if (module, name) == ("_codecs", "encode"):
            return _barcode_bytes
        raise pickle.UnpicklingError("unexpected global in barcode dictionary")


def load_lookup(directory, kind, manifest):
    name = "RT_2_bc.pickle2" if kind == "rt" else "ligation_1_bc.pickle2"
    data = (directory / name).read_bytes()
    if hashlib.sha256(data).hexdigest() != manifest["sha256"][name]:
        raise ValueError(f"barcode dictionary checksum mismatch: {name}")
    mapping = _LookupReader(io.BytesIO(data), encoding="bytes").load()
    bases = rb"[ACGT]{10}" if kind == "rt" else rb"[ACGT]{9,10}"
    if (not isinstance(mapping, dict) or not mapping or len(mapping) != manifest[kind + "_keys"]
            or not all(isinstance(k, bytes) and re.fullmatch(rb"[ACGTN]{10}", k)
                       and isinstance(v, bytes) and re.fullmatch(bases, v)
                       for k, v in mapping.items())):
        raise ValueError(f"invalid barcode dictionary: {name}")
    return mapping


@contextmanager
def open_reads(path):
    with path.open("rb") as stream:
        if stream.peek(2)[:2] == b"\x1f\x8b":
            with gzip.GzipFile(fileobj=stream, mode="rb") as compressed:
                with io.BufferedReader(compressed, buffer_size=256 * 1024) as reads:
                    yield reads
        else:
            yield stream


BASES = re.compile(rb"[ACGTNacgtn]+")
QUALITY = re.compile(rb"[!-~]+")


def read_record(stream, mate, n):
    header = stream.readline()
    if not header:
        return None
    sequence = stream.readline().rstrip(b"\r\n")
    separator = stream.readline().rstrip(b"\r\n")
    quality = stream.readline()
    if not quality.endswith(b"\n"):
        raise ValueError(f"R{mate} record {n}: truncated FASTQ")
    header = header.rstrip(b"\r\n")
    quality = quality.rstrip(b"\r\n")
    if not header.startswith(b"@") or not header[1:2].strip() or not separator.startswith(b"+"):
        raise ValueError(f"R{mate} record {n}: invalid FASTQ header or separator")
    if len(sequence) != len(quality) or not BASES.fullmatch(sequence) or not QUALITY.fullmatch(quality):
        raise ValueError(f"R{mate} record {n}: invalid sequence or quality")

    parts = header[1:].split(None, 1)
    name = parts[0]
    expected = b"1" if mate == 1 else b"2"
    if name[-2:-1] == b"/" and name[-1:].isdigit():
        if name[-1:] != expected or len(name) <= 2:
            raise ValueError(f"R{mate} record {n}: wrong /mate suffix")
        name = name[:-2]
    if len(parts) == 2:
        marker = parts[1].partition(b":")[0]
        if marker.isdigit() and marker != expected:
            raise ValueError(f"R{mate} record {n}: wrong Illumina mate")
    return name, header, sequence, separator, quality


def read_pairs(read1, read2):
    read1, read2 = Path(read1), Path(read2)
    if read1.samefile(read2):
        raise ValueError("R1 and R2 point to the same file")
    with open_reads(read1) as r1, open_reads(read2) as r2:
        n = 0
        while True:
            n += 1
            left = read_record(r1, 1, n)
            right = read_record(r2, 2, n)
            if left is None and right is None:
                if n == 1:
                    raise ValueError("empty FASTQ pair")
                return
            if left is None or right is None:
                raise ValueError(f"record {n}: unequal FASTQ record counts")
            if left[0] != right[0]:
                raise ValueError(f"record {n}: R1/R2 ID mismatch {left[0]!r} vs {right[0]!r}")
            yield left[2], right


def preview(read1, read2, limit=100):
    with closing(read_pairs(read1, read2)) as pairs:
        return sum(1 for _ in islice(pairs, limit))


def lookups(directory):
    manifest = json.loads((directory / "manifest.json").read_text(encoding="utf-8"))
    return load_lookup(directory, "ligation", manifest), load_lookup(directory, "rt", manifest)


def decode(seq, lig_lookup, rt_lookup, qc=None):
    lig_key = seq[:10]
    lig = lig_lookup.get(lig_key)
    if lig is None:
        if qc is not None:
            qc["lig_unmatched"] += 1
        return None
    if qc is not None:
        expected = lig + b"C" if len(lig) == 9 else lig
        qc["lig_exact" if lig_key == expected else "lig_corrected"] += 1
    # The actual ligation length, before padding, determines both offsets.
    start = len(lig) + 6
    rt_key = seq[start + 8:start + 18]
    rt = rt_lookup.get(rt_key)
    if rt is None:
        if qc is not None:
            qc["rt_unmatched"] += 1
        return None
    umi = seq[start:start + 8]
    if qc is not None:
        qc["rt_exact" if rt_key == rt else "rt_corrected"] += 1
        if b"N" in umi.upper():
            qc["umi_with_n"] += 1
    return lig, rt, umi


def attach(sample, read1, read2, directory):
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", sample):
        raise ValueError(f"invalid sample ID: {sample!r}")
    lig_lookup, rt_lookup = lookups(directory)
    output = Path(sample + ".R2.fastq.gz")
    stats = Path(sample + ".attach.json")
    diagnostic = Path(sample + ".barcode_qc.tsv")
    if any(path.exists() or path.is_symlink() for path in (output, stats, diagnostic)):
        raise ValueError(f"{sample}: output already exists")
    qc = {"sample": sample, "raw": 0,
          "lig_exact": 0, "lig_corrected": 0, "lig_unmatched": 0,
          "rt_exact": 0, "rt_corrected": 0, "rt_unmatched": 0,
          "attached": 0, "umi_with_n": 0}
    raw = attached = 0
    with tempfile.TemporaryDirectory(dir=".", prefix=".attach-") as tmp:
        stage = Path(tmp)
        with closing(read_pairs(read1, read2)) as pairs, \
                gzip.open(stage / output, "wb", compresslevel=1) as tagged:
            for seq, right in pairs:
                raw += 1
                match = decode(seq, lig_lookup, rt_lookup, qc)
                if match is None:
                    continue
                lig, rt, umi = match
                _, header, sequence, separator, quality = right
                tagged.write(b"@%s%s,%s,%s\n%s\n%s\n%s\n" %
                             (lig, rt, umi, header[1:], sequence, separator, quality))
                attached += 1
        if not attached:
            raise ValueError(f"{sample}: no matching barcode pairs in {raw} reads")
        result = {"raw": raw, "attached": attached}
        (stage / stats).write_text(json.dumps(result) + "\n", encoding="utf-8")
        qc.update(result)
        (stage / diagnostic).write_text(
            "\t".join(qc) + "\n" + "\t".join(map(str, qc.values())) + "\n", encoding="utf-8")
        (stage / output).rename(output)
        (stage / diagnostic).rename(diagnostic)
        (stage / stats).rename(stats)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sample")
    parser.add_argument("read1", type=Path)
    parser.add_argument("read2", type=Path)
    parser.add_argument("barcodes_dir", type=Path)
    args = parser.parse_args()
    try:
        counts = attach(args.sample, args.read1, args.read2, args.barcodes_dir)
    except (OSError, EOFError, ValueError, KeyError, pickle.UnpicklingError, zlib.error) as error:
        parser.error(str(error))
    print(f"{args.sample}: attached {counts['attached']} of {counts['raw']} pairs")


if __name__ == "__main__":
    main()
