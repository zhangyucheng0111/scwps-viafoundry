#!/usr/bin/env python3
"""Prepare the two sci3 lookup dictionaries and ligation × RT barcode list."""
import argparse
import hashlib
import os
import json
import pickle
import re
import shutil
import tempfile
from pathlib import Path


FULL = Path(os.getenv("SCWPS_HOME") or Path.home() / ".local/share/scwps-viafoundry") / "full"
STEMS = {"rt": "RT_2_bc", "ligation": "ligation_1_bc"}
COMBINED = "combined_2_bc.txt"
FILES = [s + ext for s in STEMS.values() for ext in (".txt", ".pickle2")] + [COMBINED]
ALGORITHM = "scwps-10bp-ACGTN-1mm-first-match-9bp-plus-C-v1"


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_whitelist(path, kind):
    pattern = rb"[ACGT]{10}" if kind == "rt" else rb"[ACGT]{9,10}"
    records = []
    seen = set()
    with path.open("rb") as stream:
        for n, line in enumerate(stream, 1):
            bc = line.strip()
            if not re.fullmatch(pattern, bc):
                lengths = "10" if kind == "rt" else "9 or 10"
                raise ValueError(f"{path}:{n}: expected one {lengths} bp A/C/G/T {kind} barcode")
            if bc in seen:
                raise ValueError(f"{path}:{n}: duplicate {kind} barcode")
            seen.add(bc)
            records.append(bc)
    if not records:
        raise ValueError(f"{path}: empty {kind} whitelist")
    return records


def make_lookup(records):
    # Both legacy search strings are 10 bp. Edit distance <= 1 therefore
    # permits only substitutions. Keep the first hit in *input* order.
    lookup = {}
    for bc in records:
        key = bc + b"C" if len(bc) == 9 else bc
        if key in lookup:
            raise ValueError(f"{bc.decode()}: exact match masked by {lookup[key].decode()} "
                             "after 9 bp padding or one substitution")
        for i in range(10):
            for base in (b"A", b"C", b"G", b"T", b"N"):
                lookup.setdefault(key[:i] + base + key[i + 1:], bc)
    return lookup


def prepare(out, rt=None, ligation=None, cache=None):
    cache = FULL if cache is None else cache
    if out.exists() or out.is_symlink():
        raise ValueError(f"output directory already exists: {out}")
    # Only the server cache may supply dictionaries. User inputs are text only.
    full = json.loads((cache / "manifest.json").read_text(encoding="utf-8"))
    if full["algorithm"] != ALGORITHM:
        raise ValueError("incompatible full barcode cache")
    for name in FILES:
        if sha256(cache / name) != full["sha256"][name]:
            raise ValueError(f"full barcode cache checksum mismatch: {name}")

    info = {"algorithm": ALGORITHM, "source": {}}
    whitelists = {}
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent, prefix=".barcodes-") as tmp:
        # Keep the ordinary job umask on the published directory.
        stage = Path(tmp) / "prepared"
        stage.mkdir()
        for kind, path in (("rt", rt), ("ligation", ligation)):
            txt, pkl = STEMS[kind] + ".txt", STEMS[kind] + ".pickle2"
            default = read_whitelist(cache / txt, kind)
            records = default if path is None else read_whitelist(path, kind)
            whitelists[kind] = records
            info[kind + "_count"] = len(records)
            if records == default:
                for name in (txt, pkl):
                    shutil.copyfile(cache / name, stage / name)
                info[kind + "_keys"] = full[kind + "_keys"]
                info["source"][kind] = "full"
            else:
                lookup = make_lookup(records)
                (stage / txt).write_bytes(b"\n".join(records) + b"\n")
                # Protocol 2 + bytes gives Python 2.7 str keys/values, as
                # required by UMI_barcode_attach_gzipped_with_dic.py.
                with (stage / pkl).open("wb") as stream:
                    pickle.dump(lookup, stream, protocol=2)
                info[kind + "_keys"] = len(lookup)
                info["source"][kind] = "generated"

        info["combined_count"] = info["rt_count"] * info["ligation_count"]
        if all(source == "full" for source in info["source"].values()):
            shutil.copyfile(cache / COMBINED, stage / COMBINED)
            info["source"]["combined"] = "full"
        else:
            with (stage / COMBINED).open("wb") as stream:
                for lig in whitelists["ligation"]:
                    for seq in whitelists["rt"]:
                        stream.write(lig + seq + b"\n")
            info["source"]["combined"] = "generated"
        info["sha256"] = {name: sha256(stage / name) for name in FILES}
        (stage / "manifest.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
        stage.rename(out)
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", type=Path, default=FULL, help="trusted server cache directory")
    parser.add_argument("--rt", type=Path, help="10 bp RT whitelist (default: full 96)")
    parser.add_argument("--ligation", type=Path, help="9/10 bp ligation whitelist (default: full 192)")
    parser.add_argument("--out", type=Path, required=True, help="new barcode directory")
    args = parser.parse_args()
    try:
        info = prepare(args.out, args.rt, args.ligation, args.full)
    except (ValueError, OSError, KeyError) as error:
        parser.error(str(error))
    print(f"RT {info['rt_count']} × ligation {info['ligation_count']} = "
          f"{info['combined_count']} barcodes, sources {info['source']}")


if __name__ == "__main__":
    main()
