"""Collect per-cell counts, preserving the original one-based IDs."""
from pathlib import Path
import shutil
import sys


def combine():
    cells = Path("barcode_samples.txt").read_text().splitlines()
    if not cells or len(cells) != len(set(cells)):
        raise ValueError("Empty or duplicated cell IDs")
    raw = Path("per_cell")
    final = Path("celegans_count")
    final.mkdir()
    for suffix, target in [("count", "count.MM"), ("report", "report.MM")]:
        with (final / target).open("wb") as stream:
            for cell in sorted(cells):
                source = raw / f"{cell}.{suffix}"
                with source.open("rb") as data:
                    shutil.copyfileobj(data, stream)
                source.unlink()
        if not (final / target).stat().st_size:
            raise ValueError(f"No data in {target}. Check the reference and reads.")
    for name in ["cell_annotate.txt", "gene_name_annotate.txt", "report_annotate.txt"]:
        (raw / name).rename(final / name)
    print(f"Counts for {len(cells)} cells")


def collect_cells():
    lists = sorted(Path(".").glob("*.sample_list.txt"))
    with open("barcode_samples.txt", "wb") as target:
        for path in lists:
            with path.open("rb") as source:
                shutil.copyfileobj(source, target)
    if not Path("barcode_samples.txt").stat().st_size:
        sys.exit("No cells passed cutoff. Check the barcode whitelist and cutoff.")


if __name__ == "__main__":
    {"collect": collect_cells, "combine": combine}[sys.argv[1]]()
