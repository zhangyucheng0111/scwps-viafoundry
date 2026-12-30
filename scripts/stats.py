"""Reconcile the counters recorded by the two deduplication passes."""
import json
from pathlib import Path

Path("stats").mkdir()
for sid in Path("input/sample_ID.txt").read_text().splitlines():
    data = json.loads(Path(f"{sid}.attach.json").read_text())
    filtered, exact = map(int, Path(f"{sid}.exact.sam.stats").read_text().split())
    second, mismatch = map(int, Path(f"{sid}.sam.stats").read_text().split())
    if exact != second or not filtered >= exact >= mismatch >= 0:
        raise ValueError(f"Inconsistent deduplication counters for {sid}")
    data.update(filtered=filtered, exact=exact, mismatch=mismatch)
    Path(f"stats/{sid}.json").write_text(json.dumps(data) + "\n")
