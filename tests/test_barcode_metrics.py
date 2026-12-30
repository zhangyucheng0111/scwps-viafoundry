"""Regression checks for pre-cutoff barcode distributions."""
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from barcode_metrics import barcode_metrics


class BarcodeMetricTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.rt = ["TTTTTTTTTT", "AAAAAAAAAA", "CCCCCCCCCC"]
        self.lig = ["GGGGGGGGG", "ACGTACGTAG"]
        (self.work / "RT_2_bc.txt").write_text("\n".join(self.rt))
        (self.work / "ligation_1_bc.txt").write_text("\n".join(self.lig))
        self.combos = [a + b for a in self.lig for b in self.rt]

    def write_dist(self, sid, values):
        # Deliberately use a different order from the whitelists.
        rows = [f"{bc}, {n}\n" for bc, n in zip(self.combos, values)]
        (self.work / f"{sid}.txt").write_text("".join(reversed(rows)))

    def test_usage_including_zeros(self):
        self.write_dist("pcr.2", [10, 4, 0, 0, 14, 0])
        self.write_dist("pcr.1", [0] * 6)
        summary, usage, ranks = barcode_metrics(
            self.work, self.work, ["pcr.2", "pcr.1"], 10, self.work)
        self.assertEqual(summary["sample"].tolist(), ["pcr.2", "pcr.1"])
        self.assertEqual(summary.iloc[0].to_dict(), {
            "sample": "pcr.2", "combinations": 6, "zero_combinations": 3,
            "nonzero_combinations": 3, "kept_cells": 2, "dedup_reads": 28, "kept_reads": 24})
        np.testing.assert_array_equal(ranks["pcr.2"], [14, 10, 4])
        self.assertEqual(ranks["pcr.1"].dtype, np.int64)
        self.assertEqual(ranks["pcr.1"].size, 0)
        self.assertEqual(summary.iloc[1]["zero_combinations"], 6)
        self.assertEqual(len(usage), 10)
        self.assertEqual(usage["barcode"].tolist(), (self.rt + self.lig) * 2)
        self.assertEqual(usage["barcode_type"].tolist(), (["RT"] * 3 + ["ligation"] * 2) * 2)
        np.testing.assert_allclose(usage["coverage"], [0.5, 1, 0, 2/3, 1/3] + [0] * 5)
        self.assertEqual(usage["dedup_reads"].tolist(), [10, 18, 0, 14, 14] + [0] * 5)
        self.assertEqual(usage["kept_reads"].tolist(), [10, 14, 0, 10, 14] + [0] * 5)
        self.assertEqual(usage["kept_cells"].tolist(), [1, 1, 0, 1, 1] + [0] * 5)
        saved = pd.read_csv(self.work / "barcode_usage.tsv", sep="\t")
        pd.testing.assert_frame_equal(saved, usage)

    def test_bad_distributions(self):
        self.write_dist("x", [0] * 6)
        path = self.work / "x.txt"
        original = path.read_text()
        for bad, message in [
            (original.split("\n", 1)[1], "missing"),
            (original + original, "duplicate"),
            (original.replace(self.combos[0], "N" * 19), "unknown"),
            (original.replace(", 0", ", -1"), "nonnegative"),
            (original.replace(", 0", ", 0.5"), "nonnegative"),
        ]:
            path.write_text(bad)
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                barcode_metrics(self.work, self.work, ["x"], 1, self.work)
            self.assertFalse((self.work / "barcode_usage.tsv").exists())


if __name__ == "__main__":
    unittest.main()
