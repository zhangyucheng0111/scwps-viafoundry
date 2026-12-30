from pathlib import Path
import sys
import tempfile
import unittest

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from doublets import SEEDS, annotate, save, summarize, validate


class DoubletTests(unittest.TestCase):
    def setUp(self):
        counts = sparse.csr_matrix([[4, 0, 1], [0, 7, 0], [2, 2, 0], [1, 0, 0]])
        obs = pd.DataFrame({
            "sample_id": ["A", "B", "A", "B"],
            "total_counts": [5, 7, 4, 1],
            "n_genes_by_counts": [2, 1, 2, 1],
            "RT_barcode": ["A", "A", "C", "C"],
            "ligation_barcode": ["T"] * 4,
            "pct_counts_is_ribosomal": [20., 0., 0., 0.],
        }, index=["c0", "c1", "c2", "c3"])
        var = pd.DataFrame({"is_ribosomal": pd.array([False, False, True], dtype="boolean")},
                           index=["g1", "g2", "g3"])
        self.a = ad.AnnData(counts, obs=obs, var=var)
        self.scores = np.array([[.8, 1.], [.9, .1], [.2, .8], [.2, .1]])
        self.calls = self.scores > .5
        self.params = {"random_seeds": list(SEEDS), "clusters": True}

    def test_consensus_and_summary(self):
        validate(self.a, .1, 4)
        cells = annotate(self.a, self.scores, self.calls, self.params)
        self.assertEqual(cells.index.tolist(), ["c0", "c1", "c2", "c3"])
        self.assertEqual(cells.predicted_doublet.tolist(), [True, False, False, False])
        np.testing.assert_allclose(cells.scDblFinder_score, [.9, .5, .5, .15])
        rows = summarize(cells).set_index("sample_id")
        self.assertEqual(rows.loc["ALL", "n_cells"], 4)
        self.assertEqual(rows.loc["ALL", "predicted_doublet_rate"], .25)
        self.assertEqual(rows.loc["ALL", "umi_total"], 17)
        self.assertEqual(rows.loc["ALL", "singlet_umi_total"], 12)
        self.assertEqual(rows.loc["A", "singlet_umi_median"], 4.)
        self.assertEqual(rows.loc["B", "singlet_genes_mean"], 1.)
        self.assertEqual(rows.loc["B", "n_doublets_seed_111"], 1)

    def test_singlets_keep_counts_and_recompute_genes(self):
        validate(self.a, .1, 4)
        cells = annotate(self.a, self.scores, self.calls, self.params)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            save(self.a, cells, Path("filtered.h5ad"), root)
            scored = ad.read_h5ad(root / "adata_scored.h5ad")
            singles = ad.read_h5ad(root / "adata_singlets.h5ad")
            calls = pd.read_csv(root / "doublet_calls.tsv.gz", sep="\t")
            self.assertEqual(calls.cell.tolist(), self.a.obs_names.tolist())
            self.assertEqual(singles.obs_names.tolist(), ["c1", "c2", "c3"])
            self.assertEqual(singles.var.n_cells.tolist(), [2, 2, 0])
            self.assertEqual(singles.var.total_counts.tolist(), [3, 9, 0])
            self.assertFalse(singles.obs.predicted_doublet.any())
            self.assertEqual((singles.X != self.a.X[1:]).nnz, 0)
            self.assertEqual((scored.X != self.a.X).nnz, 0)
            self.assertEqual(scored.uns["scDblFinder"]["random_seeds"].tolist(), list(SEEDS))

    def test_empty_pcr_after_consensus(self):
        self.calls[2, :] = True
        cells = annotate(self.a, self.scores, self.calls, self.params)
        rows = summarize(cells).set_index("sample_id")
        self.assertEqual(rows.loc["A", "n_singlets"], 0)
        self.assertTrue(pd.isna(rows.loc["A", "singlet_umi_mean"]))
        with self.assertRaisesRegex(ValueError, "No singlets"):
            annotate(self.a, self.scores, np.ones((4, 2), dtype=bool), self.params)

    def test_invalid_data_do_not_trigger_fallback(self):
        for dbr, workers in [(0, 4), (1, 4), (np.nan, 4), (.1, 0)]:
            with self.assertRaisesRegex(ValueError, "dbr"):
                validate(self.a, dbr, workers)
        with self.assertRaisesRegex(ValueError, "No cells"):
            validate(self.a[:0].copy(), .1, 4)
        with self.assertRaisesRegex(ValueError, "Too few cells"):
            validate(self.a[:3].copy(), .1, 4)
        self.scores[0, 0] = np.nan
        with self.assertRaisesRegex(ValueError, "finite scores"):
            annotate(self.a, self.scores, self.calls, self.params)
        self.a.obs.loc["c1", "total_counts"] = 0
        with self.assertRaisesRegex(ValueError, "disagrees"):
            validate(self.a, .1, 4)
        self.a.X = self.a.X.astype(float)
        with self.assertRaisesRegex(ValueError, "integer CSR"):
            validate(self.a, .1, 4)


if __name__ == "__main__":
    unittest.main()
