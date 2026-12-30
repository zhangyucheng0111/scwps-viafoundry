import gzip
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
HAS_SCANPY = importlib.util.find_spec("scanpy") is not None
if HAS_SCANPY:
    import anndata as ad
    import pandas as pd
    from scipy import sparse
    from cell_metrics import cell_metrics


@unittest.skipUnless(HAS_SCANPY, "Run with the sc_env_r Python interpreter")
class CellMetricsTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)
        self.gtf = self.out / "genes.gtf.gz"
        with gzip.open(self.gtf, "wt") as handle:
            for chrom, gene, kind in (("I", "g3", "protein_coding"),
                                      ("MtDNA", "g1", "protein_coding"),
                                      ("II", "g2", "rRNA")):
                handle.write(f'{chrom}\ttest\tgene\t1\t50\t.\t+\t.\tgene_id "{gene}"; gene_biotype "{kind}";\n')
        self.matrix = self.out / "sci_summary.h5ad"
        # Include a retained cell with no gene assignments and a PCR with no retained cells.
        self.samples = ["B", "empty", "A.1"]
        obs = pd.DataFrame({
            "all_exon": [5, 0, 2], "all_intron": [1, 0, 2],
            "ambiguous_match_for_exons": [1, 0, 0],
            "ambiguous_match_for_genes": [0, 0, 2],
            "no_match": [3, 8, 1], "all_reads": [9, 8, 5],
        }, index=["A.1.CCCCCCCCCAAAAAAAAAA", "B.CCCCCCCCCAAAAAAAAAA", "A.1.GGGGGGGGGGTTTTTTTTTT"])
        self.adata = ad.AnnData(
            X=sparse.csr_matrix([[3, 2, 0], [0, 0, 0], [1, 0, 1]]),
            obs=obs, var=pd.DataFrame(index=["g1", "g2", "g3"]),
            uns={"count_convention": "adata.X = exon + intron combined counts"})

    def run_metrics(self):
        self.adata.write_h5ad(self.matrix)
        return cell_metrics(self.matrix, self.gtf, self.samples, self.out)

    def test_cells_and_pooled_denominators(self):
        cells, summary = self.run_metrics()
        self.assertEqual(cells["sample"].tolist(), ["A.1", "B", "A.1"])
        self.assertEqual(cells["ligation"].str.len().tolist(), [9, 9, 10])
        self.assertEqual(cells["rt"].tolist(), ["A"*10, "A"*10, "T"*10])
        self.assertEqual(cells["assigned_counts"].tolist(), [5, 0, 2])
        self.assertEqual(cells["exon_counts"].tolist(), [4, 0, 2])
        self.assertEqual(cells["intron_counts"].tolist(), [1, 0, 0])
        self.assertEqual(cells["ambiguous"].tolist(), [1, 0, 2])
        self.assertEqual(cells["detected_genes"].tolist(), [2, 0, 2])
        self.assertTrue(pd.isna(cells.at[1, "pct_mt"]))
        self.assertEqual(summary["sample"].tolist(), self.samples)
        self.assertEqual(summary["cells"].tolist(), [1, 0, 2])
        self.assertEqual(summary.at[0, "assigned_counts"], 0)
        self.assertTrue(pd.isna(summary.at[0, "pct_coding"]))
        self.assertTrue(summary.iloc[1, 2:].isna().all())
        self.assertEqual(summary.at[2, "detected_genes"], 3)
        self.assertEqual(summary.at[2, "median_counts"], 3.5)
        self.assertAlmostEqual(summary.at[2, "pct_mt"], 100 * 4 / 7)
        self.assertAlmostEqual(summary.at[2, "pct_rrna"], 100 * 2 / 7)
        self.assertAlmostEqual(summary.at[2, "pct_coding"], 100 * 5 / 7)
        saved = pd.read_csv(self.out / "cell_metrics.tsv.gz", sep="\t")
        self.assertEqual(saved["cell"].tolist(), self.adata.obs_names.tolist())
        self.assertEqual((self.out / "cell_summary.tsv").read_text().splitlines()[2].rstrip(), "empty\t0")

    def test_incompatible_annotations_and_counts(self):
        self.samples.remove("B")
        with self.assertRaisesRegex(ValueError, "PCR sample"):
            self.run_metrics()
        self.samples.append("B")
        self.adata.var_names = ["mismatch", "g2", "g3"]
        with self.assertRaisesRegex(ValueError, "absent from GTF"):
            self.run_metrics()
        self.adata.var_names = ["g1", "g2", "g3"]
        self.adata.X[0, 0] = 2
        with self.assertRaisesRegex(ValueError, "assignment classes"):
            self.run_metrics()

    def test_gene_union_across_chunks(self):
        # The first and last rows have one shared and one distinct gene each.
        import numpy as np
        n = 2049
        seq = str.maketrans("0123", "ACGT")
        labels = ["A.1." + np.base_repr(i, base=4).zfill(19).translate(seq) for i in range(n)]
        self.adata = ad.AnnData(
            X=sparse.vstack([self.adata.X[:1], sparse.csr_matrix((n-2, 3), dtype=int),
                             self.adata.X[2:]], format="csr"),
            obs=self.adata.obs.iloc[[0] + [1]*(n-2) + [2]].set_axis(labels),
            var=self.adata.var, uns=self.adata.uns)
        _, summary = self.run_metrics()
        self.assertEqual(summary.at[2, "cells"], n)
        self.assertEqual(summary.at[2, "detected_genes"], 3)
        self.assertEqual(summary.at[2, "assigned_counts"], 7)


if __name__ == "__main__":
    unittest.main()
