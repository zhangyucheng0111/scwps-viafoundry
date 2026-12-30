import gzip
from importlib.util import find_spec
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))
RSCRIPT = Path(sys.prefix) / "bin/Rscript"
HAS_AD = find_spec("anndata") is not None
if HAS_AD:
    import anndata as ad
    import numpy as np
    import pandas as pd
    from scipy import sparse
    from singler import save_annotations, write_query


@unittest.skipUnless(HAS_AD, "Requires the sc_env_r interpreter")
class SingleRTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        n = 120
        cells = pd.DataFrame({"sample_id": ["PCR1"] * 3 + ["PCR2"] * 3,
                              "predicted_doublet": [False] * 6},
                             index=[f"cell_{i}" for i in range(6)])
        genes = pd.DataFrame({"gene_id": [f"WB{i}" for i in range(1, n+1)]},
                             index=[f"gene{i}" for i in range(1, n+1)])
        counts = np.ones((6, n))
        for i in range(6):
            start = (i % 3) * 30
            counts[i, start:start+30] = 30
        full = ad.AnnData(X=sparse.csr_matrix(np.log1p(counts)), obs=cells, var=genes)
        full.obsm["X_umap"] = np.arange(12).reshape(6, 2)
        full.raw = full
        self.query = full[:, :3].copy()
        self.wormbase = self.root / "wormbase.csv"
        names = [f"gene{i}" for i in range(1, n-1)] + ["rpl-1", "RPS-7"]
        pd.DataFrame({"WormBase Gene ID": genes["gene_id"], "Gene Name": names}).to_csv(
            self.wormbase, encoding="utf-8-sig", index=False)

    def test_query_uses_full_genes_and_checks_doublets(self):
        write_query(self.query, self.root)
        self.assertEqual(len((self.root / "genes.txt").read_text().splitlines()), 120)
        data = np.fromfile(self.root / "data", dtype="<f8")
        np.testing.assert_array_equal(data, self.query.raw.X.data)
        self.query.obs.iloc[2, 1] = True
        with self.assertRaisesRegex(ValueError, "singlets"):
            write_query(self.query, self.root)
        self.query.raw = None
        with self.assertRaisesRegex(ValueError, "full-gene"):
            write_query(self.query, self.root)

    def test_pruned_and_original_labels_and_order(self):
        self.query.obs_names = self.query.obs_names.astype("string")
        table = self.root / "singleR_cell_annotations.tsv"
        calls = pd.DataFrame({"cell": self.query.obs_names, "singleR_label": ["A", "B"] * 3,
                              "singleR_pruned_label": ["A", "Unassigned", "A", "B", "A", "B"],
                              "singleR_delta_next": np.arange(6) / 10})
        calls.iloc[::-1].to_csv(table, sep="\t", index=False)
        with self.assertRaisesRegex(ValueError, "order"):
            save_annotations(self.query, self.root, self.wormbase)
        calls.to_csv(table, sep="\t", index=False)
        pd.DataFrame([dict(reference="ref", de_method="wilcox", SingleR_version="test",
                           n_shared_genes=120, n_excluded_rp=2, n_eligible_genes=118,
                           n_markers=10, n_workers=1, random_seed=111)]).to_csv(
            self.root / "singleR_input_summary.tsv", sep="\t", index=False)
        save_annotations(self.query, self.root, self.wormbase)
        annotated = ad.read_h5ad(self.root / "adata_singleR_annotated.h5ad")
        self.assertEqual(annotated.obs.loc["cell_1", "singleR_label"], "B")
        self.assertEqual(annotated.obs.loc["cell_1", "tissue"], "Unassigned")
        self.assertTrue(annotated.obs["singleR_pruned_label"].equals(annotated.obs["tissue"]))
        self.assertEqual((annotated.raw.X != self.query.raw.X).nnz, 0)
        np.testing.assert_array_equal(annotated.obsm["X_umap"], self.query.obsm["X_umap"])
        by_sample = pd.read_csv(self.root / "singleR_tissue_by_sample.tsv", sep="\t")
        np.testing.assert_allclose(by_sample.groupby("sample_id")["fraction"].sum(), 1)
        self.assertEqual(by_sample["n_cells"].sum(), self.query.n_obs)

    @unittest.skipUnless(RSCRIPT.exists(), "Requires sc_env_r Rscript and SingleR")
    def test_synthetic_seurat_and_wilcoxon(self):
        # Include one extra non-day-1 donor. Stage the doubly gzipped reference
        # in a temporary directory so this exercise does not access the atlas.
        env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        code = """
        suppressPackageStartupMessages(library(SeuratObject))
        set.seed(111)
        x <- matrix(rpois(120*36, 1), nrow=120)
        for (j in 1:36) {
            idx <- ((j-1) %% 3)*30 + 1:30
            x[idx,j] <- x[idx,j] + 30
        }
        rownames(x) <- c(paste0("gene", 1:118), "rpl-1", "RPS-7")
        colnames(x) <- paste0("ref", 1:36)
        obj <- CreateSeuratObject(counts=x)
        obj$orig.ident <- rep(c("N2D1", "N2D1R", "N2OPD1", "Other"), each=9)
        obj$tissue <- rep(c("A", "B", "C"), 12)
        LayerData(obj, assay="RNA", layer="data") <- log1p(obj[["RNA"]]$counts)
        saveRDS(obj, "ref.rds")
        """
        subprocess.run([RSCRIPT, "--vanilla", "-e", code], cwd=self.root, env=env, check=True)
        with gzip.open(self.root / "ref.rds.gz", "wb") as out:
            out.write((self.root / "ref.rds").read_bytes())
        self.query.write_h5ad(self.root / "query.h5ad")
        subprocess.run([sys.executable, "-B", SCRIPTS / "singler.py", "--matrix", "query.h5ad",
                        "--reference", "ref.rds.gz", "--wormbase", self.wormbase,
                        "--workers", "1", "--out", "out"], cwd=self.root, env=env, check=True)
        output = self.root / "out"
        info = pd.read_csv(output / "singleR_input_summary.tsv", sep="\t").iloc[0]
        self.assertEqual(info.n_reference_cells, 27)
        self.assertEqual(info.n_shared_genes, 120)
        self.assertEqual(info.n_eligible_genes, 118)
        self.assertEqual(info.de_method, "wilcox")
        markers = pd.read_csv(output / "singleR_markers.tsv", sep="\t")["gene_id"]
        self.assertFalse(markers.isin(["WB119", "WB120"]).any())
        result = ad.read_h5ad(output / "adata_singleR_annotated.h5ad")
        self.assertEqual(result.obs["singleR_label"].tolist(), ["A", "B", "C"] * 2)


if __name__ == "__main__":
    unittest.main()
