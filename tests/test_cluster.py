"""Test cell validation and the notebook 05 AnnData contract in sc_env_r."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import cluster


def singlets():
    rng = np.random.default_rng(42)
    counts = rng.poisson(np.geomspace(0.08, 6, 2200), size=(96, 2200))
    counts[:, 0] = 0  # must survive in .raw even after min_cells=3
    x = sparse.csr_matrix(counts)
    obs = pd.DataFrame({
        "sample_id": ["PCR.A"] * 48 + ["PCR.B"] * 48,
        "RT_barcode": "GCTTACTTGA", "ligation_barcode": "CGGCTATGG",
        "predicted_doublet": False, "total_counts": counts.sum(axis=1),
        "n_genes_by_counts": np.diff(x.indptr), "pct_counts_is_ribosomal": 0.0,
    }, index=[f"c{i}" for i in range(x.shape[0])])
    var = pd.DataFrame(index=[f"g{i}" for i in range(x.shape[1])])
    var["gene_id"] = var.index
    return ad.AnnData(X=x, obs=obs, var=var)


class ClusterTests(unittest.TestCase):
    def test_missing_or_doublet_calls(self):
        a = singlets()
        a.obs["predicted_doublet"] = "False"
        with self.assertRaisesRegex(ValueError, "boolean"):
            cluster.validate(a)
        a.obs["predicted_doublet"] = True
        with self.assertRaisesRegex(ValueError, "singlets"):
            cluster.validate(a)
        del a.obs["predicted_doublet"]
        with self.assertRaisesRegex(ValueError, "Missing"):
            cluster.validate(a)

    def test_counts_and_pca_requirements(self):
        a = singlets()
        with self.assertRaisesRegex(ValueError, "50 singlets"):
            cluster.validate(a[:50, :].copy())
        a.obs["total_counts"] += 1
        with self.assertRaisesRegex(ValueError, "total_counts"):
            cluster.validate(a)
        a.X = a.X.astype(float)
        a.X.data[0] = 0.5
        with self.assertRaisesRegex(ValueError, "integer"):
            cluster.validate(a)

    def test_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            a = singlets()
            a.write_h5ad(work / "input.h5ad")
            env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
            env.setdefault("NUMBA_CACHE_DIR", str(work / ".numba"))
            env.setdefault("MPLCONFIGDIR", str(work / ".mpl"))
            subprocess.run([sys.executable, "-B", cluster.__file__, "--matrix", "input.h5ad",
                            "--out", "cluster", "--workers", "2"], check=True, cwd=work, env=env)
            out = work / "cluster"
            b = ad.read_h5ad(out / "adata_clustered.h5ad")
            summary = pd.read_csv(out / "cluster_summary.tsv", sep="\t")
            coords = pd.read_csv(out / "umap.tsv", sep="\t", index_col="cell_id")
            self.assertTrue(a.obs_names.equals(b.obs_names) and b.obs_names.equals(coords.index))
            self.assertTrue(b.raw.var_names.equals(a.var_names))
            self.assertEqual(b.raw.shape, a.shape)
            self.assertEqual(b.shape, (96, 2000))
            self.assertNotIn("g0", b.var_names)
            self.assertEqual(b.uns["hvg"]["flavor"], "seurat_v3")
            self.assertEqual(b.obsm["X_pca"].shape, (96, 50))
            self.assertEqual(b.uns["neighbors"]["params"]["n_pcs"], 30)
            self.assertEqual(b.uns["neighbors"]["params"]["n_neighbors"], 15)
            self.assertEqual(b.uns["preprocessing_and_cluster"]["random_seed"], 111)
            self.assertTrue(np.array_equal(a.obs["total_counts"], b.obs["total_counts"]))
            indices = a.var_names.get_indexer(b.var_names)
            self.assertEqual((a.X[:, indices] != b.layers["counts"]).nnz, 0)
            norm = np.log1p(a.X.toarray() * (10000 / a.obs["total_counts"].to_numpy()[:, None]))
            np.testing.assert_allclose(b.raw.X.toarray(), norm, rtol=1e-5)
            np.testing.assert_allclose(b.X.toarray(), norm[:, indices], rtol=1e-5)
            np.testing.assert_allclose(coords[["UMAP_1", "UMAP_2"]], b.obsm["X_umap"], rtol=1e-6)
            self.assertEqual(summary.resolution.tolist(), [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.6, 2.0])
            for row in summary.itertuples():
                key = f"leiden_r{row.resolution:.1f}".replace(".", "_")
                self.assertEqual(row.cluster_key, key)
                self.assertEqual(row.n_clusters, b.obs[key].nunique())
                self.assertEqual(row.n_cells, a.n_obs)
                self.assertEqual(coords[key].astype(str).tolist(), b.obs[key].astype(str).tolist())


if __name__ == "__main__":
    unittest.main()
