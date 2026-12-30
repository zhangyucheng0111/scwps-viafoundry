"""Check the HTML actually displayed by ViaFoundry and cutoff boundary cases."""
import csv
from html.parser import HTMLParser
from pathlib import Path
import sys
import tempfile
import unittest

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from reporting import step_report
from umi import parse_cutoffs, prepare, summarize, distributions, check_matrix


class Tables(HTMLParser):
    def __init__(self):
        super().__init__()
        self.tables = []
        self.current = None

    def handle_starttag(self, tag, attrs):
        if tag == "table":
            self.tables.append([])
        if tag == "tr":
            self.tables[-1].append([])
        if tag in ("th","td"):
            self.current = ""

    def handle_data(self, data):
        if self.current is not None:
            self.current += data

    def handle_endtag(self, tag):
        if tag in ("th","td"):
            self.tables[-1][-1].append(self.current)
            self.current = None


def check_tables(directory, html):
    p = Tables()
    p.feed(html.read_text())
    for rows in p.tables:
        for i, key in enumerate(rows[0]):
            if key in ("reads", "previous reads", "diff"):
                for row in rows[1:]:
                    row[i] = row[i].replace(",", "")
    def read(name):
        with (directory / name).open() as f:
            return list(csv.reader(f, delimiter="\t"))
    assert p.tables[0] == read("step_read_summary_total.tsv")
    samples = read("step_read_summary.tsv")
    assert all(t[0] == samples[0] for t in p.tables[1:])
    assert [row for t in p.tables[1:] for row in t[1:]] == samples[1:]
    return len(p.tables) - 1


class Reports(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_step_cells_not_reformatted(self):
        for name, head, data in [("step_read_summary_total.tsv","", ""),
                                 ("step_read_summary.tsv", "sample\t", "A&B\t")]:
            (self.root / name).write_text(head + "tag\treads\tprevious reads\tdiff\tRatio by step\n" +
                data + "00_raw_R2\t123456789\t\t\t\n" + data + "final total counts\t11000\t123456789\t-12345\t0.81%\n")
        html = self.root / "qc_steps.html"
        step_report(self.root, html)
        self.assertEqual(check_tables(self.root, html), 1)
        self.assertIn("A&amp;B", html.read_text())
        self.assertIn("123,456,789", html.read_text())
        self.assertIn("-12,345", html.read_text())
        self.assertIn("11,000", html.read_text())

    def test_thresholds(self):
        self.assertEqual(parse_cutoffs(" 500，0,250,500 "), [0,250,500])
        self.assertEqual(parse_cutoffs("0"), [0])
        for value in ["1.5","-1","1,,2","1,","", "2e5","0;echo"]:
            with self.assertRaises(ValueError):
                parse_cutoffs(value)

    def test_counts_and_empty_groups(self):
        ribo = self.root / "ribosomalGenes.txt"
        ribo.write_text("WormBase Gene ID\nG1\n")
        names = [s + "." + b*19 for s, b in zip(["A.1","A.1","B","C"], "ACGT")]
        obs = pd.DataFrame(dict(unmatched_rate=[0, .1, .1, 0], UMI_count=[4,999,1000,99]), index=names)
        a = ad.AnnData(sparse.csr_matrix([[0,0],[25,225],[0,500],[11,89]]),
                       obs=obs, var=pd.DataFrame(dict(gene_id=["G1","G2"]), index=["G1","G2"]))
        a.uns["count_convention"] = "adata.X = exon + intron combined counts"
        matrix = self.root / "test.h5ad"
        a.write_h5ad(matrix)
        check_matrix(matrix, ribo)
        frame = prepare(a, ribo, 10)
        self.assertEqual(frame.n_counts.tolist(), [0,250,500,100])
        self.assertEqual(frame.pass_ribo.tolist(), [True,True,True,False])
        self.assertEqual(frame.sample_id.tolist(), ["A.1","A.1","B","C"])
        frame["pooled"] = "All"
        cutoffs = [0,250,500,501]
        summary = summarize(frame, "pooled", cutoffs)
        self.assertEqual(summary.n_cells.tolist(), [3,2,1,0])
        self.assertEqual(summary.total_UMI.tolist(), [750,750,500,0])
        self.assertEqual(summary.detected_genes_median[1], 1.5)
        self.assertTrue(np.isnan(summary.UMI_median[3]))
        by_pcr = summarize(frame, "sample_id", cutoffs)
        self.assertEqual(len(by_pcr), 12)
        self.assertTrue(by_pcr.loc[by_pcr.sample_id == "C", "cell_retained_pct"].isna().all())
        distributions(self.root, frame, summary, 10)
        freq = pd.read_csv(self.root / "umi_distribution.tsv.gz", sep="\t")
        for field in ["n_counts","n_genes"]:
            self.assertEqual(freq[freq.metric == field].groupby("cutoff").cells.sum().tolist(), [3,2,1])
        self.assertIn("data:image/png;base64,", (self.root / "umi_qc.html").read_text())


if __name__ == "__main__":
    unittest.main()
