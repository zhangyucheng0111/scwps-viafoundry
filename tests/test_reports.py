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
from qc_report import render_extended
from reporting import STEP_COLUMNS, step_label, step_report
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
            if key in ("Count", "Previous count", "Removed"):
                for row in rows[1:]:
                    row[i] = row[i].replace(",", "")
    def read(name):
        with (directory / name).open() as f:
            rows = list(csv.reader(f, delimiter="\t"))
        tag = rows[0].index("tag")
        rows[0] = [STEP_COLUMNS.get(key, key) for key in rows[0]]
        for row in rows[1:]:
            row[tag] = step_label(row[tag])
        return rows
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

    def english_report(self, filename):
        html = (self.root / filename).read_text()
        self.assertIn('<html lang="en">', html)
        self.assertNotRegex(html, r"[\u3400-\u9fff]")
        return html

    def test_report_names(self):
        root = Path(__file__).resolve().parents[1]
        names = (root / "foundry.yml").read_text()
        self.assertEqual(names, (root / "tower.yml").read_text())
        self.assertNotRegex(names, r"[\u3400-\u9fff]")
        for term in ("MultiQC", "scWPS QC", "UMI", "PCR", "scDblFinder", "SingleR", "UMAP"):
            self.assertIn(term, names)

    def test_step_labels_and_counts(self):
        for name, head, data in [("step_read_summary_total.tsv","", ""),
                                 ("step_read_summary.tsv", "sample\t", "A&B\t")]:
            (self.root / name).write_text(head + "tag\treads\tprevious reads\tdiff\tRatio by step\n" +
                data + "00_raw_R2\t123456789\t\t\t\n" +
                data + "05_samtools_q20_mapped\t10000\t123456789\t123446789\t0.01%\n" +
                data + "final total counts\t11000\t10000\t-1000\t110.00%\n")
        before = {p: p.read_bytes() for p in self.root.glob("*.tsv")}
        html = self.root / "qc_steps.html"
        step_report(self.root, html)
        self.assertEqual(check_tables(self.root, html), 1)
        self.assertEqual(before, {p: p.read_bytes() for p in before})
        content = self.english_report(html.name)
        for label in ("A&amp;B", "123,456,789", "-1,000", "11,000", "00 · Raw R2 reads",
                      "05 · SAMtools alignments with MAPQ ≥ 20", "Final · UMIs assigned to genes",
                      "Previous count", "By PCR sample (1)"):
            self.assertIn(label, content)
        self.assertEqual(step_label("custom step"), "custom step")

    def test_extended_report(self):
        fields = ("pct_lig_corrected pct_lig_unmatched pct_rt_corrected pct_rt_unmatched pct_attached "
                  "pct_umi_n pct_adapter star_input pct_unique pct_multimap pct_unmapped pct_mismatch "
                  "pct_removed combinations zero_combinations kept_cells dedup_reads kept_reads cells "
                  "assigned_counts median_counts median_genes pct_mt pct_rrna pct_coding exon_counts "
                  "intron_counts ambiguous no_match")
        sample = dict.fromkeys(fields.split(), 0)
        sample.update(sample="PCR1", raw=1234567, pct_rt_corrected=1.25)
        render_extended(self.root, pd.DataFrame([sample]), {"PCR1": np.array([20, 100, 300])}, 100, 30)
        content = self.english_report("scwps_qc.html")
        for label in ("1,234,567", "1.25", "RT corrected (%)", "STAR input reads", "MAPQ ≥ 30",
                      "Gene assignment", "data:image/png;base64,"):
            self.assertIn(label, content)
        self.assertTrue((self.root / "barcode_rank.pdf").is_file())

    def test_thresholds(self):
        self.assertEqual(parse_cutoffs(" 500\uff0c0,250,500 "), [0,250,500])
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
        content = self.english_report("umi_qc.html")
        self.assertIn("UMI cutoff comparison", content)
        self.assertIn("Cells with zero counts", content)
        self.assertIn("UMIs retained (%)", content)
        self.assertEqual(content.count("data:image/png;base64,"), len(cutoffs))


if __name__ == "__main__":
    unittest.main()
