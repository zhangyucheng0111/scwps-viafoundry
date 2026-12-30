"""Exercise the MultiQC wrapper without requiring the full binary environment."""
import csv
import json
import os
import re
import subprocess
import sys
import tempfile
import unittest
from contextlib import chdir
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import run_multiqc as runner


class MultiqcTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.output = self.work / "multiqc"
        self.samples = ("sample.sam_1.trimmed-", "sample.sam_2.trimmed-")
        (self.work / "sample_ID.txt").write_text("\n".join(self.samples))
        self.real = self.work / "staged_report"
        self.real.write_text("data")

    def stage(self, mode, skipped=None):
        for sid in self.samples:
            files = [f"star/{sid}Log.final.out", f"trim/{sid}.R2.fastq.gz_trimming_report.txt"]
            files.extend(f"fastqc/{sid}.{tag}_fastqc.zip" for tag in runner.TAGS[mode])
            if mode == "full":
                picard = f"picard/{sid}.picard/{sid}"
                rseqc = f"rseqc/{sid}.rseqc/{sid}"
                if skipped == "empty":
                    files.extend([f"{picard}.skipped.txt", f"{rseqc}.skipped.txt"])
                else:
                    files.extend([f"{picard}.alignment_summary_metrics", f"{rseqc}.read_distribution.txt"])
                    files.append(f"{rseqc}.infer_skipped.txt" if skipped else f"{rseqc}.infer_experiment.txt")
            for filename in files:
                link = self.work / filename
                link.parent.mkdir(exist_ok=True, parents=True)
                link.symlink_to(self.real)

    def ledger(self, sources):
        data = self.output / "multiqc_data"
        data.mkdir(parents=True, exist_ok=True)
        (self.output / "multiqc_report.html").write_text("<html>Report</html>")
        with (data / "multiqc_sources.txt").open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["Module", "Section", "Sample Name", "Source"])
            for s in sources:
                if not s.skipped:
                    writer.writerow([s.module, s.component, s.name, s.path])

    def coverage(self):
        with (self.output / "source_coverage.tsv").open() as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    def test_offline_run_and_sample_names(self):
        self.stage("standard")
        sources, files = runner.inputs(self.work, "standard")

        def fake_multiqc(cmd, **kwargs):
            self.assertEqual(cmd[0], "/qc/bin/multiqc")
            for flag in ("--no-version-check", "--no-megaqc-upload", "--no-ai", "--no-ansi"):
                self.assertIn(flag, cmd)
            self.assertEqual(kwargs["stdin"], subprocess.DEVNULL)
            self.assertNotIn("MULTIQC_CONFIG_PATH", kwargs["env"])
            self.assertNotIn("MEGAQC_ACCESS_TOKEN", kwargs["env"])
            config = json.loads(cmd[cmd.index("--cl-config") + 1])
            self.assertTrue(config["use_filename_as_sample_name"])
            self.assertIsNone(config["megaqc_url"])
            regex = config["fn_clean_exts"][0]["pattern"]
            for src in sources:
                self.assertEqual(re.sub(regex, "", src.path.name), src.name)
            manifest = Path(cmd[cmd.index("--file-list") + 1])
            self.assertEqual(manifest.read_text().splitlines(), list(map(str, files)))
            self.ledger(sources)

        with chdir(self.work), patch.dict(os.environ, QC_BIN="/qc/bin",
                                         MULTIQC_CONFIG_PATH="/other", MEGAQC_ACCESS_TOKEN="test"):
            with patch.object(subprocess, "run", side_effect=fake_multiqc):
                runner.run("standard")
            with self.assertRaisesRegex(ValueError, "already exists"):
                runner.run("standard")
        self.assertEqual(len(self.coverage()), 6)
        self.assertEqual({x["status"] for x in self.coverage()}, {"included"})

    def test_staged_and_parsed_are_both_required(self):
        self.stage("full")
        sources, paths = runner.inputs(self.work, "full")
        self.assertEqual(len(paths), 18)
        for src in sources:
            self.assertEqual(re.sub(runner.SUFFIX, "", src.path.name), src.name)
        self.ledger(sources)
        runner.check_coverage(sources, self.output)
        self.assertEqual(sum(x["module"] == "FastQC" for x in self.coverage()), 8)
        for index in range(9):
            self.ledger(sources[:index] + sources[index + 1:])
            with self.subTest(index=index), self.assertRaisesRegex(ValueError, "Missing"):
                runner.check_coverage(sources, self.output)
            self.assertEqual(sum(x["status"] == "missing" for x in self.coverage()), 1)
        for wrong in (sources[0]._replace(name="sample"), sources[0]._replace(path=sources[1].path)):
            self.ledger([wrong] + sources[1:])
            with self.assertRaisesRegex(ValueError, "mislabelled"):
                runner.check_coverage(sources, self.output)

    def test_uninformative_strand(self):
        self.stage("full", skipped="strand")
        sources, paths = runner.inputs(self.work, "full")
        self.assertEqual(len(paths), 16)
        self.ledger(sources)
        runner.check_coverage(sources, self.output)
        skipped = [x["component"] for x in self.coverage() if x["status"] == "skipped"]
        self.assertEqual(skipped, ["infer_experiment"] * 2)

    def test_empty_alignment_markers(self):
        self.stage("full", skipped="empty")
        sources, paths = runner.inputs(self.work, "full")
        self.assertEqual(len(paths), 12)
        self.ledger(sources)
        runner.check_coverage(sources, self.output)
        self.assertEqual(sum(x["status"] == "skipped" for x in self.coverage()), 6)
        sid = self.samples[0]
        (self.work / f"picard/{sid}.picard/{sid}.skipped.txt").unlink()
        with self.assertRaisesRegex(ValueError, "disagree"):
            runner.inputs(self.work, "full")

    def test_missing_inputs(self):
        self.stage("standard")
        with self.assertRaisesRegex(ValueError, "rawR1"):
            runner.inputs(self.work, "full")


if __name__ == "__main__":
    unittest.main()
