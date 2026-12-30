"""Small synthetic pairing checks."""
import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import attach
import barcodes

SAMPLE = "test.pcr-1"
RT = b"ACGTACGTAC"
UMI = b"CGGCTATG"
LIG9 = b"AAAAAAAAA"
LIG10 = b"GGGGGGGGGG"
SEQ = LIG9 + b"CAGAGC" + UMI + RT


def fq(name, seq=b"GCTATC"):
    return b"@" + name + b"\n" + seq + b"\n+\n" + b"I" * len(seq) + b"\n"


class AttachTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.work = Path(temp.name)
        self.r1 = self.work / "lane1"
        self.r2 = self.work / "lane2.fq.gz"
        self.out = self.work / (SAMPLE + ".R2.fastq.gz")
        self.stats = self.work / (SAMPLE + ".attach.json")
        self.diagnostic = self.work / (SAMPLE + ".barcode_qc.tsv")
        self.bc = self.work / "barcodes"

    def custom(self):
        lig = self.work / "ligation.txt"
        lig.write_bytes(LIG9 + b"\n" + LIG10)
        rt = self.work / "rt.txt"
        rt.write_bytes(RT)
        barcodes.prepare(self.bc, rt=rt, ligation=lig)

    def run_cli(self, error=None):
        result = subprocess.run([sys.executable, "-B", attach.__file__, SAMPLE,
                                 self.r1, self.r2, self.bc],
                                cwd=self.work, capture_output=True, text=True)
        if error:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(error, result.stderr)
            self.assertFalse(self.out.exists() or self.stats.exists() or self.diagnostic.exists())
            return
        self.assertEqual(result.returncode, 0, result.stderr)
        return json.loads(self.stats.read_text())

    def test_mixed_compression_and_mates(self):
        self.custom()
        second = b"N" + LIG10[1:] + b"CAGAGC" + UMI + RT[:-1] + b"N"
        self.r1.write_bytes(gzip.compress(fq(b"x/1", SEQ) + fq(b"y 1:N:0:AC", second)
                                          + fq(b"z", b"N" * 34) + fq(b"q", SEQ[:-10] + b"N" * 10)))
        self.r2.write_bytes(fq(b"x/2") + fq(b"y 2:N:0:AC") + fq(b"z") + fq(b"q"))
        self.assertEqual(attach.preview(self.r1, self.r2), 4)
        self.assertEqual(self.run_cli(), {"raw": 4, "attached": 2})
        expected = fq(LIG9 + RT + b"," + UMI + b",x/2") + fq(LIG10 + RT + b"," + UMI + b",y 2:N:0:AC")
        self.assertEqual(gzip.decompress(self.out.read_bytes()), expected)
        self.assertEqual(self.diagnostic.read_text(), (
            "sample\traw\tlig_exact\tlig_corrected\tlig_unmatched\trt_exact\trt_corrected\t"
            "rt_unmatched\tattached\tumi_with_n\n"
            f"{SAMPLE}\t4\t2\t1\t1\t1\t1\t1\t2\t0\n"))

    def test_diagnostic_padding_and_umi_n(self):
        self.custom()
        # A mismatch at the C added to the 9 bp lookup counts as corrected.
        accepted = LIG9 + b"TAGAGC" + b"NNNCTATG" + RT
        rejected = LIG10 + b"CAGAGC" + b"NNNNNNNN" + b"N" * 10
        self.r1.write_bytes(fq(b"a", accepted) + fq(b"b", rejected))
        self.r2.write_bytes(fq(b"a") + fq(b"b"))
        self.assertEqual(self.run_cli(), {"raw": 2, "attached": 1})
        self.assertEqual(self.diagnostic.read_text().splitlines()[1],
                         f"{SAMPLE}\t2\t1\t1\t0\t1\t0\t1\t1\t1")
        self.assertEqual(gzip.decompress(self.out.read_bytes()),
                         fq(LIG9 + RT + b",NNNCTATG,a"))

    def test_preview_failures(self):
        for left, right, error in [
            (b"", b"", "empty FASTQ"),
            (fq(b"x/2"), fq(b"x/1"), "wrong /mate"),
            (fq(b"x 2:N:0:AA"), fq(b"x 1:N:0:AA"), "wrong Illumina"),
            (fq(b"x/1 1:N:0:AA"), fq(b"x/2 1:N:0:AA"), "wrong Illumina"),
            (fq(b"x"), fq(b"x")[:-2], "truncated"),
            (fq(b"x"), fq(b"x")[:-2] + b"\n", "sequence or quality"),
            (fq(b"x"), fq(b"x").replace(b"+", b"-"), "separator"),
            (fq(b"x"), fq(b"x").replace(b"I", b" "), "sequence or quality"),
            (fq(b"x"), fq(b"x") + fq(b"y"), "unequal"),
        ]:
            self.r1.write_bytes(left)
            self.r2.write_bytes(right)
            with self.subTest(error=error), self.assertRaisesRegex(ValueError, error):
                attach.preview(self.r1, self.r2)
        with self.assertRaisesRegex(ValueError, "same file"):
            attach.preview(self.r1, self.r1)

    def test_late_mismatch_and_unmatched(self):
        self.custom()
        self.r1.write_bytes(fq(b"x", SEQ) * 101)
        self.r2.write_bytes(fq(b"x") * 100 + fq(b"y"))
        self.assertEqual(attach.preview(self.r1, self.r2), 100)
        self.run_cli("record 101: R1/R2 ID mismatch")
        self.r1.write_bytes(fq(b"x", b"N" * 34))
        self.r2.write_bytes(fq(b"x"))
        self.run_cli("no matching barcode")
        self.r2.write_bytes(gzip.compress(fq(b"x"))[:-5])
        self.run_cli("Compressed file ended")

    def test_bad_dictionary(self):
        self.custom()
        (self.bc / "RT_2_bc.pickle2").write_bytes(b"corrupt")
        self.run_cli("checksum mismatch")


if __name__ == "__main__":
    unittest.main()
