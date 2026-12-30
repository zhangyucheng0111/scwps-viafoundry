"""Run from any directory with python3 -B tests/test_barcodes.py."""
import hashlib
import json
import pickle
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import barcodes

PY2 = Path.home() / ".conda/envs/sci3_py2/bin/python"


def lookup(path):
    # Only read test outputs and trusted packaged/archived dictionaries.
    with path.open("rb") as stream:
        return pickle.load(stream, encoding="bytes")


class BarcodeTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.work = Path(temp.name)
        self.out = self.work / "input"

    def build(self, *args):
        subprocess.run([sys.executable, "-B", barcodes.__file__, "--out", self.out, *args],
                       check=True, stdout=subprocess.PIPE)
        info = json.loads((self.out / "manifest.json").read_text())
        for name in barcodes.FILES:
            digest = hashlib.sha256((self.out / name).read_bytes()).hexdigest()
            self.assertEqual(info["sha256"][name], digest)
        return info

    def test_full(self):
        info = self.build()
        self.assertEqual(set(info["source"].values()), {"full"})
        self.assertEqual((info["rt_count"], info["ligation_count"], info["combined_count"]),
                         (96, 192, 18432))
        for stem, size in (("RT_2_bc", 3936), ("ligation_1_bc", 7866)):
            records = (self.out / (stem + ".txt")).read_bytes().splitlines()
            reference = lookup(self.out / (stem + ".pickle2"))
            self.assertEqual(len(reference), size)
            self.assertEqual(barcodes.make_lookup(records), reference)
        with self.assertRaisesRegex(ValueError, "already exists"):
            barcodes.prepare(self.out)

    def test_ligation_order_and_padding(self):
        lig = self.work / "custom.txt"
        lig.write_bytes(b"AAAAAAAAA\r\nTTAAAAAAAC")
        info = self.build("--ligation", lig)
        self.assertEqual(info["source"]["rt"], "full")
        mapping = lookup(self.out / "ligation_1_bc.pickle2")
        self.assertEqual(mapping[b"AAAAAAAAAN"], b"AAAAAAAAA")
        self.assertEqual(mapping[b"TAAAAAAAAC"], b"AAAAAAAAA")
        reverse = barcodes.make_lookup(lig.read_bytes().splitlines()[::-1])
        self.assertEqual(reverse[b"TAAAAAAAAC"], b"TTAAAAAAAC")

    @unittest.skipUnless(PY2.is_file(), "requires legacy sci3 Python 2")
    def test_python2_strings(self):
        lig = self.work / "lig.txt"
        lig.write_bytes(b"AAAAAAAAA")
        self.build("--ligation", lig)
        subprocess.run([PY2, "-B", "-c", """
import pickle, sys
for name in ('RT_2_bc.pickle2', 'ligation_1_bc.pickle2'):
    with open(sys.argv[1] + '/' + name, 'rb') as stream:
        m = pickle.load(stream)
    assert all(type(k) == type(v) == str for k,v in m.items())
assert m['AAAAAAAAAN'] == 'AAAAAAAAA'
""", self.out], check=True)

    def test_invalid_whitelists(self):
        bad = self.work / "bad.txt"
        for seq in (b"", b"ACGT", b"ACGTACGTAN", b"AAAAAAAAA\nAAAAAAAAA",
                    b"AAAAAAAAA\nAAAAAAAAAC", b"AAAAAAAAA\nTAAAAAAAA", b"\x80\x02}q\x00."):
            bad.write_bytes(seq)
            with self.subTest(seq=seq), self.assertRaises(ValueError):
                barcodes.prepare(self.out, ligation=bad)
            self.assertFalse(self.out.exists())

    def test_corrupt_package(self):
        copy = self.work / "copy"
        shutil.copytree(barcodes.FULL, copy)
        (copy / "RT_2_bc.pickle2").write_bytes(b"bad")
        with patch.object(barcodes, "FULL", copy), self.assertRaisesRegex(ValueError, "checksum"):
            barcodes.prepare(self.out)
        self.assertFalse(self.out.exists())


if __name__ == "__main__":
    unittest.main()
