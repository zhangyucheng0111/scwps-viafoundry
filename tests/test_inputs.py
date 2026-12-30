import json
from pathlib import Path
import re
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from preflight import discover


class InputTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.raw = self.root / 'data set'
        self.raw.mkdir()

    def sources(self, **opts):
        return list(discover(dict(launch_dir=str(self.root), **opts)))

    def add(self, *names):
        for name in names:
            (self.raw / name).write_bytes(b"sample")

    def test_folder(self):
        self.add("lib_1.fq.gz", "lib_2.fq.gz", "lib1.R1.fastq", "lib1.R2.fastq",
                 "lib1.S1_L001_R1_001.fastq.gz", "lib1.S1_L001_R2_001.fastq.gz", "md5.txt")
        pairs = self.sources(reads='data set')
        self.assertEqual([x[0] for x in pairs], ['lib', 'lib1', 'lib1.S1_L001'])
        self.assertEqual(self.sources(reads='data set/*_{1,2}.fq.gz'), pairs[:1])
        self.assertEqual(self.sources(read1=str(pairs[1][1]), read2=str(pairs[1][2])), pairs[1:2])

    def test_missing_duplicate_and_swapped(self):
        self.add("test_1.fq")
        with self.assertRaisesRegex(ValueError, "Missing mate"):
            self.sources(reads='data set')
        self.add("test_2.fq", "test_R1.fastq.gz")
        with self.assertRaisesRegex(ValueError, "Duplicate R1"):
            self.sources(reads='data set')
        with self.assertRaisesRegex(ValueError, "Conflicting"):
            self.sources(read1='data set/test_2.fq', read2='data set/test_1.fq')
        with self.assertRaisesRegex(ValueError, "either"):
            self.sources(reads='data set', read1='test_1.fq')

    def test_shared_file(self):
        self.add("test_1.fq")
        (self.raw / "test_2.fq").symlink_to("test_1.fq")
        with self.assertRaisesRegex(ValueError, "Duplicate FASTQ"):
            self.sources(reads='data set')

    def test_schema_defaults(self):
        schema = json.loads((ROOT / 'nextflow_schema.json').read_text())
        props = {}
        for group in schema['definitions'].values():
            self.assertFalse(props.keys() & group['properties'].keys())
            props.update(group['properties'])
        config = (ROOT / 'nextflow.config').read_text().split('params {', 1)[1].split('}', 1)[0]
        lines = dict(re.findall(r"^\s*(\w+)\s*=\s*(.+)$", config, re.M))
        self.assertEqual(set(lines) - {'outdir'}, set(props))
        for key, field in props.items():
            if 'default' in field:
                self.assertEqual(lines[key].strip("'"), str(field['default']).lower()
                                 if field['type'] == 'boolean' else str(field['default']))
            else:
                self.assertEqual(lines[key], "null")


if __name__ == "__main__":
    unittest.main()
