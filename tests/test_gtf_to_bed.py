import gzip
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from gtf_to_bed import bed_rows, convert


def feature(kind, start, end, name="tx", strand="+", chrom="I"):
    return (f'{chrom}\tWB\t{kind}\t{start}\t{end}\t.\t{strand}\t.\t'
            f'gene_id "g"; transcript_id "{name}";\n')


class BedTests(unittest.TestCase):
    def test_negative_strand_coordinates_and_stop_codon(self):
        records = [
            feature("exon", 31, 42, strand="-"),
            feature("exon", 1, 15, strand="-"),
            feature("CDS", 31, 39, strand="-"),
            feature("CDS", 7, 15, strand="-"),
            feature("stop_codon", 4, 6, strand="-"),
        ]
        self.assertEqual(list(bed_rows(records)), [
            ("I", 0, 42, "tx", 0, "-", 3, 39, 0, 2, "15,12", "0,30")
        ])

    def test_compressed_gtf_alternative_isoforms_and_noncoding(self):
        records = [
            "#!genebuild-version WS298\n",
            feature("exon", 20, 32, name="nc"),
            feature("exon", 20, 32, name="nc"),
            feature("exon", 16, 32),
            feature("CDS", 17, 28),
            feature("stop_codon", 29, 31),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / "genes.gtf.gz"
            output = Path(tmp) / "genes.bed"
            with gzip.open(source, "wt") as stream:
                stream.writelines(records)
            convert(source, output)
            self.assertEqual(output.read_text().splitlines(), [
                "I\t15\t32\ttx\t0\t+\t16\t31\t0\t1\t17\t0",
                "I\t19\t32\tnc\t0\t+\t19\t19\t0\t1\t13\t0",
            ])

    def test_invalid_reference(self):
        exon = feature("exon", 100, 200)
        for message, lines in [
            ("no transcript exons", ["#empty\n"]),
            ("nine GTF columns", ["invalid"]),
            ("missing transcript_id", [exon.replace("transcript_id", "exon_id")]),
            ("invalid coordinates", [feature("exon", 0, 1)]),
            ("conflicting loci", [exon, feature("exon", 1, 20, chrom="X")]),
            ("overlapping exons", [exon, feature("exon", 200, 210)]),
            ("outside exons", [exon, feature("CDS", 90, 110)]),
            ("without transcript exons", [exon, feature("CDS", 90, 110, name="other")]),
        ]:
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                list(bed_rows(lines))


if __name__ == "__main__":
    unittest.main()
