"""Tests for malformed input and donor alignment."""
import tempfile
from pathlib import Path
import unittest

from airway.inputs import read_counts, read_samples, verify_inputs


class InputTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.directory = Path(tmp.name)
        self.key = self.directory / "samples.tsv"
        self.matrix = self.directory / "counts.tsv"
        self.header = "run\tdonor\tcondition\tgeo\n"
        self.records = [f"r{i}\td{i//2}\t{c}\tg{i}\n" for i, c in
                        enumerate(["untrt", "trt"] * 4)]
        self.key.write_text(self.header + "".join(reversed(self.records)))
        self.samples = read_samples(self.key)
        self.columns = "gene\t" + "\t".join(f"r{i}" for i in reversed(range(8))) + "\n"
        self.row = "ENSG00000000001\t8\t7\t6\t5\t4\t3\t2\t1\n"

    def test_pair_by_labels(self):
        self.matrix.write_text(self.columns + self.row)
        counts = read_counts(self.matrix, self.samples)
        self.assertEqual(list(counts.values()), [tuple(range(1, 9))])

    def test_missing_duplicate_or_invalid_labels(self):
        base = self.header + "".join(self.records)
        for bad in [base.replace(self.records[0], ""), base.replace("r1", "r0"),
                    base.replace("g1", "g0"), base.replace("untrt", "trt"),
                    base.replace("untrt", "unknown")]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.key.write_text(bad)
                read_samples(self.key)

    def test_malformed_count_or_empty_library(self):
        for entry in ["-1", "1.5", "0", "", "NaN", "inf"]:
            with self.subTest(entry=entry), self.assertRaises(ValueError):
                self.matrix.write_text(self.columns + self.row.replace("\t8", "\t" + entry))
                read_counts(self.matrix, self.samples)

    def test_duplicate_genes_or_runs(self):
        for data in [self.columns + self.row * 2, self.columns.replace("r1", "r2") + self.row]:
            with self.assertRaises(ValueError):
                self.matrix.write_text(data)
                read_counts(self.matrix, self.samples)

    def test_wrong_checksum(self):
        self.matrix.write_text(self.columns + self.row)
        (self.directory / "SHA256SUMS").write_text("bad\nhash\n")
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            verify_inputs(self.directory)
