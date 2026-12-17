"""Compare the full experiment to the independent base R calculation."""
from pathlib import Path
import tempfile
import unittest
from xml.etree import ElementTree

from airway.analysis import analyze
from airway.figure import example_figure
from airway.tables import write_tables

ROOT = Path(__file__).resolve().parents[1]


class ExperimentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = analyze(ROOT / "data")

    def test_reference_counts(self):
        stats = self.result.summary
        self.assertEqual((stats["genes"], stats["reference"], stats["retained"]),
                         (63677, 18870, 15994))
        self.assertEqual(stats["screen"]["total"],
                         dict(large=1049, agree=1004, omit=722, both=716, every=409))
        self.assertEqual(stats["screen"]["up"]["both"], 377)
        self.assertEqual(stats["screen"]["down"]["both"], 339)

    def test_marker_and_reversal(self):
        index = {row.gene: row for row in self.result.rows}
        self.assertAlmostEqual(2**index["ENSG00000103196"].mean, 6.17861, places=5)
        gli1 = index["ENSG00000111087"]
        self.assertTrue(gli1.survives())
        self.assertFalse(gli1.concordant)
        self.assertGreater(gli1.effects[self.result.donors.index("N61311")], 0)

    def test_saved_results_match(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            write_tables(self.result, out)
            svg = example_figure(self.result)
            ElementTree.fromstring(svg)
            (out / "donors.svg").write_text(svg, encoding="utf-8")
            for name in ("samples.tsv", "summary.json", "donors.svg"):
                expected = (ROOT / "results" / name).read_bytes()
                self.assertEqual((out / name).read_bytes(), expected, name)
            lines = (out / "effects.tsv").read_text().splitlines()
            self.assertEqual(len(lines), 15995)
            self.assertEqual(sum(row.split("\t")[-2] == "1" for row in lines[1:]), 716)
