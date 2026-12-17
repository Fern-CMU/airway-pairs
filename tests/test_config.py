"""Profile comparisons and consistency across output formats."""
import csv
import json
from pathlib import Path
import tempfile
import unittest
from xml.etree import ElementTree

from airway.analysis import analyze
from airway.config import DEFAULT, Settings
from airway.figure import example_figure
from airway.tables import write_tables

ROOT = DEFAULT.parents[1]


class ConfigurationTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)
        self.profile = self.out / "input.json"

    def settings(self, **changes):
        config = json.loads(DEFAULT.read_text())
        config.update(changes)
        self.profile.write_text(json.dumps(config))
        return Settings.load(self.profile)

    def test_invalid_settings(self):
        for override in (dict(min_count=-1), dict(min_samples=0), dict(min_samples=9),
                         dict(min_samples=True), dict(count_grid="5"),
                         dict(log2fc_threshold=0), dict(pseudocount=float("nan")),
                         dict(pseudocount_grid=[float("inf")]), dict(mn_count=10)):
            with self.subTest(override=override), self.assertRaises(ValueError):
                self.settings(**override)
        for raw in ['{}', '{"min_count": 10, "min_count": 20}']:
            self.profile.write_text(raw)
            with self.assertRaises(ValueError):
                Settings.load(self.profile)

    def test_unique_scenarios(self):
        s = self.settings(min_count=20, pseudocount=1, count_grid=[10, 20, 10])
        self.assertEqual(list(s.scenarios()), [(20, 1), (10, 1), (20, 0.5)])

    def test_strict_profile_is_a_subset(self):
        default = Settings.load()
        strict = Settings.load(DEFAULT.with_name("strict.json"))
        self.assertEqual(default.__dict__ | {"min_count": 20}, strict.__dict__)
        def selected(settings):
            result = analyze(ROOT / "data", settings)
            return {r.gene for r in result.rows if r.passes_both(settings.log2fc_threshold)}
        original, retained = selected(default), selected(strict)
        self.assertEqual((len(original), len(retained)), (716, 612))
        self.assertTrue(retained < original)

    def test_nondefault_cutoffs_reach_all_outputs(self):
        settings = self.settings(log2fc_threshold=1.5, min_samples=6, pseudocount=1,
                                 count_grid=[], pseudocount_grid=[])
        result = analyze(ROOT / "data", settings)
        write_tables(result, self.out)
        self.assertEqual(Settings.load(self.out / "config.json"), settings)
        stats = json.loads((self.out / "summary.json").read_text())
        totals = stats["screen"]["total"]
        with (self.out / "effects.tsv").open() as handle:
            table = list(csv.DictReader(handle, delimiter="\t"))
        for column, key in [("large", "large"), ("omission_pass", "omit"),
                            ("both", "both"), ("every_donor", "every")]:
            self.assertEqual(sum(int(row[column]) for row in table), totals[key])
        self.assertEqual(totals["large"], sum(abs(r.mean) >= 1.5 for r in result.rows))
        self.assertEqual(totals["both"], stats["sensitivity"][0]["both"])
        self.assertLess(len(table), 15994)
        plot = example_figure(result)
        self.assertIn("cutoff of 1.5", plot)
        self.assertIn("plus 1.", plot)
        self.assertIn('x="422" y="182" width="336"', plot)

    def test_no_genes_pass(self):
        s = self.settings(min_count=10**8, count_grid=[], pseudocount_grid=[])
        result = analyze(ROOT / "data", s)
        self.assertEqual(result.summary["screen"]["total"]["both"], 0)
        write_tables(result, self.out)
        self.assertEqual(len((self.out / "effects.tsv").read_text().splitlines()), 1)
        plot = example_figure(result)
        ElementTree.fromstring(plot)
        self.assertIn("Filtered out: CRISPLD2, GLI1", plot)
        self.assertNotIn("rose in all donors", plot)
