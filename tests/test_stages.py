"""Ensure the file boundary never rounds values used in scientific decisions."""
from pathlib import Path
import tempfile
import unittest

from airway.analysis import analyze_prepared
from airway.config import Settings
from airway.figure import example_figure
from airway.inputs import Sample
from airway.prepare import Prepared
from airway.stages import run_plot, run_screen


class StageTests(unittest.TestCase):
    def setUp(self):
        workspace = tempfile.TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        self.root = Path(workspace.name)
        self.matrix = self.root / "normalized.json.gz"
        samples = [Sample(f"run{i}", f"donor{i//2}", treatment, f"geo{i}")
                   for i, treatment in enumerate(["untrt", "trt"] * 4)]
        # At eight decimal places, both genes would qualify at a floor of ten.
        self.prepared = Prepared(samples, [10] * 8, (1.00000000001,) * 8, 2, {
            "ENSG00000103196": (9.99999999999, 2.0) * 4,
            "ENSG00000111087": (10.00000000001, 2.0) * 4,
        })
        self.prepared.save(self.matrix)

    def test_matrix_keeps_threshold_precision(self):
        loaded = Prepared.load(self.matrix)
        self.assertEqual(loaded, self.prepared)
        result = analyze_prepared(loaded, Settings.load())
        self.assertEqual([row.gene for row in result.rows], ["ENSG00000111087"])

    def test_figure_recovers_from_only_plot_data_and_settings(self):
        settings = Settings.load()
        settings.save(self.root / "input.json")
        folder = self.root / "profile"
        run_screen(self.matrix, self.root / "input.json", folder)
        self.matrix.unlink()
        for name in ("effects.tsv", "samples.tsv", "summary.json"):
            (folder / name).unlink()
        run_plot(folder)
        expected = example_figure(analyze_prepared(self.prepared, settings))
        self.assertEqual((folder / "donors.svg").read_text(encoding="utf-8"), expected)

    def test_unreadable_matrix_fails_before_any_profile_outputs(self):
        self.matrix.write_bytes(b"bad gzip data")
        settings = self.root / "settings.json"
        Settings.load().save(settings)
        with self.assertRaises(OSError):
            run_screen(self.matrix, settings, self.root / "profile")
        self.assertFalse((self.root / "profile").exists())
