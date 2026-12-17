"""Small counterexamples for each biological and numerical assumption."""
import unittest

from airway.effects import responses, screen, summarize
from airway.normalize import normalize, size_factors


class NormalizationTests(unittest.TestCase):
    def test_reference_uses_only_positive_genes(self):
        counts = {"a": (1, 4), "b": (5, 20), "excluded": (0, 10)}
        sf, n = size_factors(counts)
        self.assertEqual(n, 2)
        self.assertAlmostEqual(sf[0], 0.5)
        self.assertAlmostEqual(sf[1], 2)

    def test_reference_required(self):
        with self.assertRaises(ValueError):
            size_factors({"a": (0, 1), "b": (1, 0)})

    def test_condition_specific_expression_retained(self):
        counts = {"a": (0, 20) * 4, "b": (0, 0) + (0, 20) * 3}
        passed = dict(normalize(counts, (2,) * 8))
        self.assertEqual(passed, {"a": (0, 10) * 4})


class EffectTests(unittest.TestCase):
    def test_equal_and_zero_counts(self):
        r, = responses({"a": (0, 0, 10, 10) * 2})
        self.assertEqual(r.mean, 0)
        self.assertFalse(r.concordant)

    def test_reversing_treatment_reverses_sign(self):
        a, b = responses({"a": (1, 4) * 4, "b": (4, 1) * 4})
        self.assertAlmostEqual(a.mean, -b.mean)
        self.assertEqual(screen([a, b])["total"]["both"], 2)

    def test_one_influential_donor(self):
        r = summarize("a", (0.2, 0.2, 0.2, 4.2))
        self.assertTrue(r.concordant)
        self.assertGreater(r.mean, 1)
        self.assertAlmostEqual(r.omitted[3], 0.2)
        self.assertFalse(r.survives())

    def test_omission_alone_allows_reversal(self):
        r = summarize("a", (-2, -2, -2, 0.25))
        self.assertTrue(r.survives())
        self.assertFalse(r.concordant)
        self.assertEqual(screen([r])["down"]["both"], 0)

    def test_tie_fails_agreement(self):
        self.assertFalse(summarize("a", (0, 2, 2, 2)).concordant)

    def test_inclusive_threshold(self):
        r = summarize("a", (-1, -1, -1, -1))
        self.assertTrue(r.every_donor())
        self.assertEqual(screen([r])["down"]["both"], 1)
