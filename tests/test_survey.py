"""Tie the published measurement table to the implementation."""

import unittest
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from scripts.survey import INCLINATIONS, SIZES, measure
from tests.foreground import foreground_flux, sweep


class SurveyTests(unittest.TestCase):
    def test_published_grid(self):
        path = Path(__file__).resolve().parents[1] / "data" / "inclinations.csv"
        rows = np.loadtxt(path, delimiter=",", skiprows=1)
        expected = [(i, n) for n in SIZES for i in INCLINATIONS]
        np.testing.assert_array_equal(rows[:, :2], expected)
        self.assertTrue(np.isfinite(rows).all())
        self.assertTrue(np.all(rows[:, 2] > 0))
        # Interior rays and higher orders are disjoint in this annulus.
        self.assertTrue(np.all(rows[:, 3:] >= 0))
        self.assertTrue(np.all(rows[:, 3:5].sum(axis=1) <= 1))
        self.assertTrue(np.all(rows[:, 5] <= rows[:, 4]))
        self.assertTrue(np.all(rows[rows[:, 0] == 0, 5] == 0))
        coarse = rows[rows[:, 1] == SIZES[0]]
        selection = coarse[[0, 7, 16, 17]]
        recomputed = list(measure(SIZES[0], selection[:, 0]))
        np.testing.assert_allclose(selection, recomputed, rtol=1e-8, atol=1e-12)

    def test_critical_sweep_at_inner_edge(self):
        psi = 2 * (np.arctanh(np.sqrt(2 / 3)) - np.arctanh(np.sqrt(1 / 3)))
        self.assertAlmostEqual(psi, sweep(np.sqrt(27), 6), places=12)
        onset = 90 - np.rad2deg(psi)
        self.assertEqual(foreground_flux(onset - 0.01), 0)
        self.assertGreater(foreground_flux(onset + 0.01), 0)
        # Near onset, angular width scales as sqrt(delta), radial width and
        # the local emitted intensity each scale as delta.
        exponent = np.log2(foreground_flux(onset + 0.1) / foreground_flux(onset + 0.05))
        self.assertAlmostEqual(exponent, 2.5, delta=0.001)

        # Normalization of the leading term, including the 6^3 in I_em.
        slope = quad(lambda u: (1 - 3 * u) ** -3 * (1 + 6 * u) ** -1.5, 0, 1 / 6)[0]
        coefficient = 0.4 * np.sqrt(2) / (slope * np.sqrt(np.sin(2 * np.deg2rad(onset))))
        ratio = foreground_flux(onset + 0.001) / np.deg2rad(0.001) ** 2.5
        self.assertAlmostEqual(ratio, coefficient, delta=1e-5)
