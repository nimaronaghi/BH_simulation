"""Physical, geometric and sampling invariants of the public interface."""

import unittest

import numpy as np

from black_hole import BlackHole
from disk import Camera, disk_radius
from geodesic import CRITICAL_B, bending_angle, deflection_angle, screen, trace_rays
from ray_tracing import _stars, render
from scripts.survey import measure
from tests.foreground import foreground_flux


class ImageTests(unittest.TestCase):
    def test_units(self):
        bh = BlackHole(1e31)
        self.assertAlmostEqual(bh.rs, 14852.32, delta=0.02)
        self.assertAlmostEqual(deflection_angle(bh, 30 * bh.rg, 40 * bh.rg), 0.08)
        for small, large in zip(trace_rays(bh, 20), trace_rays(BlackHole(1e35), 20)):
            np.testing.assert_allclose(small, large, equal_nan=True)

    def test_invalid_inputs(self):
        for value in (-1, np.nan, np.inf):
            with self.assertRaises(ValueError):
                BlackHole(value)
            with self.assertRaises(ValueError):
                bending_angle(value)
            with self.assertRaises(ValueError):
                disk_radius(8, value)
        for size, half in [(0, 2), (4, -1), (5, np.nan)]:
            with self.assertRaises(ValueError):
                screen(size, half)
        for i in (-1, np.nan, 90):
            with self.assertRaises(ValueError):
                Camera(0, 1).observe(i)

    def test_sky(self):
        bh = BlackHole(1e31)
        x, y = screen(65, 16)
        lon, lat = trace_rays(bh, 65, 8)
        # Longitudes -π and +π represent the same point on the meridian.
        np.testing.assert_allclose(np.exp(1j * lon), np.exp(-1j * lon[:, ::-1]), equal_nan=True)
        np.testing.assert_allclose(lat, -lat[::-1], equal_nan=True)
        self.assertLess(lon[32, -1], 0)
        mask = np.hypot(x, y) <= CRITICAL_B
        np.testing.assert_array_equal(mask, np.isnan(lon))
        image = render(bh, 65, 8)
        np.testing.assert_array_equal(image, render(bh, 65, 8))
        self.assertTrue(np.all(image[mask] == 0))
        self.assertGreater(image.max(), 0)
        self.assertTrue(np.isfinite(image).all())

    def test_sky_lattice_boundary(self):
        lon = np.arcsin(7 / (64 * np.cos(0.78))) + np.array([-1e-12, 1e-12])
        values = _stars(lon, np.full_like(lon, -0.78), 0, np)
        self.assertAlmostEqual(values[0], values[1], delta=1e-9)

    def test_camera_owns_its_coordinates(self):
        x = np.array([8.0, -8.0])
        camera = Camera(x, 0)
        before = camera.observe(80).intensity
        x.fill(0)
        np.testing.assert_array_equal(camera.observe(80).intensity, before)
        with self.assertRaises(ValueError):
            camera.x[0] = 0

    def test_foreground_ray(self):
        # Luminet (1979), Fig. 4, ray 3.
        result = Camera(0, -1.70).observe(80)
        self.assertAlmostEqual(float(result.radius), 9.80, delta=0.03)
        self.assertGreater(result.intensity, 0)
        self.assertEqual(result.order, 0)

    def test_frequency_shift_and_bolometric_weight(self):
        cam = Camera(np.array([-10.0, 10.0]), 0.0)
        face = cam.observe(0)
        np.testing.assert_allclose(face.g, np.sqrt(1 - 3 / face.radius))
        np.testing.assert_allclose(face.intensity[0], face.intensity[1])
        tilted = cam.observe(60)
        self.assertGreater(tilted.g[0], tilted.g[1])
        ratio = tilted.intensity[0] / tilted.intensity[1]
        self.assertAlmostEqual(ratio, (tilted.g[0] / tilted.g[1]) ** 4)
        np.testing.assert_array_equal(
            Camera([8, 5.5, 5.21, 0], 0).observe(0).order, [0, 1, 2, -1]
        )

    def test_flux_and_foreground_threshold(self):
        face, below, high = measure(256, [0, 34, 80])
        self.assertEqual(foreground_flux(34), 0)
        self.assertGreater(foreground_flux(35), 0)
        polar = foreground_flux(80)
        self.assertAlmostEqual(polar, foreground_flux(80, nodes=48), delta=1e-9)
        self.assertAlmostEqual(high[2] * high[3], polar, delta=0.009)
        self.assertEqual(face[3], 0)
        self.assertEqual(below[3], 0)
        self.assertAlmostEqual(high[3], 0.04225, delta=0.001)
        self.assertAlmostEqual(high[4], 0.08640, delta=0.003)
        self.assertAlmostEqual(face[2], 23.736, delta=0.1)
