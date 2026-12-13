"""Disk transfer near the inner rim, the edge-on limit and the optical axis."""

import unittest

import numpy as np

from disk import Camera, disk_radius
from tests.reference import orbit


class BoundaryTests(unittest.TestCase):
    def test_inner_rim_tangency(self):
        # At b = 3√6 the turning radius is exactly 6. A change of 10⁻⁶ in
        # b moves it by about 1.09×10⁻⁶, well above the spline error.
        for offset in (-1e-6, 0.0, 1e-6):
            with self.subTest(offset=offset):
                b = 3 * np.sqrt(6) + offset
                ray = orbit(b)
                turn = ray.t_events[0][0]
                psi = turn + np.array([-0.001, 0, 0.001])
                expected = 1 / ray.sol(psi)[0]
                self.assertTrue(np.all(expected[[0, 2]] > 6))
                if offset < 0:
                    self.assertLess(expected[1], 6)
                    expected[1] = np.nan
                elif offset == 0:
                    # Use the analytic equality for the inclusive edge. ODE
                    # roundoff alone can put this point just below the rim.
                    self.assertAlmostEqual(expected[1], 6, delta=1e-12)
                    expected[1] = 6
                else:
                    self.assertGreater(expected[1], 6)
                np.testing.assert_allclose(
                    disk_radius(b, psi), expected, atol=1e-8, rtol=0, equal_nan=True
                )

                # On the upper vertical axis the first crossing is π/2 + i.
                image = Camera(0, b).observe(np.rad2deg(turn) - 90)
                self.assertEqual(image.order, -1 if offset < 0 else 0)
                if offset == 0:
                    # The prescribed emission vanishes at r = 6.
                    self.assertAlmostEqual(float(image.intensity), 0, delta=3e-10)

    def test_reflected_rays_approach_the_same_edge_on_limit(self):
        # The lower ray first crosses beyond the outer rim. Its next
        # crossing and the upper ray's first approach π from opposite sides.
        camera = Camera(0, [8.0, -8.0])
        ray = orbit(8.0)
        for tilt, tolerance in ((89.9, 0.002), (89.99999999, 1e-8)):
            with self.subTest(tilt=tilt):
                image = camera.observe(tilt)
                np.testing.assert_array_equal(image.order, [0, 1])
                np.testing.assert_array_equal(image.past_rim, [False, True])
                epsilon = np.deg2rad(90 - tilt)
                self.assertGreater(1 / ray.sol(epsilon)[0], 24)
                psi = np.pi + epsilon * np.array([-1, 1])
                expected = 1 / ray.sol(psi)[0]
                np.testing.assert_allclose(image.radius, expected, rtol=0, atol=1e-8)
                upper, lower = image.intensity
                self.assertGreater(lower, 0)
                np.testing.assert_allclose(upper, lower, rtol=tolerance, atol=0)

    def test_radial_ray_misses_even_near_edge_on(self):
        with np.errstate(all="raise"):
            self.assertTrue(np.isnan(disk_radius(0, [0, 0.1, np.pi])).all())
            image = Camera(0, 0).observe(np.nextafter(90.0, 0.0))
        self.assertEqual(image.order, -1)
        self.assertFalse(image.past_rim)
        self.assertTrue(np.isnan(image.radius))
        self.assertTrue(np.isnan(image.g))
        self.assertEqual(image.intensity, 0)
