"""Checks against independent orbits and published Schwarzschild limits."""

import unittest
from itertools import pairwise

import numpy as np

from disk import Camera, disk_radius
from geodesic import CRITICAL_B, bending_angle, periapsis
from tests.reference import first_intersection, orbit


class ScatteringTests(unittest.TestCase):
    def test_reference_preserves_null_first_integral(self):
        for b in (3.0, 5.196, 3 * np.sqrt(3) * (1 + 1e-6), 8.0, 1000.0):
            with self.subTest(b=b):
                u, velocity = orbit(b).y
                invariant = b**2 * (velocity**2 + u**2 - 2 * u**3)
                np.testing.assert_allclose(invariant, 1.0, atol=1e-12, rtol=0)

    def test_capture_and_escape(self):
        bc = 3 * np.sqrt(3)
        self.assertAlmostEqual(CRITICAL_B, bc, places=14)
        for b in (2.0, 5.0, bc * (1 - 1e-6)):
            with self.subTest(b=b):
                turn, escape, horizon = orbit(b).t_events
                self.assertEqual((turn.size, escape.size, horizon.size), (0, 0, 1))
                self.assertTrue(np.isnan(bending_angle(b)))
                self.assertTrue(np.isnan(periapsis(b)))

        for b in (bc * (1 + 1e-5), 5.21, 5.5, 6.0, 8.0, 30.0, 1000.0):
            with self.subTest(b=b):
                ray = orbit(b)
                turn, escape, horizon = ray.t_events
                self.assertEqual((turn.size, escape.size, horizon.size), (1, 1, 0))
                r_min = 1 / ray.sol(turn[0])[0]
                self.assertAlmostEqual(periapsis(b), r_min, delta=2e-11)
                # The near-critical orbit amplifies ODE integration errors.
                tol = 2e-9 if b < 5.21 else 2e-11
                self.assertAlmostEqual(bending_angle(b), escape[0] - np.pi, delta=tol)

    def test_transposed_image_across_chunk_boundary(self):
        # A C-order flattening of a transposed output may silently write a copy.
        b = np.array([5.21, 8.0, 30.0])
        expected = np.array([orbit(impact).t[-1] - np.pi for impact in b])
        image = np.tile(b, (5501, 1)).T
        angles = bending_angle(image)
        np.testing.assert_allclose(
            angles, np.broadcast_to(expected[:, None], image.shape), rtol=0, atol=2e-11
        )

    def test_quadrature_refinement_near_critical_curve(self):
        b = 3 * np.sqrt(3) * (1 + 1e-6)
        expected = orbit(b).t_events[1][0] - np.pi
        errors = [abs(bending_angle(b, order=n) - expected) for n in (16, 32, 64)]
        # Refinement should improve the result until reference precision dominates.
        for coarse, fine in pairwise(errors):
            self.assertLess(fine, max(1e-8, 0.1 * coarse))
        self.assertLess(errors[-1], 1e-8)

    def test_weak_deflection_series(self):
        # Even where subtracting π after integration would lose the signal.
        self.assertAlmostEqual(1e18 * bending_angle(1e18), 4.0, delta=1e-12)
        # Iyer & Petters, arXiv:gr-qc/0611086, Eq. (23), in powers of M/b.
        b = np.array([500.0, 1000.0])
        cubic = 4 / b + 15 * np.pi / (4 * b**2) + 128 / (3 * b**3)
        # The residual approaches the fourth coefficient with O(1/b) corrections.
        scaled = (bending_angle(b) - cubic) * b**4
        np.testing.assert_allclose(scaled, 3465 * np.pi / 64, rtol=0.01, atol=0)

    def test_strong_deflection_series(self):
        impacts = CRITICAL_B * (1 + np.geomspace(1e-9, 1, 60))
        np.testing.assert_allclose(
            bending_angle(impacts), bending_angle(impacts, order=128), rtol=0, atol=1e-10
        )
        # Iyer & Petters, Eq. (25), including the first correction to the log.
        bc = 3 * np.sqrt(3)
        b = bc * (1 + np.array([1e-5, 1e-6, 1e-7]))
        q = 1 - bc / b
        leading = np.log(216 * (7 - 4 * np.sqrt(3)) / q)
        expected = leading - np.pi + q * (-17 + 4 * np.sqrt(3) + 5 * leading) / 18
        np.testing.assert_allclose(bending_angle(b), expected, rtol=0, atol=5e-9)

    def test_face_on_crossing_thresholds(self):
        # Gralla, Holz & Wald, arXiv:1906.00873, Sec. II. On the escaping
        # branch, the second and third equatorial crossings disappear at
        # b/M ≈ 6.17 and 5.23. Bracket each value at its published precision.
        for b, threshold in ((6.17, 0.75), (5.23, 1.25)):
            angles = bending_angle(b + np.array([-0.005, 0.005]))
            turns = (angles + np.pi) / (2 * np.pi)
            self.assertGreater(turns[0], threshold)
            self.assertLess(turns[1], threshold)


class DiskTransferTests(unittest.TestCase):
    def test_critical_incoming_orbit(self):
        # The double root gives an elementary solution at exactly b_c.
        psi = np.linspace(0.05, 0.97, 40)
        u = 0.5 * np.tanh(psi / 2 + np.arctanh(1 / np.sqrt(3))) ** 2 - 1 / 6
        for b in (CRITICAL_B, np.nextafter(CRITICAL_B, 0), np.nextafter(CRITICAL_B, 6)):
            np.testing.assert_allclose(disk_radius(b, psi), 1 / u, rtol=1e-8)

    def test_two_routes_to_the_second_image(self):
        # Both rays miss the disk at first, on opposite sides of the annulus.
        for b, tilt, outside in ((8.0, 85, True), (5.5, 0, False)):
            ray = orbit(b)
            psi = np.deg2rad(90 - tilt)
            first, second = 1 / ray.sol([psi, psi + np.pi])[0]
            self.assertTrue(first > 24 if outside else first < 6)
            self.assertTrue(6 < second < 24)
            result = Camera(0, -b).observe(tilt)
            self.assertEqual(result.order, 1)
            self.assertEqual(result.past_rim, outside)
            self.assertAlmostEqual(float(result.radius), second, delta=1e-7)

    def test_disk_radii_along_the_entire_orbit(self):
        # Include captured rays that can still meet the disk on entry, rays
        # that return from r < 6, and rays that turn outside the inner edge.
        b = np.array([2.5, 5.196, 5.2, 5.21, 5.5, 7.0, 8.0, 20.0])
        psi = np.linspace(0.2, 12.0, 121)
        expected = np.full((len(b), len(psi)), np.nan)
        for index, impact in enumerate(b):
            ray = orbit(impact)
            # Never extrapolate the dense ODE solution beyond its last event.
            active = psi < ray.t[-1]
            radii = 1 / ray.sol(psi[active])[0]
            expected[index, active] = np.where(radii >= 6, radii, np.nan)
        actual = disk_radius(b[:, None], psi)
        np.testing.assert_allclose(actual, expected, rtol=1e-8, atol=0, equal_nan=True)

    def test_direct_and_higher_order_images(self):
        # Face-on equatorial intersections at π/2, 3π/2 and 5π/2. Each of
        # these rays misses the emitting disk at all earlier crossings.
        for order, b in enumerate((8.0, 5.5, 5.21)):
            with self.subTest(order=order):
                psi = np.pi * (np.arange(order + 1) + 0.5)
                radii = disk_radius(b, psi)
                self.assertTrue(np.isnan(radii[:-1]).all())
                expected = 1 / orbit(b).sol(psi[-1])[0]
                self.assertAlmostEqual(radii[-1], expected, delta=1e-8 * expected)

    def test_inclined_opaque_disk(self):
        # Sample near the critical curve to reach order four. Some rays
        # intersect the annulus twice, so the nearer crossing must win.
        b = np.array([3, 4.9, 5.19618, 5.19685, 5.201, 5.21, 5.5, 7, 8, 15, 24, 29])
        phi = np.arange(16) * np.pi / 8
        x = b[:, None] * np.cos(phi)
        y = b[:, None] * np.sin(phi)
        image = Camera(x, y).observe(72)
        order = np.empty(x.shape, dtype=int)
        radius = np.empty_like(x)
        for i, impact in enumerate(b):
            ray = orbit(impact)
            for j, azimuth in enumerate(phi):
                order[i, j], radius[i, j] = first_intersection(ray, azimuth, np.deg2rad(72))
        self.assertEqual(set(order.ravel()), {-1, 0, 1, 2, 3, 4})
        np.testing.assert_array_equal(image.order, order)
        np.testing.assert_allclose(image.radius, radius, rtol=1e-8, atol=0, equal_nan=True)
