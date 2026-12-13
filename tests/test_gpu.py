"""Opt-in comparison for machines with a working CuPy installation."""

import os
import unittest

import numpy as np

from black_hole import BlackHole
from geodesic import bending_angle, deflection_angle
from ray_tracing import render


@unittest.skipUnless(os.getenv("BH_TEST_GPU") == "1", "set BH_TEST_GPU=1 to run on CUDA")
class GpuTests(unittest.TestCase):
    def test_backend_agreement(self):
        import cupy as cp

        bh = BlackHole(1e31)
        b = np.array([0.0, 5.1, 5.197, 8.0, 20.0, 1e5])
        for func, args in (
            (bending_angle, (b,)),
            (deflection_angle, (bh, b, b)),
            (render, (bh, 141, 8.0)),
        ):
            with self.subTest(operation=func.__name__):
                gpu = cp.asnumpy(func(*args, xp=cp))
                np.testing.assert_allclose(func(*args), gpu, atol=1e-10, rtol=1e-9)
