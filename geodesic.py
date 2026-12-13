"""Vacuum Schwarzschild scattering, from infinity to infinity.

The dimensionless impact parameter b is measured in GM/c², except in the
legacy SI weak-field helper. Pass xp=cupy explicitly for GPU array operations.
"""

from functools import lru_cache
from operator import index

import numpy as np

from black_hole import BlackHole

CRITICAL_B = 3 * np.sqrt(3.0)


def _impact(b, xp=np):
    b = xp.asarray(b, dtype=xp.float64)
    if not xp.all(xp.isfinite(b) & (b >= 0)):
        raise ValueError("impact parameters must be finite and nonnegative")
    return b


def periapsis(b, *, xp=np):
    """Outer radial turning point in GM/c². NaN for non-escaping rays."""
    b = _impact(b, xp)
    b = xp.where(b > CRITICAL_B, b, xp.nan)
    # Largest root of r³ − b² r + 2b² = 0. Retain the small angular
    # separation from the double root when b is very close to critical.
    angle = 2 * xp.arcsin(xp.sqrt(0.5 * ((b - CRITICAL_B) / b)))
    return b * (2 / np.sqrt(3) * xp.cos((np.pi - angle) / 3))


@lru_cache(maxsize=8)
def _rule(order):
    if index(order) < 2:
        raise ValueError("quadrature order must be at least 2")
    nodes, weights = np.polynomial.legendre.leggauss(order)
    return (nodes + 1) / 2, weights / 2


def bending_angle(b, *, order=64, xp=np):
    """Total unwrapped bending in radians, NaN at/below the critical impact.

    Integrate the Schwarzschild first integral using z = r_min / r = 1 − s⁴.
    Subtract the flat-space integrand analytically before integration to
    retain relative accuracy even when the bending is tiny.
    """
    r = periapsis(b, xp=xp)
    s, w = (xp.asarray(x) for x in _rule(order))
    t2 = s**4
    z = 1 - t2
    flat = xp.sqrt(1 + z)
    out = xp.empty(r.shape, dtype=xp.float64)
    r = r.reshape(-1)
    # Bound working memory independently of image size.
    for start in range(0, r.size, 16384):
        sl = slice(start, start + 16384)
        r0 = r[sl, None]
        q = 2 / r0
        d = xp.sqrt(2 * ((r0 - 3) / r0) * z + t2 * (1 - q * t2))
        diff = q * (1 + z + z * z) / (d * flat * (d + flat))
        out.reshape(-1)[sl] = xp.sum(8 * s * w * diff, axis=1)
    return out[()] if out.ndim == 0 else out


def deflection_angle(bh: BlackHole, x, y, *, xp=np):
    """First-order 4GM/(bc²) comparison only. Here x and y are in metres."""
    b = xp.hypot(xp.asarray(x, dtype=xp.float64), xp.asarray(y, dtype=xp.float64))
    return xp.where(b == 0, xp.inf, 4 * bh.rg / xp.where(b == 0, 1, b))


def screen(grid_size, half_width, *, xp=np):
    """Square pixel centres in gravitational lengths. Row zero is at the top."""
    n = index(grid_size)
    if n <= 0 or not np.isfinite(half_width) or half_width <= 0:
        raise ValueError("grid size and half-width must be positive and finite")
    x = (xp.arange(n, dtype=xp.float64) - (n - 1) / 2) * (2 * half_width / n)
    return xp.meshgrid(x, -x)


def trace_rays(bh: BlackHole, grid_size: int = 512, fov: float = 4.0, *, xp=np):
    """Sky longitude and latitude (radians) for each pixel, NaN on capture.

    Keep the original fov convention of half-width in Schwarzschild radii.
    Longitude zero is the direction behind the hole. For a radial screen
    unit vector e, the asymptotic source direction is cos(α) z − sin(α) e.
    """
    x, y = screen(grid_size, fov * bh.rs / bh.rg, xp=xp)
    b = xp.hypot(x, y)
    alpha = bending_angle(b, xp=xp)
    sine = -xp.sin(alpha) / xp.where(b > 0, b, 1)
    return xp.arctan2(sine * x, xp.cos(alpha)), xp.arcsin(xp.clip(sine * y, -1, 1))
