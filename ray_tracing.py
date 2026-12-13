"""A seeded, resolution-independent sky for the asymptotic ray map."""

import numpy as np

from black_hole import BlackHole
from geodesic import trace_rays


def _stars(longitude, latitude, seed, xp):
    # Evaluate a shell through a sparse 3D lattice. Compact Gaussian kernels
    # around its vertices have no longitude seam or polar singularity.
    lon = xp.nan_to_num(longitude)
    lat = xp.nan_to_num(latitude)
    side = 128
    points = (xp.cos(lat) * xp.sin(lon), xp.sin(lat), xp.cos(lat) * xp.cos(lon))
    coords = [(p + 1) * (side / 2) for p in points]
    base = [p.astype(xp.int32) for p in coords]
    offsets = [p - i for p, i in zip(coords, base)]
    # Use the same seeded realization on CPU and GPU.
    values = np.random.default_rng(seed).random((side + 2,) * 3, dtype=np.float32)
    amplitude = xp.asarray(np.maximum(1 - 10 * values, 0) ** 2)
    sky = xp.zeros_like(lon)
    for vertex in np.ndindex(2, 2, 2):
        position = tuple(i + bit for i, bit in zip(base, vertex))
        d2 = sum((d - bit) ** 2 for d, bit in zip(offsets, vertex))
        # Vanish with zero slope where the eight candidate vertices change.
        sky += amplitude[position] * xp.exp(-7 * d2) * xp.maximum(1 - d2, 0) ** 2
    return xp.where(xp.isfinite(longitude), sky, 0)


def render(bh: BlackHole, grid_size: int = 512, fov: float = 4.0, *, seed=0, xp=np):
    """Sample a synthetic sky, with black pixels for non-escaping rays.

    fov is the half-width in Schwarzschild radii. This point sampling is
    illustrative and can alias the smallest images near the critical curve.
    """
    lon, lat = trace_rays(bh, grid_size, fov, xp=xp)
    return _stars(lon, lat, seed, xp)
