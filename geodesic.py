"""Geodesic calculations for light rays around a Schwarzschild black hole."""

from black_hole import BlackHole, G, c

# Try to use CuPy for GPU acceleration. If unavailable, fall back to NumPy.
try:
    import cupy as xp  # type: ignore
    gpu_available = True
except Exception:  # cupy not installed or GPU unavailable
    import numpy as xp  # type: ignore
    gpu_available = False

def deflection_angle(bh: BlackHole, x, y):
    """Return the deflection angle for rays with impact parameter b."""
    b = xp.sqrt(x**2 + y**2) + 1e-12
    return 4 * G * bh.mass / (c**2 * b)

def trace_rays(bh: BlackHole, grid_size: int = 512, fov: float = 4.0):
    """Trace a grid of light rays around the black hole.

    Parameters
    ----------
    bh: BlackHole
        The black hole object.
    grid_size: int
        Number of pixels in the output image per side.
    fov: float
        Field of view in units of Schwarzschild radii.
    """
    extent = fov * bh.rs
    x = xp.linspace(-extent, extent, grid_size)
    y = xp.linspace(-extent, extent, grid_size)
    xx, yy = xp.meshgrid(x, y)
    alpha = deflection_angle(bh, xx, yy)
    theta = xp.arctan2(yy, xx)
    x_src = xx - alpha * xp.cos(theta)
    y_src = yy - alpha * xp.sin(theta)
    return x_src, y_src
