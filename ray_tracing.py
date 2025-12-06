"""Ray tracing utilities for rendering gravitational lensing images."""

from typing import Tuple

from black_hole import BlackHole
from geodesic import trace_rays, xp


def _generate_star_field(grid_size: int) -> 'xp.ndarray':
    """Create a simple random star field."""
    field = xp.zeros((grid_size, grid_size), dtype=xp.float32)
    rng = xp.random.default_rng(0)
    num_stars = grid_size * 10
    sx = rng.integers(0, grid_size, num_stars)
    sy = rng.integers(0, grid_size, num_stars)
    field[sy, sx] = 1.0
    return field


def render(bh: BlackHole, grid_size: int = 512, fov: float = 4.0) -> 'xp.ndarray':
    """Render a lensed star field around the black hole."""
    x_src, y_src = trace_rays(bh, grid_size, fov)
    field = _generate_star_field(grid_size)
    half = grid_size // 2
    scale = half / (fov * bh.rs / 2)
    xs = xp.clip((x_src * scale + half).astype(int), 0, grid_size - 1)
    ys = xp.clip((y_src * scale + half).astype(int), 0, grid_size - 1)
    image = field[ys, xs]
    return image
