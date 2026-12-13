"""Independent total flux for a tilted disk. Run python -m tests.polar.

The radial integral uses log(b - bc). Each orbit partitions an entire
circle on the observer screen at its apparent disk edges. Angular integration
includes both signs of x and checks every crossing for occultation.
"""

from functools import lru_cache

import numpy as np
from scipy.integrate import quad_vec, solve_ivp

from tests.foreground import foreground_flux


def _escape(psi, state):
    return state[0]


def _inner(psi, state):
    return state[0] - 1 / 6


def _outer(psi, state):
    return state[0] - 1 / 24


_escape.terminal = True
_escape.direction = -1


@lru_cache(maxsize=8)
def _nodes(n):
    nodes, weights = np.polynomial.legendre.leggauss(n)
    return (nodes + 1) / 2, weights / 2


def _circle(b, i, n):
    """Flux per unit b in total, higher images and the past-rim subset."""
    sol = solve_ivp(
        lambda psi, y: (y[1], y[0] * (3 * y[0] - 1)),
        (0, 40),
        (0, 1 / b),
        method="DOP853",
        events=(_escape, _inner, _outer),
        dense_output=True,
        rtol=2e-12,
        atol=2e-14,
    )
    if sol.status != 1:
        raise RuntimeError(f"No escape at b={b}")
    # At each rim event, invert the plane intersection equation to find
    # the screen azimuth theta from the downward vertical, x = ±b sin(theta).
    cot = 1 / np.tan(i)
    rims = np.concatenate(sol.t_events[1:])
    cos_theta = cot / np.tan(rims)
    boundaries = np.arccos(cos_theta[np.abs(cos_theta) < 1])
    # Resolve rapid but continuous variation near the horizontal axis.
    offsets = cot * np.array([1.0, 4.0, 16.0, 64.0, 256.0])
    offsets = offsets[offsets < np.pi / 2]
    edges = np.sort(
        np.r_[0.0, boundaries, np.pi / 2, np.pi / 2 - offsets, np.pi / 2 + offsets, np.pi]
    )
    nodes, w = _nodes(n)
    widths = np.diff(edges)
    theta = (edges[:-1, None] + widths[:, None] * nodes).ravel()
    weights = (widths[:, None] * w).ravel()
    first = np.arctan2(cot, np.cos(theta))
    free = np.ones_like(theta, dtype=bool)
    outside = np.zeros_like(free)
    sums = np.zeros(3)
    for order in range(1 + int(sol.t[-1] / np.pi)):
        psi = first + order * np.pi
        active = free & (psi < sol.t[-1])
        if not active.any():
            break
        u = np.zeros_like(psi)
        u[active] = sol.sol(psi[active])[0]
        if order == 0:
            outside = u < 1 / 24
        hit = active & (u >= 1 / 24) & (u <= 1 / 6)
        free[hit] = False
        z = u[hit]
        doppler = b * np.sin(theta[hit]) * np.sin(i) * z**1.5
        shift = (1 - 3 * z) ** 2 * ((1 + doppler) ** -4 + (1 - doppler) ** -4)
        flux = b * weights[hit] * (6 * z) ** 3 * (1 - np.sqrt(6 * z)) * shift
        sums[0] += flux.sum()
        if order:
            sums[1] += flux.sum()
            sums[2] += flux[outside[hit]].sum()
    return sums


def integrate(angle, nodes=16, tolerance=3e-5):
    """Return total flux, interior, higher and past-rim fractions, respectively."""
    if not 0 < angle < 90:
        raise ValueError("use 0 < angle < 90 for the tilted reference")
    i = np.deg2rad(angle)
    bc = np.sqrt(27)
    lower = np.log(1e-7)
    split, upper = np.log(np.array([3 * np.sqrt(6), 24 / np.sqrt(1 - 2 / 24)]) - bc)

    def shell(t):
        return np.exp(t) * _circle(bc + np.exp(t), i, nodes)

    values, error, info = quad_vec(
        shell, lower, upper, points=[split], epsrel=tolerance, norm="max", full_output=True
    )
    if not info.success:
        raise RuntimeError(f"Radial quadrature failed: {info.message}, estimate {error}")
    inside = foreground_flux(angle, nodes=48)
    total = values[0] + inside
    return total, inside / total, values[1] / total, values[2] / total


if __name__ == "__main__":
    for angle in (80, 85):
        print(angle, *(f"{v:.9g}" for v in integrate(angle)), flush=True)
