"""Independent polar integral of the foreground flux inside the critical curve.

Run python -m tests.foreground. This uses neither image pixels nor the
production scattering, interpolation or plane-intersection routines.
"""

from itertools import pairwise

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


def sweep(b, radius):
    """Inward angular sweep to a fixed rim of the annulus, b <= sqrt(27)."""
    return quad(
        lambda u: b / np.sqrt(1 - b * b * u * u * (1 - 2 * u)),
        0,
        1 / radius,
        epsabs=1e-13,
        epsrel=1e-13,
    )[0]


def foreground_flux(inclination, nodes=32):
    """Screen integral of I_obs over b < sqrt(27) in the survey's units."""
    if not 0 <= inclination < 90:
        raise ValueError("inclination must be in [0, 90) degrees")
    i = np.deg2rad(inclination)
    minimum = np.pi / 2 - i
    critical = np.sqrt(27)
    if sweep(critical, 6) <= minimum:
        return 0.0
    # Split at b values where a disk rim touches the near-side axis.
    edges = [
        brentq(lambda b, radius=r: sweep(b, radius) - minimum, 0, critical)
        for r in (6, 24)
        if sweep(critical, r) > minimum
    ]
    edges.append(critical)
    x, weights = np.polynomial.legendre.leggauss(nodes)
    t, weights = (1 + x) / 2, weights / 2
    cot = 1 / np.tan(i)

    def sector(b):
        # theta from the near-side axis, x = ±b sin(theta), y = -b cos(theta).
        # cos(theta) = cot(i) cot(psi) at a crossing.
        inner, outer = (sweep(b, r) for r in (6, 24))
        high, low = np.arccos(np.minimum(1, cot / np.tan([inner, outer])))
        theta = low + t * (high - low)
        angle = np.arctan(cot / np.cos(theta))
        # Only the inward branch is needed. Integrate the first-order radial
        # equation directly to the selected azimuths, without a turning point.
        sol = solve_ivp(
            lambda psi, u: np.sqrt(1 / b**2 - u**2 * (1 - 2 * u)),
            (0, inner),
            [0.0],
            t_eval=angle,
            method="DOP853",
            rtol=1e-12,
            atol=1e-14,
        )
        if not sol.success:
            raise RuntimeError(sol.message)
        u = sol.y[0]
        shift = b * np.sin(theta) * np.sin(i) * u**1.5
        both = (1 - 3 * u) ** 2 * ((1 + shift) ** -4 + (1 - shift) ** -4)
        intensity = (6 * u) ** 3 * (1 - np.sqrt(6 * u)) * both
        return b * (high - low) * np.dot(weights, intensity)

    total = 0.0
    for left, right in pairwise(edges):
        # Squared coordinate smooths the opening angle at each tangency.
        impacts = left + t * t * (right - left)
        total += 2 * (right - left) * np.dot(weights * t, [sector(b) for b in impacts])
    return total


if __name__ == "__main__":
    for angle in (34, 35, 60, 80, 85):
        print(angle, *(f"{foreground_flux(angle, n):.10g}" for n in (24, 48, 96)))
