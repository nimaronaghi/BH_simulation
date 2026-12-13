"""Independent Schwarzschild reference orbits for verification, in units G = c = M = 1."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def _orbit_equations(psi, state):
    u, velocity = state
    return velocity, 3 * u**2 - u


def _turn(psi, state):
    return state[1]


def _escape(psi, state):
    return state[0]


def _horizon(psi, state):
    return 0.5 - state[0]


# Ignore the initial u = 0 crossing as the ray arrives from infinity.
_escape.direction = -1
_escape.terminal = _horizon.terminal = True


def orbit(b):
    """Integrate u = 1/r and du/dψ from infinity with no assumed turning point.

    The three event arrays give periapsis, escape and horizon angles respectively.
    Use result.sol(ψ)[0] for inverse radius up to the terminal event. The finite
    integration interval is for the noncritical test rays only.
    """
    result = solve_ivp(
        _orbit_equations,
        (0.0, 40.0),
        (0.0, 1.0 / b),
        method="DOP853",
        events=(_turn, _escape, _horizon),
        dense_output=True,
        rtol=1e-13,
        atol=1e-15 / b,
        max_step=0.04,
    )
    if result.status != 1:
        raise RuntimeError(f"No terminal event at b={b!r}: {result.message}")
    return result


def first_intersection(ray, azimuth, inclination):
    """Find the first hit on the opaque 6–24 M annulus by checking each crossing.

    Both angles are in radians. Azimuth starts at screen right, increasing
    toward the top. The ray moves in the plane spanned by the observer's
    direction and the radial direction on the image plane.
    """

    def height_over_radius(psi):
        return np.cos(inclination) * np.cos(psi) + np.sin(inclination) * np.sin(
            azimuth
        ) * np.sin(psi)

    # The height changes sign once per half-turn, even on captured orbits.
    for k in range(1 + int(ray.t[-1] / np.pi)):
        psi = brentq(height_over_radius, k * np.pi, (k + 1) * np.pi)
        if psi >= ray.t[-1]:
            break
        radius = 1 / ray.sol(psi)[0]
        if 6 <= radius <= 24:
            return k, radius
    return -1, np.nan
