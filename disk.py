"""First visible intersection of Schwarzschild rays with an opaque annulus."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.interpolate import RectBivariateSpline

from geodesic import _impact, bending_angle, screen

INNER = 6.0
OUTER = 24.0
# A ray tangent to r=6 reaches it by psi=2.08 and psi/b=0.284.
# These bounds cover the entire exterior segment on either side of a turn.
_MAX_ANGLE = 2.2
_MAX_RATIO = 0.30


@lru_cache(maxsize=1)
def _incoming_table(samples=97, steps=128):
    """Spline of b/(psi*r) on a compact domain including radial incidence.

    At t=angle/psi, let w(t)=b/(psi*r). Then w(0)=0, w'(0)=1,
    w''(t)=psi² w (3(psi/b) w − 1). Integrate all grid nodes to t=1
    with classical RK4. No singular initial data at b=0 or psi=0.
    """
    angles = np.linspace(0, _MAX_ANGLE, samples)
    ratios = np.linspace(0, _MAX_RATIO, samples)
    angle2 = angles[:, None] ** 2

    def acceleration(w):
        return angle2 * w * (3 * ratios * w - 1)

    h = 1 / steps
    w = np.zeros((samples, samples))
    v = np.ones_like(w)
    for _ in range(steps):
        a1 = acceleration(w)
        v2 = v + h / 2 * a1
        a2 = acceleration(w + h / 2 * v)
        v3 = v + h / 2 * a2
        a3 = acceleration(w + h / 2 * v2)
        v4 = v + h * a3
        a4 = acceleration(w + h * v3)
        w += h / 6 * (v + 2 * v2 + 2 * v3 + v4)
        v += h / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
    return RectBivariateSpline(angles, ratios, w)


def _exterior_radius(b, angle):
    """Evaluate only the part of an incoming branch at r >= 6."""
    ratio = np.divide(angle, b, out=np.full_like(angle, np.inf), where=b > 0)
    valid = (angle > 0) & (angle <= _MAX_ANGLE) & (ratio <= _MAX_RATIO)
    r = np.full_like(angle, np.nan)
    a = ratio[valid]
    r[valid] = 1 / (a * _incoming_table().ev(angle[valid], a))
    return np.where(r >= INNER, r, np.nan)


def disk_radius(b, psi):
    """Radius in GM/c² at swept angle psi (radians), including the return.

    Return NaN where no finite exterior point exists, for radial rays and
    for r < 6. The outer disk edge is applied separately by Camera.observe.
    """
    b, psi = np.broadcast_arrays(_impact(b), np.asarray(psi, dtype=float))
    if not np.all(np.isfinite(psi) & (psi >= 0)):
        raise ValueError("angles must be finite and nonnegative")
    total = np.pi + bending_angle(b)
    return _exterior_radius(b, np.fmin(psi, total - psi))


@dataclass(frozen=True)
class Observation:
    """Pixel values before display stretching. Missing rays have order −1."""

    radius: np.ndarray
    order: np.ndarray
    g: np.ndarray
    intensity: np.ndarray
    past_rim: np.ndarray


class Camera:
    """Observer at infinity. Screen coordinates x,y in GM/c², y points up."""

    def __init__(self, x, y):
        # Keep coordinates consistent with the cached ray geometry even when
        # a caller reuses the input buffers for another camera.
        self.x, self.y = np.broadcast_arrays(np.array(x, float), np.array(y, float))
        self.b = np.hypot(self.x, self.y)
        self.vertical = np.divide(self.y, self.b, out=np.zeros_like(self.b), where=self.b > 0)
        self.total = np.pi + bending_angle(self.b)
        for field in (self.x, self.y, self.b, self.vertical, self.total):
            if isinstance(field, np.ndarray):
                field.flags.writeable = False

    @classmethod
    def square(cls, size=512, half_width=27.0):
        return cls(*screen(size, half_width))

    def observe(self, inclination=72.0):
        """Image at inclination in degrees from the disk normal, 0 <= i < 90."""
        if not 0 <= inclination < 90:
            raise ValueError("inclination must be in [0, 90) degrees")
        i = np.deg2rad(inclination)
        first = np.arctan2(np.cos(i), -self.vertical * np.sin(i))
        # Plane crossings are separated by π. Each exterior leg spans less
        # than π, so only the first and last can lie in the emitting annulus.
        radius = _exterior_radius(self.b, np.fmin(first, self.total - first))
        direct = radius <= OUTER
        # Distinguish photons that first crossed outside the outer rim from
        # those that threaded the central opening. Only count visible images.
        outside = radius > OUTER
        order = np.where(direct, 0, -1)
        later = (~direct) & (self.total > first + np.pi)
        sweep = self.total[later] - first[later]
        number, residual = np.divmod(sweep, np.pi)
        last = _exterior_radius(self.b[later], residual)
        radius = np.where(direct, radius, np.nan)
        radius[later] = np.where(last <= OUTER, last, np.nan)
        order[later] = np.where(last <= OUTER, number, -1)

        # Positive orbital angular velocity about +z, lambda=L_z/E.
        lam = -self.x * np.sin(i)
        g = np.sqrt(1 - 3 / radius) / (1 - lam / radius**1.5)
        emission = (INNER / radius) ** 3 * (1 - np.sqrt(INNER / radius))
        intensity = np.where(order >= 0, emission * g**4, 0.0)
        return Observation(radius, order, g, intensity, outside & (order >= 1))
