"""Schwarzschild scales in SI units."""

from dataclasses import dataclass
from math import isfinite

G = 6.67430e-11  # m^3 kg^-1 s^-2
c = 299792458.0  # m s^-1


@dataclass(frozen=True)
class BlackHole:
    """Non-rotating black hole with mass in kilograms."""

    mass: float

    def __post_init__(self):
        if not isfinite(self.mass) or self.mass <= 0:
            raise ValueError("mass must be finite and positive")

    @property
    def rg(self) -> float:
        """Gravitational length GM/c², in metres."""
        return G * self.mass / c**2

    @property
    def rs(self) -> float:
        """Schwarzschild radius, in metres."""
        return 2 * self.rg
