from __future__ import annotations

from dataclasses import dataclass
import numpy as np


@dataclass
class Particles:
    """Container for particle state arrays."""

    positions: np.ndarray  # shape (N, 3)
    velocities: np.ndarray  # shape (N, 3)
    masses: np.ndarray  # shape (N,)

    @property
    def n(self) -> int:
        return self.positions.shape[0]

    def copy(self) -> "Particles":
        return Particles(
            positions=self.positions.copy(),
            velocities=self.velocities.copy(),
            masses=self.masses.copy(),
        )
