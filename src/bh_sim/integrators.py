from __future__ import annotations

import numpy as np

from .types import Particles


def leapfrog_step(
    particles: Particles, acc_current: np.ndarray, acc_next: np.ndarray, dt: float
) -> Particles:
    """Symplectic leapfrog (kick-drift-kick) step for long-term stability."""

    v_half = particles.velocities + 0.5 * dt * acc_current
    new_positions = particles.positions + dt * v_half
    new_velocities = v_half + 0.5 * dt * acc_next
    return Particles(positions=new_positions, velocities=new_velocities, masses=particles.masses.copy())
