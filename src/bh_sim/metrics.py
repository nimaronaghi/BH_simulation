from __future__ import annotations

import numpy as np

from .types import Particles


def kinetic_energy(particles: Particles) -> float:
    return 0.5 * np.sum(particles.masses * np.sum(particles.velocities**2, axis=1))


def potential_energy(particles: Particles, G: float, softening: float) -> float:
    positions = particles.positions
    masses = particles.masses
    n = particles.n
    pot = 0.0
    for i in range(n):
        diff = positions[i] - positions[i + 1 :]
        dist = np.linalg.norm(diff, axis=1)
        pot -= np.sum(G * masses[i] * masses[i + 1 :] / np.sqrt(dist**2 + softening**2))
    return pot


def total_energy(particles: Particles, G: float, softening: float) -> float:
    return kinetic_energy(particles) + potential_energy(particles, G, softening)


def momentum(particles: Particles) -> np.ndarray:
    return np.sum(particles.velocities * particles.masses[:, None], axis=0)


def energy_drift(initial: float, current: float) -> float:
    return (current - initial) / initial if initial != 0 else 0.0
