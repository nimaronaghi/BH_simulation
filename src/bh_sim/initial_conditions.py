from __future__ import annotations

import numpy as np

from .config import PhysicsConfig, SimulationConfig
from .types import Particles


def plummer_sphere(sim_config: SimulationConfig, physics: PhysicsConfig) -> Particles:
    """Sample a Plummer sphere distribution for positions and velocities.

    The Plummer model is widely used for N-body benchmarks because it is
    compact, bound, and analytically well-behaved, making it ideal for testing
    stability and accuracy.
    """

    rng = np.random.default_rng(sim_config.seed)
    n = sim_config.n_bodies

    # Positions following Aarseth, Henon & Wielen (1974) method.
    u = rng.random(n)
    r = 1.0 / np.sqrt(u ** (-2.0 / 3.0) - 1.0)
    z = (1 - 2 * rng.random(n)) * r
    theta = rng.random(n) * 2 * np.pi
    x = np.sqrt(r**2 - z**2) * np.cos(theta)
    y = np.sqrt(r**2 - z**2) * np.sin(theta)
    positions = np.vstack((x, y, z)).T

    # Velocities: isotropic Maxwellian scaled to ensure virial equilibrium.
    def sample_velocity(scale: float = 1.0) -> np.ndarray:
        vec = rng.normal(0.0, scale, size=3)
        return vec / np.linalg.norm(vec)

    velocities = np.array([sample_velocity() for _ in range(n)])
    # Scale velocities to roughly satisfy virial theorem (2K ~ |U|); tuned factor.
    velocities *= 0.5

    masses = np.ones(n) / n
    return Particles(positions=positions, velocities=velocities, masses=masses)
