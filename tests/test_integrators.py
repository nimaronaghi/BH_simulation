import numpy as np

from bh_sim.integrators import leapfrog_step
from bh_sim.types import Particles


def test_leapfrog_updates_positions():
    positions = np.zeros((1, 3))
    velocities = np.array([[1.0, 0.0, 0.0]])
    masses = np.array([1.0])
    particles = Particles(positions=positions, velocities=velocities, masses=masses)
    acc = np.zeros_like(positions)

    updated = leapfrog_step(particles, acc, acc, dt=0.5)
    np.testing.assert_allclose(updated.positions[0, 0], 0.5)
    np.testing.assert_allclose(updated.velocities, velocities)
