import numpy as np

from bh_sim.config import PhysicsConfig
from bh_sim.forces import compute_forces_bh, compute_forces_direct
from bh_sim.octree import Octree
from bh_sim.types import Particles


def test_bh_matches_direct_small_theta():
    positions = np.array([[0, 0, 0], [1, 0, 0]], dtype=float)
    velocities = np.zeros_like(positions)
    masses = np.ones(2)
    particles = Particles(positions=positions, velocities=velocities, masses=masses)

    physics = PhysicsConfig(theta=0.1, softening=1e-3)
    direct = compute_forces_direct(particles, physics.G, physics.softening)
    tree = Octree(particles)
    bh = compute_forces_bh(particles, tree, physics.theta, physics.G, physics.softening)

    np.testing.assert_allclose(bh, direct, rtol=1e-2, atol=1e-3)
