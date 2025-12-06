import numpy as np
import pytest

from bh_sim.octree import Octree
from bh_sim.types import Particles


def test_octree_center_of_mass():
    positions = np.array([[0, 0, 0], [1, 0, 0]], dtype=float)
    velocities = np.zeros_like(positions)
    masses = np.array([1.0, 3.0])
    particles = Particles(positions=positions, velocities=velocities, masses=masses)

    tree = Octree(particles)
    expected_com = np.array([0.75, 0.0, 0.0])
    np.testing.assert_allclose(tree.root.com, expected_com)
    assert pytest.approx(tree.root.mass) == 4.0
