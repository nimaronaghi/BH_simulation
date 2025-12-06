from __future__ import annotations

import numpy as np

from .types import Particles
from .octree import Octree


def compute_forces_direct(particles: Particles, G: float, softening: float) -> np.ndarray:
    """Compute exact O(N^2) forces for validation and small systems."""

    positions = particles.positions
    masses = particles.masses
    n = particles.n
    accelerations = np.zeros_like(positions)

    for i in range(n):
        diff = positions[i] - positions
        dist2 = np.sum(diff**2, axis=1) + softening**2
        inv_dist3 = np.where(dist2 > 0, 1.0 / np.sqrt(dist2**3), 0.0)
        force = -G * np.sum((masses[:, None] * inv_dist3[:, None]) * diff, axis=0)
        accelerations[i] = force
    return accelerations


def compute_forces_bh(particles: Particles, tree: Octree, theta: float, G: float, softening: float) -> np.ndarray:
    """Compute forces using the Barnes-Hut octree approximation.

    A node is accepted when ``s / d < theta`` where ``s`` is the node size and
    ``d`` is the distance from the evaluation particle to the node center of
    mass.
    """

    accelerations = np.zeros_like(particles.positions)
    for i in range(particles.n):
        accelerations[i] = tree.acceleration_on(i, particles, theta, G, softening)
    return accelerations


def merge_collisions(particles: Particles, merge_radius: float) -> Particles:
    """Merge particles separated by less than ``merge_radius`` conserving momentum."""

    positions = particles.positions
    velocities = particles.velocities
    masses = particles.masses
    n = particles.n

    merged_positions = []
    merged_velocities = []
    merged_masses = []

    visited = np.zeros(n, dtype=bool)
    for i in range(n):
        if visited[i]:
            continue
        current_indices = [i]
        visited[i] = True
        for j in range(i + 1, n):
            if visited[j]:
                continue
            dist = np.linalg.norm(positions[i] - positions[j])
            if dist < merge_radius:
                visited[j] = True
                current_indices.append(j)

        if len(current_indices) == 1:
            merged_positions.append(positions[i])
            merged_velocities.append(velocities[i])
            merged_masses.append(masses[i])
        else:
            total_mass = np.sum(masses[current_indices])
            com = np.average(positions[current_indices], axis=0, weights=masses[current_indices])
            momentum = np.sum(velocities[current_indices] * masses[current_indices, None], axis=0)
            merged_positions.append(com)
            merged_velocities.append(momentum / total_mass)
            merged_masses.append(total_mass)

    return Particles(
        positions=np.array(merged_positions),
        velocities=np.array(merged_velocities),
        masses=np.array(merged_masses),
    )
