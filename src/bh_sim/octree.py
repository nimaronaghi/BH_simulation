from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional
import numpy as np

from .types import Particles


@dataclass
class OctreeNode:
    center: np.ndarray
    half_size: float
    indices: List[int] = field(default_factory=list)
    mass: float = 0.0
    com: np.ndarray = field(default_factory=lambda: np.zeros(3))
    children: List[Optional["OctreeNode"]] = field(default_factory=lambda: [None] * 8)

    def is_leaf(self) -> bool:
        return all(child is None for child in self.children)


class Octree:
    """Octree for Barnes-Hut N-body evaluation."""

    def __init__(self, particles: Particles):
        positions = particles.positions
        min_corner = positions.min(axis=0)
        max_corner = positions.max(axis=0)
        center = 0.5 * (min_corner + max_corner)
        half_size = 0.5 * np.max(max_corner - min_corner) + 1e-5
        self.root = OctreeNode(center=center, half_size=half_size)
        for idx in range(particles.n):
            self.insert(self.root, particles, idx)
        self.compute_mass_properties(self.root, particles)

    def insert(self, node: OctreeNode, particles: Particles, idx: int) -> None:
        if node.indices and node.is_leaf():
            # Subdivide leaf containing an existing particle.
            existing = node.indices.pop()
            node.children = [None] * 8
            self._insert_into_child(node, particles, existing)
            self._insert_into_child(node, particles, idx)
        elif node.is_leaf():
            node.indices.append(idx)
        else:
            self._insert_into_child(node, particles, idx)

    def _insert_into_child(self, node: OctreeNode, particles: Particles, idx: int) -> None:
        octant = self._octant_index(node.center, particles.positions[idx])
        if node.children[octant] is None:
            offset = (np.array([
                1 if octant & 1 else -1,
                1 if octant & 2 else -1,
                1 if octant & 4 else -1,
            ])
            )
            child_center = node.center + 0.5 * node.half_size * offset
            node.children[octant] = OctreeNode(center=child_center, half_size=0.5 * node.half_size)
        self.insert(node.children[octant], particles, idx)

    def compute_mass_properties(self, node: OctreeNode, particles: Particles) -> None:
        if node.is_leaf():
            if node.indices:
                masses = particles.masses[node.indices]
                positions = particles.positions[node.indices]
                node.mass = masses.sum()
                node.com = np.average(positions, axis=0, weights=masses)
            return

        mass = 0.0
        com = np.zeros(3)
        for child in node.children:
            if child is None:
                continue
            self.compute_mass_properties(child, particles)
            mass += child.mass
            com += child.mass * child.com
        node.mass = mass
        node.com = com / mass if mass > 0 else node.com

    def _octant_index(self, center: np.ndarray, position: np.ndarray) -> int:
        return (
            (position[0] > center[0])
            | ((position[1] > center[1]) << 1)
            | ((position[2] > center[2]) << 2)
        )

    def acceleration_on(self, idx: int, particles: Particles, theta: float, G: float, softening: float) -> np.ndarray:
        return self._accumulate(self.root, idx, particles, theta, G, softening)

    def _accumulate(
        self,
        node: OctreeNode,
        idx: int,
        particles: Particles,
        theta: float,
        G: float,
        softening: float,
    ) -> np.ndarray:
        if node is None or node.mass == 0:
            return np.zeros(3)

        position = particles.positions[idx]
        if node.is_leaf() and node.indices == [idx]:
            return np.zeros(3)

        dx = node.com - position
        dist2 = np.dot(dx, dx) + softening**2
        dist = np.sqrt(dist2)

        if node.is_leaf() or (node.half_size / dist) < theta:
            return G * node.mass * dx / (dist2 * dist)

        acc = np.zeros(3)
        for child in node.children:
            if child is not None:
                acc += self._accumulate(child, idx, particles, theta, G, softening)
        return acc
