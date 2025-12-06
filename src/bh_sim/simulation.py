from __future__ import annotations

import time
from dataclasses import dataclass
from typing import Dict, List, Optional

import numpy as np

from .config import PhysicsConfig, SimulationConfig
from .forces import compute_forces_bh, compute_forces_direct, merge_collisions
from .initial_conditions import plummer_sphere
from .integrators import leapfrog_step
from .metrics import energy_drift, total_energy
from .octree import Octree
from .types import Particles


@dataclass
class SimulationResult:
    particles: Particles
    energy_trace: List[float]
    timing: Dict[str, float]
    drift: Optional[float] = None


class Simulation:
    """High-level driver for Barnes-Hut N-body simulations."""

    def __init__(
        self,
        sim_config: SimulationConfig,
        physics: PhysicsConfig,
        initial_conditions: Optional[Particles] = None,
    ) -> None:
        self.config = sim_config
        self.physics = physics
        self.particles = initial_conditions or plummer_sphere(sim_config, physics)

    def step(self, particles: Particles) -> Particles:
        tree = Octree(particles)
        acc = compute_forces_bh(particles, tree, self.physics.theta, self.physics.G, self.physics.softening)

        # Predict positions with half-kick and drift
        v_half = particles.velocities + 0.5 * self.config.time_step * acc
        predicted_positions = particles.positions + self.config.time_step * v_half
        predicted = Particles(predicted_positions, v_half, particles.masses.copy())

        # Recompute accelerations at predicted state for the final kick
        predicted_tree = Octree(predicted)
        acc_next = compute_forces_bh(
            predicted, predicted_tree, self.physics.theta, self.physics.G, self.physics.softening
        )

        updated = leapfrog_step(particles, acc, acc_next, self.config.time_step)
        if self.physics.merge_radius is not None:
            updated = merge_collisions(updated, self.physics.merge_radius)
        return updated

    def run(self, record_energy: bool = True) -> SimulationResult:
        energy_trace: List[float] = []
        timing: Dict[str, float] = {"tree": 0.0, "forces": 0.0, "integrate": 0.0}
        particles = self.particles
        initial_energy: Optional[float] = None

        for _ in range(self.config.n_steps):
            start = time.perf_counter()
            tree = Octree(particles)
            timing["tree"] += time.perf_counter() - start

            start = time.perf_counter()
            acc = compute_forces_bh(particles, tree, self.physics.theta, self.physics.G, self.physics.softening)
            timing["forces"] += time.perf_counter() - start

            # Predict positions and update accelerations for the second kick
            start = time.perf_counter()
            v_half = particles.velocities + 0.5 * self.config.time_step * acc
            predicted_positions = particles.positions + self.config.time_step * v_half
            predicted = Particles(predicted_positions, v_half, particles.masses.copy())
            predicted_tree = Octree(predicted)
            acc_next = compute_forces_bh(
                predicted, predicted_tree, self.physics.theta, self.physics.G, self.physics.softening
            )
            particles = leapfrog_step(particles, acc, acc_next, self.config.time_step)
            timing["integrate"] += time.perf_counter() - start

            if self.physics.merge_radius is not None:
                particles = merge_collisions(particles, self.physics.merge_radius)

            if record_energy:
                total = total_energy(particles, self.physics.G, self.physics.softening)
                if initial_energy is None:
                    initial_energy = total
                energy_trace.append(total)

        drift = energy_drift(initial_energy, energy_trace[-1]) if record_energy and energy_trace else None
        self.particles = particles
        return SimulationResult(particles=particles, energy_trace=energy_trace, timing=timing, drift=drift)

    def validate_against_direct(self) -> float:
        """Return relative L2 error between direct and BH accelerations."""

        tree = Octree(self.particles)
        bh_acc = compute_forces_bh(self.particles, tree, self.physics.theta, self.physics.G, self.physics.softening)
        direct_acc = compute_forces_direct(self.particles, self.physics.G, self.physics.softening)
        num = np.linalg.norm(bh_acc - direct_acc)
        denom = np.linalg.norm(direct_acc) + 1e-12
        return num / denom
