from __future__ import annotations

from dataclasses import dataclass
from typing import Optional


@dataclass
class PhysicsConfig:
    """Physics parameters for the N-body simulation.

    Attributes:
        G: Gravitational constant.
        softening: Plummer softening length to avoid singularities.
        theta: Barnes-Hut opening angle controlling speed/accuracy trade-off.
        merge_radius: Distance threshold for optional inelastic merges.
    """

    G: float = 1.0
    softening: float = 0.01
    theta: float = 0.5
    merge_radius: Optional[float] = None


@dataclass
class SimulationConfig:
    """Runtime configuration for the simulation.

    Attributes:
        n_bodies: Number of particles to simulate.
        time_step: Integrator time step.
        n_steps: Number of integration steps to perform.
        seed: RNG seed for reproducible initial conditions.
        profile: Enable lightweight timing inside the simulation loop.
    """

    n_bodies: int = 1_000
    time_step: float = 0.01
    n_steps: int = 10
    seed: Optional[int] = 42
    profile: bool = False
