"""Barnes-Hut N-body simulation package for HPC-focused workflows."""

from .config import SimulationConfig, PhysicsConfig
from .initial_conditions import plummer_sphere
from .simulation import Simulation

__all__ = [
    "SimulationConfig",
    "PhysicsConfig",
    "plummer_sphere",
    "Simulation",
]
