#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import List

import numpy as np

from bh_sim import PhysicsConfig, Simulation, SimulationConfig
from bh_sim.forces import compute_forces_bh, compute_forces_direct
from bh_sim.initial_conditions import plummer_sphere
from bh_sim.octree import Octree


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Validate Barnes-Hut accuracy against direct summation")
    parser.add_argument("--n-bodies", type=int, default=500)
    parser.add_argument("--steps", type=int, default=5)
    parser.add_argument("--dt", type=float, default=0.01)
    parser.add_argument("--theta-values", type=float, nargs="*", default=[0.3, 0.5, 0.7, 1.0])
    parser.add_argument("--softening", type=float, default=0.01)
    parser.add_argument("--seed", type=int, default=7)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    return parser.parse_args()


def measure_force_error(particles, theta, physics) -> float:
    tree = Octree(particles)
    bh_acc = compute_forces_bh(particles, tree, theta, physics.G, physics.softening)
    direct_acc = compute_forces_direct(particles, physics.G, physics.softening)
    return np.linalg.norm(bh_acc - direct_acc) / (np.linalg.norm(direct_acc) + 1e-12)


def main() -> None:
    args = parse_args()
    base_sim_cfg = SimulationConfig(n_bodies=args.n_bodies, time_step=args.dt, n_steps=args.steps, seed=args.seed)
    base_physics = PhysicsConfig(theta=args.theta_values[0], softening=args.softening)
    initial = plummer_sphere(base_sim_cfg, base_physics)

    records: List[dict] = []
    for theta in args.theta_values:
        physics = PhysicsConfig(theta=theta, softening=args.softening)
        sim_cfg = SimulationConfig(
            n_bodies=args.n_bodies,
            time_step=args.dt,
            n_steps=args.steps,
            seed=args.seed,
        )
        sim = Simulation(sim_cfg, physics, initial_conditions=initial.copy())
        result = sim.run(record_energy=True)
        error = measure_force_error(sim.particles, theta, physics)
        drift = result.drift
        records.append(
            {
                "theta": theta,
                "force_rel_l2_error": error,
                "energy_drift": drift,
                "final_energy": result.energy_trace[-1] if result.energy_trace else None,
            }
        )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.output_dir / "accuracy.json"
    csv_path = args.output_dir / "accuracy.csv"
    json_path.write_text(json.dumps(records, indent=2))
    with csv_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0].keys()))
        writer.writeheader()
        writer.writerows(records)
    print(f"Saved accuracy metrics for {len(records)} theta values to {args.output_dir}")


if __name__ == "__main__":
    main()
