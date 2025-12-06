#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
from pathlib import Path

from bh_sim import PhysicsConfig, Simulation, SimulationConfig


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run Barnes-Hut N-body simulation")
    parser.add_argument("--n-bodies", type=int, default=1000)
    parser.add_argument("--steps", type=int, default=10)
    parser.add_argument("--dt", type=float, default=0.01)
    parser.add_argument("--theta", type=float, default=0.5)
    parser.add_argument("--softening", type=float, default=0.01)
    parser.add_argument("--merge-radius", type=float, default=None)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--output", type=Path, default=Path("results/run_summary.json"))
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    sim_config = SimulationConfig(
        n_bodies=args.n_bodies,
        time_step=args.dt,
        n_steps=args.steps,
        seed=args.seed,
        profile=True,
    )
    physics = PhysicsConfig(theta=args.theta, softening=args.softening, merge_radius=args.merge_radius)
    sim = Simulation(sim_config, physics)
    result = sim.run(record_energy=True)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    summary = {
        "n_bodies": args.n_bodies,
        "steps": args.steps,
        "dt": args.dt,
        "theta": args.theta,
        "softening": args.softening,
        "merge_radius": args.merge_radius,
        "final_energy": result.energy_trace[-1] if result.energy_trace else None,
        "energy_drift": result.drift,
        "timing": result.timing,
    }
    args.output.write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
