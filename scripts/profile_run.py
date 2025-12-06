#!/usr/bin/env python3
from __future__ import annotations

import argparse
import cProfile
import pstats
from pathlib import Path

from bh_sim import PhysicsConfig, Simulation, SimulationConfig


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Profile a Barnes-Hut simulation run")
    parser.add_argument("--n-bodies", type=int, default=2000)
    parser.add_argument("--steps", type=int, default=5)
    parser.add_argument("--dt", type=float, default=0.01)
    parser.add_argument("--theta", type=float, default=0.5)
    parser.add_argument("--softening", type=float, default=0.01)
    parser.add_argument("--seed", type=int, default=99)
    parser.add_argument("--output", type=Path, default=Path("results/profile.prof"))
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    sim_cfg = SimulationConfig(n_bodies=args.n_bodies, time_step=args.dt, n_steps=args.steps, seed=args.seed)
    physics = PhysicsConfig(theta=args.theta, softening=args.softening)
    sim = Simulation(sim_cfg, physics)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    profiler = cProfile.Profile()
    profiler.enable()
    sim.run(record_energy=False)
    profiler.disable()
    profiler.dump_stats(args.output)

    stats_path = args.output.with_suffix(".txt")
    with stats_path.open("w") as fh:
        stats = pstats.Stats(profiler, stream=fh).sort_stats(pstats.SortKey.CUMULATIVE)
        stats.print_stats(30)
    print(f"Saved profile to {args.output} and {stats_path}")


if __name__ == "__main__":
    main()
