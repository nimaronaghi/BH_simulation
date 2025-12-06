#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import time
from pathlib import Path
from typing import List

import numpy as np

from bh_sim import PhysicsConfig, Simulation, SimulationConfig


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Benchmark Barnes-Hut simulation")
    parser.add_argument("--n-values", type=int, nargs="*", default=[1000, 5000, 10000])
    parser.add_argument("--theta-values", type=float, nargs="*", default=[0.3, 0.5, 0.7, 1.0])
    parser.add_argument("--steps", type=int, default=3)
    parser.add_argument("--dt", type=float, default=0.01)
    parser.add_argument("--softening", type=float, default=0.01)
    parser.add_argument("--seed", type=int, default=123)
    parser.add_argument("--warmup", type=int, default=1)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    return parser.parse_args()


def benchmark_case(n: int, theta: float, args: argparse.Namespace) -> dict:
    sim_cfg = SimulationConfig(n_bodies=n, time_step=args.dt, n_steps=args.steps, seed=args.seed, profile=True)
    physics = PhysicsConfig(theta=theta, softening=args.softening)
    sim = Simulation(sim_cfg, physics)

    # Warmup
    for _ in range(args.warmup):
        sim.run(record_energy=False)

    start = time.perf_counter()
    result = sim.run(record_energy=False)
    total = time.perf_counter() - start

    return {
        "n_bodies": n,
        "theta": theta,
        "steps": args.steps,
        "dt": args.dt,
        "softening": args.softening,
        "tree_time": result.timing["tree"],
        "force_time": result.timing["forces"],
        "integrate_time": result.timing["integrate"],
        "total_wall": total,
    }


def write_results(records: List[dict], output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    json_path = output_dir / "benchmarks.json"
    csv_path = output_dir / "benchmarks.csv"
    json_path.write_text(json.dumps(records, indent=2))

    with csv_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0].keys()))
        writer.writeheader()
        writer.writerows(records)


def main() -> None:
    args = parse_args()
    records: List[dict] = []
    for n in args.n_values:
        for theta in args.theta_values:
            print(f"Running N={n}, theta={theta}")
            records.append(benchmark_case(n, theta, args))
    write_results(records, args.output_dir)
    print(f"Wrote {len(records)} benchmark records to {args.output_dir}")


if __name__ == "__main__":
    main()
