# Barnes-Hut N-Body Simulation (Python)

A clean, documented Python port of a Barnes-Hut octree N-body simulator. The
project highlights algorithmic complexity, numerical stability, and reproducible
benchmarking for gravitational N-body studies.

## Algorithm Overview
- **Barnes-Hut Octree (O(N log N))**: Particles are recursively grouped into an
  octree. A node is approximated when its size-to-distance ratio `s/d < theta`.
  Smaller `theta` increases accuracy toward the direct O(N²) solution; larger
  `theta` reduces work and improves throughput.
- **Force models**: Newtonian gravity with configurable Plummer softening to
  avoid singularities. Optional inelastic merging conserves mass and momentum
  when bodies cross a `merge_radius`.
- **Integrator**: Leapfrog (kick-drift-kick) for long-term symplectic stability
  on gravitational problems.

## Project Structure
```
├── pyproject.toml
├── src/bh_sim/
│   ├── __init__.py
│   ├── config.py           # Simulation + physics parameters
│   ├── forces.py           # Direct O(N²) and Barnes-Hut accelerations
│   ├── initial_conditions.py  # Plummer sphere sampler
│   ├── integrators.py      # Leapfrog integrator
│   ├── metrics.py          # Energy, momentum, drift metrics
│   ├── octree.py           # Octree construction and traversal
│   └── simulation.py       # High-level driver and validation helpers
├── scripts/
│   ├── benchmark.py        # Reproducible performance sweep
│   ├── run_sim.py          # Run a production simulation
│   ├── validate_accuracy.py# Direct vs Barnes-Hut comparison
│   └── profile_run.py      # cProfile helper
└── tests/
    ├── test_forces.py
    ├── test_integrators.py
    └── test_octree.py
```

## Installation
Requires **Python 3.10+**.

```bash
python -m venv .venv && source .venv/bin/activate
pip install -e .[dev]
```

## Usage
### Run a simulation
```bash
python scripts/run_sim.py --n-bodies 2000 --steps 20 --theta 0.6 --dt 0.01 \
  --softening 0.01 --output results/run_summary.json
```
Key parameters:
- `--theta`: Opening angle; smaller = higher fidelity, larger = higher speed.
- `--softening`: Plummer softening length to tame close encounters.
- `--merge-radius`: Optional distance at which bodies merge (mass + momentum are
  conserved).
- `--seed`: Deterministic Plummer initial conditions for reproducibility.

### Benchmarks
Reproduce timing breakdowns across particle counts and theta values:
```bash
python scripts/benchmark.py --n-values 1000 5000 10000 --theta-values 0.3 0.5 0.7
```
Outputs `results/benchmarks.json` and `results/benchmarks.csv` with tree-build,
force, integration, and wall-clock timings for each configuration. Warmup passes
reduce noise for short runs.

### Accuracy vs Direct O(N²)
```bash
python scripts/validate_accuracy.py --n-bodies 500 --theta-values 0.3 0.5 0.7 1.0
```
Produces `results/accuracy.{json,csv}` comparing relative L2 force error and
energy drift after several steps against the exact direct summation baseline.

### Profiling
```bash
python scripts/profile_run.py --n-bodies 2000 --steps 5 --theta 0.5
```
Stores `results/profile.prof` and a human-readable cumulative time breakdown at
`results/profile.txt` (sorted by cumulative time) for quick hotspot inspection.

## Physics & Numerics
- **Softening**: A Plummer softening length `epsilon` is added to squared
  distances, preventing singular accelerations and improving timestep stability.
- **Merging**: When enabled, bodies closer than `merge_radius` are collapsed into
  a single particle conserving mass and momentum—useful for black-hole merger
  toy scenarios.
- **Leapfrog**: Chosen for symplectic properties and energy stability; forces
  are evaluated before and after the drift to maintain second-order accuracy.

## Performance Notes
- Barnes-Hut reduces complexity from **O(N²)** to **O(N log N)** by collapsing
  far-field interactions into aggregated tree nodes. Tuning `theta` trades force
  accuracy for speed in a controlled manner.
- The pipeline measures **tree build**, **force evaluation**, and **integration**
  separately so profiling and optimization opportunities are explicit.
- Force computation is isolated in `forces.compute_forces_bh`, making it easy to
  experiment with **Numba** or **multiprocessing** parallelism later without
  restructuring the codebase. Comments in `benchmark.py` and `simulation.py`
  highlight this seam for future acceleration.

## Accuracy Checks
- `scripts/validate_accuracy.py` runs the same initial conditions through direct
  summation and Barnes-Hut at multiple `theta` values, reporting relative L2
  force error and energy drift. This guards against regressions while
  documenting the speed/accuracy trade-off.

## Reproducibility
- Deterministic Plummer initial conditions seeded via `SimulationConfig.seed`.
- CSV/JSON artifacts written to `results/` by every CLI to preserve raw data.
- Tests (`pytest`) cover octree mass properties, integrator sanity, and Barnes-
  Hut vs direct force agreement for small systems.

## Roadmap
- **Parallel force evaluation** via Numba `prange` or multiprocessing chunks.
- **GPU acceleration** with CuPy or JAX for force kernels.
- **Distributed trees/MPI** for very large N.
- **Adaptive timestep control** based on acceleration norms.

This repository emphasizes clear computation, metrics, and reproducibility even
in a concise Python codebase.
