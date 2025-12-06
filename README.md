# Python Black Hole Simulation

Numerical toy model of gravitational lensing around a non-rotating
Schwarzschild black hole. Core computations are vectorized and run on NumPy by
default; if [CuPy](https://cupy.dev/) is importable, the same code paths execute
on CUDA GPUs with no configuration changes.

Note: this code is ported from https://github.com/kavan010/black_hole.

## Components
- **`black_hole.py`** – Defines the physical constants and the `BlackHole` type
  with a computed Schwarzschild radius `rs = 2GM/c²`.【F:black_hole.py†L1-L11】
- **`geodesic.py`** – Provides geodesic utilities:
  - Imports `cupy` as `xp` when available, otherwise `numpy`, exposing a
    transparent CPU/GPU backend via the `xp` namespace.【F:geodesic.py†L5-L12】
  - `deflection_angle(bh, x, y)` computes the first-order bending angle
    `4GM/(c²b)` for impact parameter `b` with a small epsilon to avoid
    division-by-zero at the origin.【F:geodesic.py†L12-L15】
  - `trace_rays(bh, grid_size, fov)` builds an evenly spaced square grid of ray
    starting positions across a field-of-view measured in Schwarzschild radii
    and maps each screen coordinate `(x, y)` to a deflected source coordinate
    `(x_src, y_src)`.【F:geodesic.py†L17-L35】
- **`ray_tracing.py`** – Renders an intensity image by sampling a synthetic star
  field and indexing it with the deflected source coordinates produced by
  `trace_rays`.
  - `_generate_star_field(grid_size)` seeds a reproducible random star map with
    `grid_size * 10` delta-function sources.【F:ray_tracing.py†L8-L16】
  - `render(bh, grid_size, fov)` converts the continuous source plane
    coordinates into pixel indices, clamps them into image bounds, and returns a
    2D array on the selected backend.【F:ray_tracing.py†L19-L28】
- **`demo.py`** – Example script that instantiates a ~25 solar-mass black hole,
  renders a `512×512` image across an `8 rs` field-of-view, and writes
  `demo.png` using Matplotlib without axes or padding.【F:demo.py†L1-L11】

## Requirements
- Python 3.10+
- `numpy`
- `matplotlib`
- `cupy` (optional; enables GPU acceleration if a CUDA device is present)

Install CPU-only dependencies:

```bash
pip install numpy matplotlib
```

Enable GPU acceleration by installing CuPy for your CUDA toolkit version, e.g.:

```bash
pip install cupy-cuda11x
```

## Running the demo
Generate a lensed star-field render and save it as `demo.png`:

```bash
python demo.py
```

The script will automatically select the GPU path when CuPy is importable;
otherwise it falls back to NumPy on the CPU. The output array lives on whatever
backend was used during rendering.

