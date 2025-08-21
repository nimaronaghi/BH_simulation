# Python Black Hole Simulation

This project implements a minimal gravitational lensing simulator written in
pure Python. The computation uses NumPy on the CPU and transparently switches
to [CuPy](https://cupy.dev/) for CUDA acceleration when available.

## Requirements
- Python 3.10+
- `numpy`
- `matplotlib`
- `cupy` (optional, enables GPU acceleration)

Install the basic dependencies with:

```bash
pip install numpy matplotlib
```

To enable GPU acceleration install CuPy for your CUDA version, for example:

```bash
pip install cupy-cuda11x
```

## Running the demo
Run the following command to generate a lensed star field image:

```bash
python demo.py
```

The script saves `demo.png`, illustrating gravitational lensing by a Schwarzschild black hole.

