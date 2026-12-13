# Ray tracing around a Schwarzschild black hole

This Python ray tracer simulates how a nonrotating black hole bends light from a star field or a glowing disk. It follows rays backward from a distant camera to show how the light source changes the shape of the dark region in the image.

Against a bright sky, the black hole casts a circular shadow. Add a tilted disk and some of those same lines of sight reach glowing gas before they reach the horizon. At **80° from face-on**, this foreground light accounts for **4.22% of the disk’s observed light** in the simulation.

![Simulated disk at 76°. A bright band crosses the foreground, a broad arch rises behind it and a smaller arc appears below.](figures/disk.png)

*The disk viewed at 76°.* Gravity bends light from the far side over the black hole and along a longer path below it. The left side looks brighter because the gas there moves toward the camera. Color encodes brightness.

[Watch the 14-second movie](figures/inclination.mp4) · [See the 80° close-up](docs/experiment.md) · [Run the example](#run-the-example)

## What changes with the viewing angle?

The **critical curve** marks the boundary of the shadow against a uniformly bright sky. In the movie, the dashed circle stays fixed as the near side of the disk moves across it. Each frame shows a separate viewing angle.

The disk extends from 6 to 24 gravitational radii. For this inner edge, [the geometry predicts](docs/experiment.md#predicting-the-first-visible-light) that light first appears inside the circle just above 34.1°. The plot shows 18 views at 5° intervals on a 2048 × 2048 grid.

![Fraction of disk light inside the critical curve and in higher-order images, sampled every 5°. The first fraction peaks at 80°, while the second rises sharply toward 85°.](figures/fractions.png)

**Inside the circle (left).** Of the angles sampled, 75° gives the most light inside the circle. At 80°, the whole disk has dimmed faster than the foreground, so the foreground’s [share of the total](docs/experiment.md#how-much-light-and-what-fraction) is largest. At 85° that share falls to 3.11%.

**Higher-order images (right).** Trace these rays backward and they cross the plane of the disk at least once before hitting the gas. At 85° they carry 18.65% of the observed light. Almost all of that light follows paths that [first cross beyond the outer rim](docs/experiment.md#why-higher-orders-rise-so-steeply).

[All 54 measurements](data/inclinations.csv) · [Plot as PDF](figures/fractions.pdf) · [Effect of grid size](docs/experiment.md#sensitivity-to-pixel-size)

## Run the example

Use Python 3.10 or newer. Both examples run on the CPU. From the repository root, create a virtual environment with `python -m venv .venv`. Activate it with `source .venv/bin/activate` on macOS or Linux, or `.\.venv\Scripts\Activate.ps1` in PowerShell.

```sh
python -m pip install .
bh-render --size 512 --inclination 80 --output disk.png --data disk.npz
bh-render --scene sky --size 512 --output sky.png
```

Open `disk.png` and `sky.png` to compare the two scenes. The disk PNG uses a square-root stretch to make faint details visible. To measure the light, run this Python snippet in the same directory using the linear intensities in `disk.npz`.

```python
import numpy as np
from geodesic import CRITICAL_B

with np.load("disk.npz") as frame:
    inside = np.hypot(frame["x"], frame["y"]) < CRITICAL_B
    light = frame["intensity"]
    print(f"{light[inside].sum() / light.sum():.2%}")
```

This prints `4.22%`. The 512 × 512 example and the 2048 × 2048 survey agree to this precision. The numerical guide explains the [saved arrays](docs/numerics.md#reading-a-render) and [how to regenerate the figures and movie](docs/numerics.md#rebuilding-the-figures-and-movie).

## How the calculation works

[The orbit solver](geodesic.py) uses Gauss–Legendre quadrature to calculate the bending angle for batches of rays in NumPy. It keeps track of complete turns so the [disk renderer](disk.py) can find the first visible hit even when a ray winds around the hole. The renderer accounts for gravitational and Doppler frequency shifts. To limit memory use, the [survey](scripts/survey.py) computes ray paths in strips of 64 rows and reuses them across all 18 inclinations.

Run `python -m unittest discover -v` to check the calculation. One [test](tests/test_reference.py) compares 192 rays with an [independent SciPy orbit integrator](tests/reference.py), checking which crossing hits the disk and at what radius. A separate [integration over the full image](docs/experiment.md#integrating-the-full-tilted-image) gives 4.2245% at 80°, compared with 4.2247% on the finest grid.

The model assumes a steady, razor-thin disk with a prescribed brightness profile. It omits black hole spin, plasma dynamics and telescope response. The [physics notes](docs/literature.md) explain the assumptions and connect the calculations to published work.
