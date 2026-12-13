# Light around a Schwarzschild black hole

**How much light can appear inside a black hole’s shadow?** With a uniform sky behind a nonrotating black hole, the center looks black. Put a glowing disk around it and part of that same patch of sky lights up. The near side of the disk intercepts some light paths before they reach the horizon.

[![A thin disk at 76 degrees. The approaching left side is bright yellow. A fainter arc curves below the disk and a narrow ring traces the central opening.](figures/disk.png)](figures/inclination.mp4)

*One disk, seen along several paths.* Gravity bends light from the far side over the central opening. The smaller image below the disk comes from light that has traveled farther around the hole. Gas on the left moves toward the observer, boosting its brightness. Color represents intensity with a square-root stretch. The camera is 76° from the disk normal.

**[Watch the 14-second movie](figures/inclination.mp4)** · [Read the experiment](docs/experiment.md) · [Explore the physics and references](docs/literature.md)

## What changes when the view tilts?

The **critical curve** separates light paths that escape to infinity from those that would fall in or orbit indefinitely in vacuum. In the [movie](figures/inclination.mp4), the dashed circle marks this boundary. The left panel shows the entire disk and the right panel magnifies its center. As the view moves from face-on to 85°, a bright strip crosses the lower part of the circle. Each frame is a separate steady view.

For an opaque disk extending from $6M$ to $24M$, the first foreground light appears just above **34.1°**. At **80°**, **4.22%** of the total observed disk light falls inside the curve. At **85°**, that fraction drops to **3.11%**, while light that crossed the disk plane at least once before hitting the disk supplies **18.65%** of the total. These percentages describe this particular disk model. Here $M=GM_{\rm phys}/c^2$ is one gravitational length.

![Two plots of disk flux versus inclination. The foreground contribution rises from zero near 34 degrees and peaks among the sampled views at 80 degrees. Higher orders rise steeply above 70 degrees.](figures/fractions.png)

*Each marker represents a separate 2048 × 2048 calculation. Lines connect samples at 5° intervals. The dotted line marks the analytic onset.* [Vector figure](figures/fractions.pdf) · [All 54 measurements](data/inclinations.csv) · [Derivation and grid sensitivity](docs/experiment.md)

Where does the sharp rise in the right panel come from? At 85°, about **97% of the higher-order light** follows paths that first cross the disk plane beyond the outer rim when traced backward. The disk’s finite size has a large effect on the image. [See the breakdown by light path](docs/experiment.md#why-higher-orders-rise-so-steeply).

## Try it

Use Python 3.10 or newer in a virtual environment. Run these commands from the repository root.

```bash
python -m pip install .
python demo.py --inclination 76 --output disk.png --data disk.npz
python demo.py --scene sky --output sky.png
python -m unittest discover -v
```

The disk command saves a display image and the **linear** data behind it. In `disk.npz`, `x` and `y` give screen coordinates, `radius` gives the emission radius, and `g` is the observed-to-emitted frequency ratio. The `order` array counts earlier crossings of the equatorial plane. The `past_rim` mask marks higher-order paths that initially miss beyond the outer rim. Misses have order −1, zero intensity and undefined radius and frequency ratio. The sky example uses a seeded synthetic star field.

You can measure the foreground fraction directly from the saved arrays.

```python
import numpy as np
from geodesic import CRITICAL_B

with np.load("disk.npz") as frame:
    inside = np.hypot(frame["x"], frame["y"]) < CRITICAL_B
    light = frame["intensity"]
    print(f"{light[inside].sum() / light.sum():.2%}")
```

## How the calculation is checked

[The ray tracer](geodesic.py) solves the Schwarzschild orbit integral for a distant observer. The original weak-field formula $4M/b$ increasingly underestimates the bending as the impact parameter $b$ approaches the capture threshold $b_{\rm c}=3\sqrt{3}M$. The open circles below come from a [separate integration of the orbit equation](tests/reference.py) that locates turning points, escape and horizon crossings numerically.

![Numerical bending grows beyond two full turns near capture. Independent orbit integrations overlap the quadrature curve, and the logarithmic and weak approximations improve at opposite limits.](figures/scattering.png)

*Left, unwrapped bending angle. Right, the error divided by the numerical angle. The leading logarithmic approximation is shown only for $b/b_{\rm c}-1\leq0.3$.* [Vector figure](figures/scattering.pdf) · [Equations and published limits](docs/literature.md#two-limits-that-catch-different-errors)

The [tests](tests/test_reference.py) compare the two solvers, check weak and strong bending expansions and follow 192 rays through an inclined disk, including paths with four earlier plane crossings. Independent calculations check the [foreground flux](docs/experiment.md#checking-the-foreground-without-an-image-grid), [full tilted images](docs/experiment.md#integrating-the-full-tilted-image) and [face-on rings](docs/experiment.md#an-independent-check-at-zero-inclination). Repeating the survey at 512, 1024 and 2048 pixels per side exposes sampling error where thin rings are narrower than a pixel.

## Reproduce the figures and movie

```bash
python -m pip install ".[media]"
python -m scripts.survey
python -m scripts.figures
python -m scripts.movie
```

The [disk model](disk.py) assumes a stationary, razor-thin, opaque annulus, circular geodesic motion and an illustrative intensity profile. It includes gravitational and Doppler shifts. It omits spin, plasma dynamics, scattering in matter and telescope response. The colors are a visualization of frequency-integrated brightness. A comparison with a real observation would require further modeling.

See the [numerical guide](docs/numerics.md) for the camera convention, accuracy limits, optional CUDA path and changes to the Python API. The [review record](docs/review.md) explains which objections led to new checks and which were ruled out.
