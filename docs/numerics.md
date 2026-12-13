# Numerical guide

[Project overview](../README.md) · [Inclination experiment](experiment.md) · [Physics and references](literature.md)

## Reading a render

After [installation](../README.md#run-the-example), `bh-render --help` lists the options in [`demo.py`](../demo.py). The default scene is a 768 × 768 disk at 72°. Use `--size` to set the number of pixels per side and `--inclination` for the angle in degrees from the disk normal, from 0° up to but excluding 90°.

The disk PNG shows the square root of the intensity in false color. Use `--data disk.npz` to save the values before that transformation. Distances below use one gravitational radius $M=GM_{\rm phys}/c^2$. Each field has one entry per pixel except the scalar `inclination_deg`.

| Field | Meaning |
| --- | --- |
| `x`, `y` | Position on the camera screen in units of $M$ |
| `radius` | Radius of the first visible disk hit in units of $M$ |
| `g` | Observed frequency divided by emitted frequency |
| `intensity` | Linear intensity integrated over frequency, in relative units |
| `order` | Number of earlier disk-plane crossings before the hit. A direct hit has order 0. |
| `past_rim` | True for a visible higher-order ray whose first crossing was beyond the outer edge |

A ray that misses has order −1, zero intensity, `past_rim=False` and `NaN` for both radius and frequency ratio. To measure how much of the higher-order light first missed beyond the rim, use the [80° example](../README.md#run-the-example) output.

```python
import numpy as np

with np.load("disk.npz") as frame:
    light = frame["intensity"]
    higher = light[frame["order"] >= 1].sum()
    past_rim = light[frame["past_rim"]].sum()
    print(f"{higher / light.sum():.2%} of all light is higher order")
    print(f"{past_rim / higher:.2%} of higher-order light first missed beyond the rim")
```

For the 512 × 512 example the two percentages are 8.64% and 94.42%. The [survey](experiment.md#why-higher-orders-rise-so-steeply) divides both fluxes by the total, so its `past_rim_fraction` uses a different denominator from the second line.

With `--scene sky`, [the renderer](../ray_tracing.py) samples a seeded star field and leaves captured directions black. The sky archive contains only `intensity`, and the grayscale PNG uses a power of 0.4. Disk inclination has no effect on this scene.

## Rebuilding the figures and movie

Run these commands from the repository root in the same environment. The [survey](../scripts/survey.py) replaces the CSV, and the [figure script](../scripts/figures.py) replaces the two plots (PNG and PDF) and the 76° panorama. You can skip the survey to plot the existing data.

```sh
python -m scripts.survey
python -m scripts.figures
```

The [movie script](../scripts/movie.py) needs the optional media dependencies. Preview a single 78° frame before encoding the full sweep.

```sh
python -m pip install ".[media]"
python -m scripts.movie --preview preview.png
```

Run `python -m scripts.movie` to replace [the 14-second movie](../figures/inclination.mp4). To reproduce the [80° close-up](../figures/view-80.png) separately, use the same two cameras at a fixed angle.

```python
from PIL import Image
from scripts.movie import draw, scene

Image.fromarray(draw(scene(), 80)).save("view-80.png")
```

## From a screen coordinate to an intensity

Screen coordinates are in gravitational lengths. Positive $x$ points right and positive $y$ points up. Arrays are stored with the upper row first and sampled at pixel centers. The observer looks from $\mathbf{n}=(\sin i,0,\cos i)$ with screen axes $(0,1,0)$ and $(-\cos i,0,\sin i)$. The positive angular momentum of the gas points along the disk normal $+z$. With this choice the photon's axial angular momentum per unit energy in gravitational units is $\lambda=-x\sin i$.

Let $B=\sqrt{x^2+y^2}$. In the ray plane the vertical position divided by radius is $\cos i\cos\psi+(y/B)\sin i\sin\psi$. The first equatorial crossing is at $\psi_0=\operatorname{atan2}(\cos i,-(y/B)\sin i)$, and the others are spaced by $\pi$. The radial ray at $B=0$ misses the annulus. Exactly edge-on viewing is excluded because a ray in the disk plane gives a degenerate intersection.

1. [`bending_angle`](../geodesic.py) uses 64-point Gauss–Legendre quadrature by default. It returns radians for escaping rays. The total sweep is $\pi+\alpha$. Non-escaping rays have no scattering angle, represented by `NaN`. They still have an incoming branch.
2. [`disk_radius`](../disk.py) uses symmetry about the turning point. On the return leg, measure the angle back from the source at infinity. When the ray plunges or tends to the photon sphere only the observer-side segment is used.
3. On either leg, the largest angle in the domain $R=r/M\geq6$ occurs for the ray tangent to $R=6$. Its impact parameter is $6/\sqrt{1-2/6}$, giving an angle of about 2.078 rad. At fixed endpoint radius, both $\psi$ and $\psi/B$ increase with $B$ up to tangency by the [first integral](literature.md#from-a-pixel-to-a-trajectory). For larger turning radii the tangent sweep decreases as the bending decreases. Each emitting leg therefore spans less than $\pi$. Only the first and the last crossing can contribute. The first hit in $6\leq R\leq24$ wins.
4. The radius calculation tabulates $w=B/(\psi R)$ over the rectangle $0\leq\psi\leq2.2$, $0\leq\psi/B\leq0.30$. It uses 128 fourth-order Runge–Kutta steps on a 97 × 97 grid followed by bicubic interpolation. The rescaled equation is given in [`_incoming_table`](../disk.py). These limits depend on the inner radius. Moving the emitting edge inward requires revisiting both the table bounds and the first/last crossing argument.
5. [`Camera.observe`](../disk.py) returns a linear bolometric intensity in arbitrary units. The [frequency shift](literature.md#why-one-side-is-brighter) is applied at the first visible radius. Average or integrate the linear values before any display transform.

## Two checks near capture

![Unwrapped bending angles from quadrature and direct orbit integration agree. The weak-field and logarithmic approximations work at opposite ends of the range.](../figures/scattering.png)

The open circles come from an [independent orbit integration](../tests/reference.py) that detects the turning point and escape. Near the capture threshold the ray can make several turns, while the leading weak-field approximation $4/B$ stays finite. The right panel plots the fractional underestimate of each [approximation](literature.md#two-limits-that-catch-different-errors). The logarithmic curve stops at $B/B_c-1=0.3$, where $B_c=3\sqrt{3}$. [Download the plot as a PDF](../figures/scattering.pdf).

At the critical impact parameter the incoming orbit has a closed form in terms of the inverse radius $u=M/r$.

$$
u(\psi) = \frac12\tanh^2\!\left(\frac{\psi}{2}+\operatorname{atanh}\frac{1}{\sqrt3}\right)-\frac16.
$$

The [reference tests](../tests/test_reference.py) compare the interpolated radius against this solution on the approach to the disk at the critical value and its nearest floating-point neighbors. The steep dependence of the **total** sweep on $B$ is evaluated by quadrature before folding back the outgoing branch. The interpolation table only describes the smooth short segment at $R\geq6$. It never has to interpolate between different winding counts.

The flat-space comparison inside the bending integral uses the same turning point. With $z=r_{\rm min}/r$ and $q=2M/r_{\rm min}$, set $D_0=1+z$ and $D=D_0-q(1+z+z^2)$. The code evaluates $1/\sqrt{D}-1/\sqrt{D_0}$ as $q(1+z+z^2)/[\sqrt{D D_0}(\sqrt{D}+\sqrt{D_0})]$ to avoid cancellation. A regression checks the leading coefficient even at $B=10^{18}$.

## Accuracy and scope

The tests include the weak-field expansion, the logarithmic limit and quadrature refinement at $B/B_c-1=10^{-6}$. Binary64 rounding of $B$ and $B_c$ gets amplified by the logarithmic singularity. Changing quadrature order cannot recover an input offset lost to rounding. Do not extrapolate the sampled tolerances to arbitrarily close approaches or to pixels exactly on a disk edge. A boundary pixel can switch order when a tiny change moves the intersection across a rim.

The [survey](experiment.md) and command-line disk images use one ray per pixel. The [wide image](../figures/disk.png) spans $54M$ by $27M$, centered at $(0,2M)$. It averages four rays per pixel, refining the samples close to the critical curve, then applies a square-root stretch. The 1920 × 1080 movie shows 54 and 16 gravitational lengths across the two panels. Both use the same fixed intensity scale in relative units, with a square-root stretch and no normalization between frames. It sweeps through inclinations, so the playback time has no physical meaning. Some higher orders remain unresolved.

The [review record](review.md) describes the questions that led to the boundary tests and the independent flux integrals. Run `python -m tests.foreground` and `python -m tests.polar` separately from the unit tests to reproduce the [reference tables](experiment.md#checking-the-foreground-without-an-image-grid).

## Reference environment

The checked-in calculations and figures were generated on Windows with Python 3.12.14, NumPy 2.5.5, SciPy 1.18.1, Matplotlib 3.11.2, Pillow 13.0.0 and imageio-ffmpeg 0.8.2. The optional comparison used CuPy 14.2.0 on an NVIDIA GeForce RTX 5060 Laptop GPU. Font rendering, compression and floating-point reductions may vary across systems. Compare linear measurements before comparing display files.

## Running on a GPU

NumPy is the default. With a compatible CuPy installation, explicitly pass the module to use CUDA for scattering and sky rendering. The disk interpolation, survey and plotted results use CPU NumPy and SciPy.

```python
import cupy as cp
from black_hole import BlackHole
from ray_tracing import render

gpu_image = render(BlackHole(5e30), 512, fov=8, xp=cp)
cpu_image = cp.asnumpy(gpu_image)
```

Set the environment variable `BH_TEST_GPU=1` before running `python -m unittest discover -v` to include the CPU/GPU comparison. The CUDA check is skipped by default.

## Changes from the initial examples

* `BlackHole.mass` is in kilograms, `rg` and `rs` are in metres, and `rs = 2 * rg`. The original example mass of $5\times10^{30}$ kg corresponds to about 2.5 solar masses. At fixed dimensionless field of view the image is independent of mass.
* `deflection_angle(bh, x, y)` retains the leading weak-field expression for metre inputs. Use `bending_angle(B)` for the full scattering calculation, passing a dimensionless impact parameter.
* `trace_rays` now returns sky longitude and latitude in radians. An angular deflection cannot be subtracted directly from a physical screen coordinate. `render` and `trace_rays` keep the original `fov` as a **half-width in Schwarzschild radii**. `Camera.square` uses a half-width in gravitational lengths.
* The seeded sky consists of smooth synthetic spots on a sphere. Rays sample the sky by direction, avoiding clipping to a finite source plane. A point sample can alias small features near the critical curve. This scene illustrates geometry and has no photometric calibration.
