# How much disk light appears inside the critical curve?

[Project overview](../README.md) · [Numerical guide](numerics.md) · [Survey data](../data/inclinations.csv)

At **80°** from the disk normal, **4.22%** of the observed disk light falls inside the dashed circle below. This circle marks the boundary between capture and escape for light traveling in vacuum. The bright strip across its lower half comes from gas on the near side of the disk.

![Disk at 80° beside a magnified view of the center. A band of foreground light crosses the lower half of the dashed critical curve.](../figures/view-80.png)

Consider a single pixel on the vertical axis, $1.70M$ below the center. Traced backward, its ray hits the disk at a radius of about $9.8M$, well outside the horizon at $2M$. Masking every pixel inside the circle would erase this light. The [foreground ray test](../tests/test_images.py) checks this [example from Luminet](literature.md#which-light-reaches-the-camera). Here $M=GM_{\rm phys}/c^2$ is one gravitational radius.

## How much light and what fraction?

The disk looks dimmer as the view moves from 75° toward edge-on. Between 75° and 80°, the light inside the circle decreases more slowly than the total, so its share grows. By 85° both the amount and the share have fallen.

| Inclination | Total flux | Flux inside the circle | Share inside |
| ---: | ---: | ---: | ---: |
| 75° | 13.5060 | 0.5406 | 4.00% |
| 80° | 11.0910 | 0.4686 | 4.22% |
| 85° | 8.3154 | 0.2587 | 3.11% |

These are the last three views on the 2048 × 2048 grid. The fluxes use the same relative units. Multiply `flux` by `inside_fraction` in the [CSV](../data/inclinations.csv) to recover the third column. The 5° spacing leaves the exact peak angles uncertain.

## Reproduce the measurement

The [quick example](../README.md#run-the-example) measures one view. After setup, run `python -m scripts.survey` from the repository root to replace `data/inclinations.csv` with all 54 measurements. The [script](../scripts/survey.py) uses 512, 1024 and 2048 pixels per side. On each grid it reuses the same ray trajectories for 18 inclinations from 0° to 85° in 5° steps. Processing 64 rows at a time bounds memory use.

Each screen covers $[-27M,27M]$ along both axes. This includes every ray that can reach the disk, since a ray tangent at the outer rim has $b/M=24/\sqrt{1-2/24}\simeq25.07$. The distance from the image center is $b$, and $B=b/M$ is its value in gravitational radii. The critical curve has $B_c=3\sqrt{3}$.

The [disk](../disk.py) is an opaque equatorial annulus from $6M$ to $24M$. The gas orbits with a steady, axisymmetric intensity profile $(6M/r)^3(1-\sqrt{6M/r})$. The calculation uses the first visible hit, includes the [frequency shift factor](literature.md#why-one-side-is-brighter) $g^4$ and excludes background light. Each pixel contributes its **linear** intensity at the midpoint times its area $(54M/N)^2$. The grid has $N$ pixels per side.

| CSV field | Meaning |
| --- | --- |
| `inclination_deg` | Angle from the disk normal, with 0° face-on |
| `grid_size` | $N$ |
| `flux` | Sum over the full screen in relative units, omitting the common distance factor |
| `inside_fraction` | Fraction of total flux from $b<3\sqrt{3}M$ |
| `higher_fraction` | Fraction of total flux from rays with image order $n\geq1$ |
| `past_rim_fraction` | Fraction of total flux from higher orders whose first crossing lies beyond $24M$ |

Fractions are stored on a 0–1 scale. A direct ray hits the disk at its first equatorial crossing. A higher-order ray misses the material at least once before striking it. For these radii, light inside the critical curve is direct. Those rays fall inward and sweep less than one half-turn before passing inside $6M$.

## Why higher orders rise so steeply

Trace the light backward from the camera. Its first crossing of the disk plane can miss the annulus through the central opening or beyond the outer rim. At high inclinations the second route can reveal the underside of the disk. The fractions below split the higher-order light by the location of that first crossing. Each column uses the **total** disk flux as the denominator.

| Inclination | Through central opening | Past outer rim | All higher orders |
| ---: | ---: | ---: | ---: |
| 65° | 0.510% | 0.000% | 0.510% |
| 70° | 0.503% | 0.118% | 0.621% |
| 75° | 0.492% | 3.114% | 3.605% |
| 80° | 0.485% | 8.155% | 8.640% |
| 85° | 0.475% | 18.170% | 18.645% |

Values are rounded separately from the 2048 grid. At 85°, **97.45% of the higher-order flux** comes from rays that miss beyond the outer rim. Extending the disk could block many of these paths. The steep rise is therefore sensitive to the chosen outer radius and cannot be interpreted as a measurement of the photon ring.

## Predicting the first visible light

There is an analytic check on the onset. The shortest angle a backward ray can sweep before reaching the disk plane is $\pi/2-i$, along the near-side vertical axis. Of all rays inside the critical curve, the limiting critical ray sweeps the largest angle by the inner edge. The [radial first integral](literature.md#from-a-pixel-to-a-trajectory) factors at criticality as $P(u)=2(1/3-u)^2(u+1/6)$, with $u=M/r$. Thus

$$
\psi_6=\int_0^{1/6}\frac{du}{\sqrt{P(u)}}=
2\left[\operatorname{atanh}\sqrt{2/3}-\operatorname{atanh}\sqrt{1/3}\right].
$$

The first nonzero area requires $i>\pi/2-\psi_6\simeq34.1095^\circ$. All three grids give zero through 30° and a small positive fraction at 35°. The location of this threshold depends on the assumed inner edge.

Just above onset, write $\delta=i-i_c$ in radians. The radial width of the lit patch grows linearly in $\delta$. Its azimuthal width grows as $\sqrt{\delta}$ because the first derivative of the crossing angle with respect to azimuth vanishes on the near-side axis. Our intensity law vanishes linearly at the inner edge, adding one more power of $\delta$. The foreground flux should therefore scale as $\delta^{5/2}$. The polar calculation below gives a local exponent of 2.50009 from offsets of 0.10° and 0.05°. This exponent depends on how the disk brightness falls to zero.

One more check fixes the amplitude. Let $c_b=\partial_B\psi(6;B_c)$ and let $\theta$ measure azimuth from the near-side vertical. Expanding the crossing condition to leading order gives

$$
\frac{\sqrt6}{12}(r/M-6) \simeq \delta - c_b(B_c-B) - \tfrac14\sin(2i_c)\theta^2.
$$

At the onset point $g^4=1/4$ and the emitted intensity is approximately $(r/M-6)/12$. Integrating the positive part over $B<B_c$ with weight $B\,dB\,d\theta$ gives

$$
\lim_{\delta\to0^+}\frac{F_{\rm in}}{\delta^{5/2}}
=\frac{2\sqrt{2}}{5c_b\sqrt{\sin(2i_c)}}\simeq2.38320.
$$

The [test](../tests/test_survey.py) evaluates $c_b$ by differentiating the inward sweep integral and compares the coefficient to the polar result at an offset of 0.001°. This is a property of the **assumed emissivity**. For example, in the [Page–Thorne zero-torque model](https://articles.adsabs.harvard.edu/pdf/1974ApJ...191..499P) the flux integral contains the radial derivative of the specific angular momentum. For circular Schwarzschild orbits $L/M=R/\sqrt{R-3}$, with $R=r/M$. Its derivative vanishes linearly at $R=6$, so integrating from that edge gives a quadratic turn-on. Under the same isotropic emission assumption the power would then be $7/2$.

## Sensitivity to pixel size

For each pair of grids, the table gives the largest absolute change over the 18 matched inclinations. A percentage point is 100 times the difference between the stored fractions. The angle in parentheses identifies the view where the maximum occurs.

| Pixels per side | Inside curve, percentage points | Higher orders, percentage points |
| --- | ---: | ---: |
| 512 → 1024 | 0.02091 (85°) | 0.01803 (20°) |
| 1024 → 2048 | 0.00237 (85°) | 0.01781 (85°) |

The worst discrepancy for higher orders barely shrinks. At 85° the three estimates are 18.6453%, 18.6632% and 18.6454%. Successive grids can alternately overcount and undercount narrow rings and sharp edges. At 35° the inside fraction roughly doubles on the first refinement even though its absolute change is tiny. These differences measure sampling sensitivity. They do not bound the error in a continuum image.

## Checking the foreground without an image grid

The [polar reference calculation](../tests/foreground.py) integrates the numerator of the inside fraction independently. Run `python -m tests.foreground` to repeat it. For each $B<\sqrt{27}$, the integral of $1/\sqrt{P(u)}$ gives the sweep to each disk rim. Measure screen azimuth $\theta$ from the downward vertical. The relation $\cos\theta=\cot i\cot\psi$ then restricts the integral to the sector between the rims. The code integrates the inward first-order equation to each sampled angle, accounts for both sides of the rotating disk and weights by $B\,dB\,d\theta$.

| Inclination | Polar integral | 2048 × 2048 image |
| ---: | ---: | ---: |
| 35° | 0.00007186 | 0.00007324 |
| 60° | 0.288010 | 0.288061 |
| 80° | 0.468540 | 0.468565 |
| 85° | 0.258806 | 0.258667 |

These are foreground fluxes in the same relative units as the CSV. The polar integral agrees at the digits shown for 24, 48 and 96 nodes per coordinate. At 80° the grid differs by about 0.0053% of the foreground flux. At 35° the small illuminated patch makes the relative difference closer to 2%.

## Integrating the full tilted image

The [second polar calculation](../tests/polar.py) also checks the denominator. It solves the second-order orbit equation for each escaping impact parameter, locates radial crossings of both disk rims, and uses those events to partition the screen circle into arcs. Within each arc it checks successive equatorial crossings until it finds emitting material or the ray escapes. It integrates the result in $\log(B-B_c)$ and adds the independently computed foreground flux. It uses neither the renderer’s interpolation table nor its first-and-last shortcut.

Run `python -m tests.polar` for these comparisons. It prints inclination, total flux and three fractions in the order shown below. The table converts the fractions to percentages of total flux. The image rows use 2048 pixels per side.

| View and integration | Total flux | Inside curve | Higher orders | Past rim |
| --- | ---: | ---: | ---: | ---: |
| 80°, image | 11.09096 | 4.2247% | 8.6395% | 8.1545% |
| 80°, polar | 11.09096 | 4.2245% | 8.6403% | 8.1554% |
| 85°, image | 8.31541 | 3.1107% | 18.6454% | 18.1704% |
| 85°, polar | 8.31633 | 3.1120% | 18.6542% | 18.1724% |

The largest difference in these fractions is about 0.009 percentage points for higher orders at 85°. The polar result is also approximate. It omits the thin region $0<B-B_c<10^{-7}$ and uses 16 angular nodes per arc and a relative tolerance of $3\times10^{-5}$ for the vector integral. Repeating with 24 nodes and $10^{-5}$ changed these fractions by less than 0.0001 percentage points. The extra digits make numerical differences visible.

At very high tilts the crossing count needs care. Mirrored rays above and below the center can sample nearly identical material on opposite faces. The lower ray can cross the plane outside the outer rim first and acquire one extra count. The [near-edge-on test](../tests/test_boundaries.py) checks this pair at $x=0$, $y=\pm8M$.

## An independent check at zero inclination

For a face-on annulus each image is circular. Integrate $2\pi B I(B)\,dB$ separately between its two [geometric boundaries](literature.md#a-reproducible-ring-benchmark), with $B=b/M$. This avoids the Cartesian grid and the renderer's interpolation table. Integrating orders 0 through 5 gives total flux **23.73690** and a higher-order fraction of **1.08196%**. The 2048-pixel result is **23.73631** and **1.08135%**, a difference of **0.00062 percentage points** in the fraction. Orders above 5 are omitted from this check. Adding order 5 changes the reference fraction by about 0.0000024 percentage points.

<details>
<summary>Reproduce the face-on check with SciPy</summary>

Run this after the Python example in the [ring benchmark](literature.md#a-reproducible-ring-benchmark). It uses that example's orbit equation and edge finder, and compares two Gauss–Legendre orders. The face-on frequency factor simplifies to $g^4=(1-3u)^2$.

```python
import numpy as np


def ring_flux(n, nodes):
    a, b = edge(n, 6), edge(n, 24)
    x, w = np.polynomial.legendre.leggauss(nodes)
    B = (a + b + x * (b - a)) / 2
    rays = [
        solve_ivp(
            orbit, (0, (n + 0.5) * pi), (0, 1 / p), method="DOP853", rtol=1e-12, atol=1e-14
        )
        for p in B
    ]
    assert all(ray.success for ray in rays)
    u = np.array([ray.y[0, -1] for ray in rays])
    intensity = (6 * u) ** 3 * (1 - np.sqrt(6 * u)) * (1 - 3 * u) ** 2
    return pi * (b - a) * np.dot(w, B * intensity)


for nodes in (24, 48):
    flux = [ring_flux(n, nodes) for n in range(6)]
    print(sum(flux), 100 * sum(flux[1:]) / sum(flux))
```

</details>

This experiment varies inclination at fixed geometry and emission. The percentages depend on opacity, disk thickness, the sharp outer cutoff and the choice of intensity law. Finite thickness could strongly affect occultation close to edge-on. Interpreting the fractions as predictions for an observed source would also require a radiation model and the instrument response.
