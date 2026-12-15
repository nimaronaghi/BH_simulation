# What does the dark center measure?

[Project overview](../README.md) · [Inclination experiment](experiment.md) · [Numerical guide](numerics.md)

Trace a ray backward through a dark pixel. It might reach the horizon, pass through a gap in the disk, or simply point to a dim patch of sky. Change the light sources while keeping the spacetime fixed and the dark region can change. The boundary between capture and escape in vacuum stays put.

This guide connects the image to the equations and gives a [standalone calculation of ring radii](#a-reproducible-ring-benchmark). All radii below use the gravitational length $M=G M_{\rm phys}/c^2$. Times use $M/c$. The observer is static at infinity. The image plane records impact parameters, which for a distant observer at distance $D$ correspond to small angles $b/D$ in radians.

## Three radii with different meanings

| Quantity | Schwarzschild value | Where it lives |
| --- | ---: | --- |
| Event horizon | $r=2M$ | A surface in spacetime |
| Photon sphere | $r=3M$ | The location of unstable circular light orbits |
| Critical curve | $b=3\sqrt{3}M$ | A circle on the observer's image plane |

The first two use the areal radius, defined by a sphere's area $4\pi r^2$. The third uses the perpendicular offset of an asymptotic ray. A uniform luminous sphere at infinity would produce a dark disk bounded by the critical curve. A finite-distance camera has a different angular mapping. [Perlick & Tsupko (2022), §§II–III](https://arxiv.org/pdf/2105.07101) derive this distinction, and [Gralla, Holz & Wald (2019), §III](https://arxiv.org/pdf/1906.00873) show how changing the illumination changes the image.

## From a pixel to a trajectory

Spherical symmetry confines each ray to a plane. Write $B=b/M$, $u=M/r$ and let $\phi$ increase along the backward ray from the observer. For $B>0$, the vacuum orbit obeys

$$
\left(\frac{du}{d\phi}\right)^2 = P(u) = B^{-2} - u^2 + 2u^3,
\qquad u(0)=0,\quad u'(0)=1/B.
$$

This is [Iyer & Petters (2007), Eq. 5](https://arxiv.org/pdf/gr-qc/0611086) in dimensionless variables. The radial ray $B=0$ falls straight in. For $B>0$, the polynomial $P$ on $0\leq u\leq1/2$ has its minimum at $u=1/3$. That minimum vanishes for $B_c=\sqrt{27}$. Below that impact parameter a vacuum ray reaches the horizon. At equality it asymptotically approaches the photon sphere. Above it, the minimum is negative. The ray turns at the **smallest positive root** $u_t$ before reaching $1/3$ and returns to infinity.

For a returning ray the deflection in radians is

$$
\alpha(B) = 2\int_0^{u_t}\frac{du}{\sqrt{P(u)}}-\pi.
$$

The factor of two combines the incoming and outgoing legs. Subtracting $\pi$ removes the angular sweep of a straight line. The [scattering calculation](../geodesic.py) substitutes $u=u_t(1-s^4)$ to cancel the inverse square-root singularity at a simple turning point and concentrate samples there. It subtracts the flat-space contribution inside the integral to retain small deflections. The integral still grows without bound as the two positive roots merge. Keep the full angle when counting windings. Reducing it modulo $2\pi$ can hide an entire missed orbit.

### Two limits that catch different errors

* **Weak bending.** For $B\gg 1$, [Iyer & Petters, Eq. 23](https://arxiv.org/pdf/gr-qc/0611086) give, after changing variables, $\alpha=4/B+15\pi/(4B^2)+128/(3B^3)+O(B^{-4})$. The leading term alone gives a useful scale far from the hole. Subtracting it and multiplying the residual by $B^2$ should reveal the next coefficient, $15\pi/4$.
* **Near capture.** Write $\epsilon=B/B_c-1>0$. From [Bozza (2002), Eqs. 47–50](https://arxiv.org/pdf/gr-qc/0208075), $\alpha+\ln\epsilon$ approaches $\ln[216(7-4\sqrt{3})]-\pi\simeq-0.40023$. A tenfold decrease in $\epsilon$ adds about $2.303$ radians of bending. This tests the root choice and precision near the critical curve.

Neither expansion is a high-precision reference across the entire image. The [elliptic-integral expression in Iyer & Petters, Eq. 8](https://arxiv.org/pdf/gr-qc/0611086) and the differential equation below offer separate routes to evaluating the same physics.

## Which light reaches the camera?

**Distant sky.** An escaping ray selects a direction on a celestial sphere. Vacuum lensing changes the apparent area and multiplicity of resolved sources while preserving specific intensity for static endpoints at infinity. The synthetic stars illustrate that mapping. Quantitative photometry of unresolved stars requires integrating each pixel's footprint on the sky, especially where neighboring rays separate rapidly. [Bruneton (2020), §3.3.2](https://arxiv.org/pdf/2010.08735) describes one such filtering method.

**Opaque disk.** The model uses the first intersection with emitting material. Crossing the equatorial plane inside the central hole or outside the outer rim leaves the ray free to hit the disk later. Conversely, a ray that would eventually fall through the horizon can encounter the near side of the disk first. At an inclination of $80^\circ$ from the disk normal, a ray on the near-side vertical axis at $B=1.70$ sweeps just $10^\circ$ before hitting the disk at $r\simeq9.8M$. This is the geometry of ray 3 in [Luminet (1979), Fig. 4](https://articles.adsabs.harvard.edu/pdf/1979A%26A....75..228L). Painting a black circle over the disk would erase this foreground light.

**Image order.** For a face-on observer, equatorial crossings occur at $\phi=(n+1/2)\pi$ with $n=0,1,2,\ldots$. Gralla, Holz & Wald's [Figs. 2 and 4](https://arxiv.org/pdf/1906.00873) place the second crossing outside the horizon for roughly $5.02<B<6.17$ and the third for $5.19<B<5.23$. These ranges count *possible crossings* of an extended plane. The finite annulus narrows them, and opacity determines which ones are visible. Their transparent model sums emission from multiple crossings.

### Why one side is brighter

For material on circular Schwarzschild geodesics, let $R=r/M$ and $\lambda=L_z/(EM)$, the photon's signed axial angular momentum per unit energy in gravitational units, with $G=c=1$. The distant observer measures the frequency ratio

$$
g = \frac{\nu_{\rm obs}}{\nu_{\rm em}}
  = \frac{\sqrt{1-3/R}}{1-\lambda R^{-3/2}},
\qquad I_{\rm obs}=g^4 I_{\rm em}.
$$

Here the disk rotates in the positive azimuthal direction. The denominator distinguishes approaching and receding material. Face-on, $\lambda=0$ and the two sides agree. Three powers of $g$ follow from invariance of $I_\nu/\nu^3$ in vacuum. Integrating over frequency supplies the fourth. This is **bolometric intensity** in relative units. See [Luminet, Eqs. 16–19](https://articles.adsabs.harvard.edu/pdf/1979A%26A....75..228L) for orbital motion and [Gralla, Holz & Wald, Eqs. 10–11](https://arxiv.org/pdf/1906.00873) for the frequency integration.

The prescribed radial profile $I_{\rm em}\propto R^{-3}(1-\sqrt{6/R})$ uses the Newtonian zero-torque shape with the inner edge at the Schwarzschild innermost stable circular orbit. The outer cutoff at $24M$ is a modeling choice. Differentiation gives a peak at $R=49/6\simeq8.17$ before lensing or redshift. This use of the fourth power of the temperature profile in [Zimmerman et al. (2005), Eq. 5](https://arxiv.org/pdf/astro-ph/0408209) simplifies the emission model. The relativistic disk flux in [Luminet, Eq. 15](https://articles.adsabs.harvard.edu/pdf/1979A%26A....75..228L) peaks farther out, near $9.55M$.

## A reproducible ring benchmark

How thin should a ring be? Solve for the two impact parameters that hit the inner and outer edges at each specified crossing. For a face-on disk from $6M$ to $24M$, the reference values below come from the differential equation, independently of the rendering grid. The entries give geometric boundaries even where the local emission vanishes. Here $n$ counts earlier crossings of the equatorial plane.

| Order $n$ | Inner $b/M$ | Outer $b/M$ | Width in units of $M$ |
| ---: | ---: | ---: | ---: |
| 0 | 6.93214848 | 24.98032895 | 18.04818047 |
| 1 | 5.47891372 | 5.90646057 | 0.42754685 |
| 2 | 5.20798959 | 5.22160835 | 0.01361876 |
| 3 | 5.19666221 | 5.19724009 | 0.00057788 |

Even on the finest [survey grid](experiment.md#sensitivity-to-pixel-size), each pixel spans $54M/2048\simeq0.0264M$. The $n=2$ ring is about half a pixel wide. More integration steps along the same rays cannot resolve it. That requires sampling more positions on the screen.

[Bisnovatyi-Kogan & Tsupko (2022), §VII](https://arxiv.org/pdf/2201.01716) provide a second comparison with an outer radius of **$15M$**. They give the direct image area relative to the unlensed disk as about 1.10 and the secondary area relative to the direct image as 0.017. The calculation below gives 1.09508 and 0.016995. For the next area ratio it gives 0.03072 compared with their approximate 0.030. At high orders successive area ratios approach $e^{-\pi}\simeq0.0432$. These are solid-angle ratios. Flux also depends on the intensity along each ray.

<details>
<summary>Reproduce both annuli in Python with SciPy</summary>

Differentiating the radial first integral gives $u''=3u^2-u$, which remains regular through the turning point. For each of these edges, bracket the solution between the critical impact parameter and that for a ray tangent at the specified radius. Stop if the ray escapes before the target angle. Its residual is then negative. The calculation prints the outer disk radius, order, two image radii and area ratio.

```python
from math import pi, sqrt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def orbit(phi, y):
    u, v = y
    return v, 3 * u * u - u


def escape(phi, y):
    return y[0]


escape.terminal = True
escape.direction = -1


def edge(n, radius):
    def residual(B):
        sol = solve_ivp(
            orbit,
            (0, (n + 0.5) * pi),
            (0, 1 / B),
            events=escape,
            method="DOP853",
            rtol=1e-12,
            atol=1e-14,
        )
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol.y[0, -1] - 1 / radius

    return brentq(residual, sqrt(27), radius / sqrt(1 - 2 / radius), xtol=1e-12)


for outer in (15, 24):
    previous = pi * (outer**2 - 6**2)
    for n in range(4):
        inner_B, outer_B = edge(n, 6), edge(n, outer)
        area = pi * (outer_B**2 - inner_B**2)
        print(outer, n, f"{inner_B:.8f}", f"{outer_B:.8f}", f"{area / previous:.6g}")
        previous = area
```

</details>

## What the checks establish

[Gold et al. (2020)](https://authors.library.caltech.edu/records/05cx0-5tq46) compare trajectories, images and observables separately and identify camera placement as a source of disagreement. [Pelle et al. (2022), §§4–6](https://arxiv.org/pdf/2206.06429) likewise separate geodesic tests from image and flux convergence. For this simulation, compare unwrapped angles first, then ring locations and intensity ratios, then image integrals at fixed physical extent as the pixel size decreases. Use the linear intensities before applying a display stretch or color map.

An orbiting brightness pattern introduces another assumption. Evaluating all pixels at one emission phase freezes the source while the light travels, the *fast-light* approximation. Paths that wind around the hole have different travel times. A time-resolved prediction for a distant observer would require evaluating the source at each ray's own emission time, as discussed in [Bronzwaer et al. (2018)](https://arxiv.org/abs/1801.10452). Numerical agreement on static rays alone cannot validate a flare light curve, a plasma model or a fit to telescope data.
