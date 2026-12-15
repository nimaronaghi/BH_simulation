# Review notes and numerical checks

[Project overview](../README.md) · [Numerical guide](numerics.md) · [Independent flux calculations](experiment.md#checking-the-foreground-without-an-image-grid)

Two AI-assisted reviews raised questions about the equations, the implementation and the interpretation of the images. Each model received self-contained scientific questions through its command-line interface. The code, numerical tables and media stayed local. Neither model ran the simulation or verified the results. The links below point to the tests and calculations used to investigate those questions.

## First round · Claude Fable 5.2, maximum effort

**Could the renderer erase all foreground light?** The review interpreted “exterior” as restricting the screen to $b>b_c$. Here the restriction is on the **emission radius** $r\geq6M$. A plunging ray can meet the disk there. The [near-side example](literature.md#which-light-reaches-the-camera) and the [polar integral](experiment.md#checking-the-foreground-without-an-image-grid) check this distinction. A new test uses the exact critical orbit and the nearest representable impact parameters on each side of it.

**Can interpolation wash out narrow images?** The total sweep is computed for each ray. The table represents only the short exterior part of the path. The [order-four comparison](../tests/test_reference.py) exercises the full calculation. Image sampling still limits the resolution of thin rings. Comparing 64 and 128 quadrature nodes on a sequence of impact parameters tests numerical integration separately from pixel size.

**What drives the rise in higher orders?** This prompted a new measurement. Each visible higher-order ray now records whether it first missed beyond the outer rim. The [result](experiment.md#why-higher-orders-rise-so-steeply) changes how to read the sharp increase near edge-on. The same review suggested checking the onset power law, which is now a regression test.

## Second round · Gemini 4 Carbon, High

The Antigravity CLI offered Low, Medium and High for this model. The second review considered the revised interpretation, the treatment of captured rays and the validation strategy.

**A missing integral.** Individual orbits, a face-on flux integral and an inclined foreground integral still leave the total light of an inclined disk unchecked. The [independent tilted calculation](../tests/polar.py) now integrates every visible order on polar arcs, with angular boundaries at the disk rims. It also provides a check on the outer-rim interpretation.

**An edge case for the crossing count.** At almost 90° two mirror rays can approach the same brightness while retaining different order labels. The [boundary tests](../tests/test_boundaries.py) check that limit, the radial ray and the transition across the inner-rim tangent. The implementation does not take the first angle modulo $\pi$, subtract a divergent constant at the turning point, or normalize the interpolation grid by a ray-dependent maximum angle. Those proposed failure modes apply to different implementations.

**Dependence on the emission law.** The onset test now checks the predicted coefficient as well as the exponent. A relativistic zero-torque emissivity changes the exponent. The [experiment](experiment.md#predicting-the-first-visible-light) spells out the distinction. A count of earlier plane crossings alone cannot identify a photon ring.

## What remains uncertain

The two solvers share the spacetime, disk geometry and emission assumptions. Agreement constrains numerical error within that model. A model of matter around a particular black hole would need additional physics and independent observational constraints. The image grid does not resolve arbitrarily thin subrings. Numerical comparisons and tests in this repository are not a substitute for scientific peer review.
