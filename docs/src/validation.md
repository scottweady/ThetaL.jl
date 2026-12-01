# Validation

Each study below measures ThetaL against something it is not told: an exact solution, a closed-form result from the
literature, or a conservation law no step imposes. Every velocity is a closed-form function of the curve, with no
solver of its own, so what is measured is ThetaL alone. Together they check the order of each scheme in time, the
spectral accuracy in space, and that the stiff part is integrated at its true rate. The data come from
`docs/figures/make_data.jl` (about a minute on 8 threads) and the figures from `docs/figures/plot_figures.py`. The
tests (`test/test_stepping.jl`, `test/test_integrator.jl`) check the same orders at smaller sizes.

| Study | Reference | Measured |
|:--|:--|:--|
| [Order in time](@ref) | exact rigid motion, ``\exp(tA)``, a manufactured ellipse | rigid motion to roundoff; ETDRK2 order 2, ExpEuler order 1, under wrong symbols too |
| [An exact nonlinear solution](@ref) | the flow map of a Lamb–Oseen vortex | orders 2 and 1 in ``\Delta t``; exponential in ``N``, to ``10^{-7}`` at ``N = 128`` |
| [Linear stability of a circle](@ref) | Gage & Hamilton (1986), Mullins (1957) | every mode within ``10^{-6}`` relative of theory |
| [The measured symbol](@ref) | circle linearizations, the leading term, a varying mobility | `measure_symbol` exact to ``10^{-7}`` on a circle; local stiffness within 0.012 at ``k = 48`` |
| [Conservation laws](@ref) | ``dA/dt = -2\pi`` (curve shortening), ``dA/dt = 0`` (surface diffusion) | orders 2 and 1 |
| [Equilibria](@ref) | the vesicle shape equation | energy exponential in ``N`` to roundoff; residual below ``10^{-11}`` |

## Order in time

![Convergence: rigid rotation, a linear flow, surface diffusion, a manufactured solution](assets/convergence-light.png)
![Convergence: rigid rotation, a linear flow, surface diffusion, a manufactured solution](assets/convergence-dark.png)

*(a)* A smooth curve turning once about a point outside it. With the rigid split the shape after a turn is exact to
roundoff at any step, for both schemes. Without it (`rigid = :none`) the rotation is an explicit transport, stable
only below Δt ≈ 10⁻³ and second order there. *(b)* A linear flow ``u = Ax``, against the exact image of the curve:
ETDRK2 is second order, ExpEuler first. *(c)* Surface diffusion (``U = \kappa_{ss}``, symbol ``\sigma = -q^4``),
the error in the length at ``t = 0.05``. From a relaxed state both schemes keep their orders; from the shape itself
the first steps carry an initial layer ([Limits](@ref)). *(d)* A manufactured deforming ellipse, its axes and
orientation changing in time, with ``U = -F_t/|\nabla F|`` from its level set ``F``. It is second order whatever
symbol is given, including deliberately wrong ones.

## An exact nonlinear solution

In the Lamb–Oseen vortex of [Wind-up in a vortex](@ref) each point turns about the origin at its own angular speed
``\omega(r) = (1 - e^{-r^2})/r^2``, so the exact curve at time ``t`` is the image of the starting circle
``|x - (1, 0)| = \tfrac12`` under ``x \mapsto R(\omega(|x|)\,t)\,x``. The distance of a computed point from it is
``|F|/|\nabla F|``, where ``F(x, t)`` maps ``x`` back by ``R(-\omega(|x|)\,t)`` and measures it against the circle.
The tracked points are not material points (they stay at equal arclength), so a distance to the curve is the right
measure, not a distance to a particle path. The flow stretches the disk into a filament, the motion is not stiff,
and no symbol is given: this checks the rigid split and the explicit part on a strongly deforming curve.

![The vortex wind-up against its exact flow map: error against the step and against the number of points](assets/validation_vortex-light.png)
![The vortex wind-up against its exact flow map: error against the step and against the number of points](assets/validation_vortex-dark.png)

*(a)* The largest distance from the exact curve at ``t = 2``, with ``N = 256``: ETDRK2 is second order
(``5.0 \times 10^{-4}`` at ``\Delta t = 0.05`` to ``2.0 \times 10^{-6}`` at ``0.003``), ExpEuler first.
*(b)* The same with ``N`` held fixed and ``\Delta t = 5 \times 10^{-4}``: the error falls exponentially, from
``10^{-2}`` at ``N = 16`` to ``10^{-7}`` at ``N = 128``, where the time step's error takes over. The example's own
run, with N doubling from 64 to 8192 and ``\Delta t = \tfrac12 L/N``, stays within ``4 \times 10^{-4}`` of the
exact curve to ``t = 10`` (its check in [Wind-up in a vortex](@ref)).

## Linear stability of a circle

A circle perturbed by one mode, ``r = R + a_k(t)\cos k\theta`` with ``a_k(0) = 10^{-4}``, has a closed-form
amplitude in each of two flows. The measured ``a_k`` is the ``\cos k\theta`` coefficient of ``r(\theta)``, from a
least-squares fit in the harmonics of ``k`` that the ``k``-fold symmetry allows. Every run uses ``N = 128`` held
fixed and the stiff symbol of the flow. The comparison tests that the exponential integrator gives each mode its
correct rate, over five decades of decay and across rates that differ by a factor of fifty.

- **Mean curvature flow**, ``U = -\kappa``. The circle shrinks as ``R^2 = R_0^2 - 2t`` and the perturbation
  linearizes to ``\dot a_k = -(k^2 - 1)\,a_k/R^2``, so ``a_k(t)/a_k(0) = (R/R_0)^{k^2-1}``: every mode with
  ``k \ge 2`` decays faster than the circle shrinks, and the curve becomes round as it vanishes (Gage & Hamilton
  1986).
- **Surface diffusion**, ``U = \kappa_{ss}``. The area and the radius stay fixed and
  ``a_k(t)/a_k(0) = \exp(-k^2(k^2-1)\,t/R^4)``: Mullins' (1957) rate on a circle.

![Mode amplitudes under mean curvature flow and surface diffusion against linear theory, and the largest relative error per mode](assets/validation_linear-light.png)
![Mode amplitudes under mean curvature flow and surface diffusion against linear theory, and the largest relative error per mode](assets/validation_linear-dark.png)

*(a, b)* Computed amplitudes (circles) against theory (lines). *(c)* The largest relative difference from theory
over each run: below ``10^{-6}`` for every mode.

## The measured symbol

`measure_symbol` ([Symbols, filter and resolution](@ref)) measures the rate of each mode of a velocity by
perturbing the curve and differencing ``\theta_t``. It is how a symbol is found or checked for a velocity with no
closed form, so it is checked here where the answer is known.

![measure_symbol against the exact rates on a circle, the leading term on a star, and a local stiffness from windows](assets/validation_symbol-light.png)
![measure_symbol against the exact rates on a circle, the leading term on a star, and a local stiffness from windows](assets/validation_symbol-dark.png)

*(a, b)* On the unit circle (``N = 128``, every mode ``k = 2, \dots, 63``) the measured rates against the exact
linearizations of the step's ``\theta_t``: ``2 - q^2`` for curve shortening and ``q^2 - q^4`` for surface
diffusion. The relative error is ``10^{-9}`` at low ``q``, the ``O(\varepsilon^2)`` of the central difference
(``\varepsilon = 10^{-4}``), and below ``10^{-7}`` up to the highest mode. *(c)* On the five-lobed star
(``N = 256``) the rate is not known in closed form, but at high ``q`` it approaches the leading term,
``-q^2`` and ``-q^4``, the symbol each flow is given: the gap falls from tens of percent at ``q < 12``, where the
lobes couple to the mode, to below 1 % at ``q \approx 67``. *(d)* ``U = -a(x)\kappa`` with the mobility
``a = 1 + 0.8x_1`` on the unit circle, whose stiffness varies along the curve by a factor of nine. Sixteen
windows (`windows = 16`) give the local rate ``-\mathrm{Re}\,\lambda/q^2``, against ``a`` at each window's center:
within 0.04 at ``k = 32`` and 0.012 at ``k = 48``, as the packet holds more wavelengths. The whole-curve mode would
see only the mean, 1.

## Conservation laws

The area of a curve obeys ``dA/dt = \oint U\,ds``. Under mean curvature flow that is ``-2\pi`` for any simple
closed curve (``\oint\kappa\,ds = 2\pi``), and under surface diffusion it is ``\oint\kappa_{ss}\,ds = 0``. Neither
is imposed by the step, so the error in the area is a check on the whole method.

![The relative error in the area under mean curvature flow and surface diffusion against the step](assets/validation_area-light.png)
![The relative error in the area under mean curvature flow and surface diffusion against the step](assets/validation_area-dark.png)

*(a)* The five-lobed star of [Mean curvature flow](@ref) to half its extinction time ``A_0/4\pi``, ``N = 256``,
with ``\Delta t = c/\max\kappa^2`` as in the example: second order for ETDRK2 (``10^{-3}`` to
``9 \times 10^{-6}``), first for ExpEuler. *(b)* A four-lobed flower under surface diffusion to ``t = 0.02``,
``N = 128``: second order for ETDRK2 (``2 \times 10^{-4}`` to ``7 \times 10^{-7}``), first for ExpEuler. The run
starts from the flower relaxed for ``t = 0.002``; from the raw shape the first steps carry the initial layer of
[Limits](@ref), and ETDRK2 loses its order.

## Equilibria

The vesicles of [Vesicles](@ref) relax to equilibria of the bending energy at fixed area and length. At an
equilibrium the velocity ``U = \kappa_{ss} + \tfrac12\kappa^3 + p - \sigma\kappa`` vanishes, which is the shape
equation of a two-dimensional vesicle with ``p`` and ``\sigma`` its Lagrange multipliers. Each run starts from an
ellipse of reduced area ``\nu`` and runs to ``t = 1`` with ``N`` held fixed.

![The vesicle equilibrium energy against the number of points, and the shape-equation residual against time](assets/validation_vesicles-light.png)
![The vesicle equilibrium energy against the number of points, and the shape-equation residual against time](assets/validation_vesicles-dark.png)

*(a)* The relative error in the equilibrium energy against ``N``, measured from ``N = 256``. It falls
exponentially to roundoff by ``N = 48`` for ``\nu = 0.9`` and by ``N = 64`` for ``\nu = 0.6``, whose biconcave
shape has more curvature to resolve. ``\nu`` itself is held to ``10^{-15}``. *(b)* The largest residual of the
shape equation, ``\max|U|``, at ``N = 128``. It falls from about 10 to below ``10^{-11}``, so the end state is an
equilibrium to near roundoff for a fourth derivative.

## References

- M. Gage and R. S. Hamilton (1986), The heat equation shrinking convex plane curves, *J. Differential Geom.* 23,
  69–96.
- W. W. Mullins (1957), Theory of thermal grooving, *J. Appl. Phys.* 28, 333–339.
