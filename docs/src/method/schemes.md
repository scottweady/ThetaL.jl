# Schemes

## One step of all curves

At small scales the tangent angle of each curve relaxes as ``\theta_t \approx \sigma_k \hat\phi_k``, with the
growth rate ``\sigma_k = \sigma(2\pi|k|/L) < 0`` of mode ``k`` given by the symbol ([Symbols, filter and
resolution](@ref)). Each curve's equation is written as

```math
\hat\phi_t = \sigma_k \hat\phi_k + \hat R_k, \qquad R = \theta_t - \sigma \hat\phi,
```

with the remainder ``R`` treated explicitly. A one-step exponential scheme takes, per curve and mode, with
``z = \sigma_k h``:

```math
\hat\phi^{(i)} = e^{c_i z} \hat\phi + h \sum_{j < i} A_{ij}(z)\, \hat R^{(j)},
```

```math
\hat\phi_{n+1} = e^{z} \hat\phi + h \sum_i b_i(z)\, \hat R^{(i)}.
```

The length uses the same weights at ``z = 0``. The point ``x_0`` moves on the rigid motion plus the deformation's
drift, exactly for a constant rigid motion; for ETDRK3 and ETDRK4 its step has the scheme's order ([The step of
x₀](@ref)). Each
stage after the first evaluates the velocity once, for all curves together: the curves are coupled only through it. The velocity at the end of a step is the next step's first stage.

## The schemes

| Scheme | ``c`` | Order | Evaluations per step | Embedded (order) | With no symbol | Stable for every Δt |
|:--|:--|:--|:--|:--|:--|:--|
| `ETDRK2()` (default) | ``0, \tfrac12`` | 2 | 2 | exponential Euler (1) | explicit midpoint | ``0 \le \lambda/\sigma \le 3/2`` |
| `ETDRK3()` | ``0, \tfrac13, \tfrac23`` | 3 | 3 | from stages 1, 2 (2) | Heun's third-order method | ``0 \le \lambda/\sigma \le 1.62`` |
| `ETDRK4()` | ``0, \tfrac12, \tfrac12, 1, \tfrac12`` | 4 | 5 | Krogstad's weights (3) | a five-stage RK of order 4 | ``0 \le \lambda/\sigma \le 2`` |
| `ExpEuler()` | ``0`` | 1 | 1 | none | Euler | ``0 \le \lambda/\sigma \le 2`` |

The weights are those of Hochbruck & Ostermann (2005), with ``\varphi_{j,i} = \varphi_j(c_i z)``,
``\varphi_1(z) = (e^z - 1)/z``, ``\varphi_{k+1}(z) = (\varphi_k(z) - 1/k!)/z`` (by their series for ``|z| < 1``):

- **ETDRK2**, ``c_2 = 1/2``: ``A_{21} = \tfrac12\varphi_{1,2}``; ``b = (\varphi_1 - 2\varphi_2,\ 2\varphi_2)``;
  ``\hat b = (\varphi_1, 0)``.
- **ETDRK3**, ``c = (0, \tfrac13, \tfrac23)``: ``A_{21} = \tfrac13\varphi_{1,2}``,
  ``A_{31} = \tfrac23\varphi_{1,3} - \tfrac43\varphi_{2,3}``, ``A_{32} = \tfrac43\varphi_{2,3}``;
  ``b = (\varphi_1 - \tfrac32\varphi_2,\ 0,\ \tfrac32\varphi_2)``; ``\hat b = (\varphi_1 - 3\varphi_2,\ 3\varphi_2,\ 0)``.
- **ETDRK4**, their five-stage scheme (5.19): ``A_{21} = \tfrac12\varphi_{1,2}``;
  ``A_{31} = \tfrac12\varphi_{1,3} - \varphi_{2,3}``, ``A_{32} = \varphi_{2,3}``;
  ``A_{41} = \varphi_{1,4} - 2\varphi_{2,4}``, ``A_{42} = A_{43} = \varphi_{2,4}``;
  ``A_{52} = A_{53} = \tfrac12\varphi_{2,5} - \varphi_{3,4} + \tfrac14\varphi_{2,4} - \tfrac12\varphi_{3,5}``,
  ``A_{54} = \tfrac14\varphi_{2,5} - A_{52}``, ``A_{51} = \tfrac12\varphi_{1,5} - 2A_{52} - A_{54}``;
  ``b = (\varphi_1 - 3\varphi_2 + 4\varphi_3,\ 0,\ 0,\ 4\varphi_3 - \varphi_2,\ 4\varphi_2 - 8\varphi_3)``;
  ``\hat b = (\varphi_1 - 3\varphi_2 + 4\varphi_3,\ 2\varphi_2 - 4\varphi_3,\ 2\varphi_2 - 4\varphi_3,\ 4\varphi_3 - \varphi_2,\ 0)``.

These keep their order on stiff (parabolic) problems. The classical fourth-order exponential schemes with four
stages (Cox & Matthews, Krogstad) can drop to order 2 or 3 under a stiff symbol; ETDRK4's fifth stage buys stiff
order 4. Measured (test/test_stepping.jl): a linear flow, surface diffusion from a relaxed state under
``\sigma = -q^4`` and the manufactured ellipse under wrong symbols all converge at orders 2, 3 and 4.

The last column is the large-step stability of a mode whose true rate ``\lambda`` the frozen symbol ``\sigma``
misstates (real rates; [Symbols, filter and resolution](@ref)). On pure transport (no symbol, ``\lambda = i\omega``)
ETDRK3 and ETDRK4 are stable up to ``h\omega = 1.73`` and ``2.83``, where the midpoint rule is only marginally
stable. A symbol that strongly overstates modes whose true rate is near zero or imaginary puts them near
``\lambda/\sigma = 0``, the edge of the range, where all three grow slowly at large steps, ETDRK3 and ETDRK4 faster
than ETDRK2.

Which to use: per evaluation, the higher orders win once the accuracy wanted is well below the step's
error at the stability or resolution limit. On curve shortening of a star to ``10^{-6}`` per step
(test/test_drivers.jl, `adaptive = true`) ETDRK2 takes 584 steps (1168 evaluations), ETDRK3 75 (225) and ETDRK4 12
(60). Where the step is set by the transport limit or by close approach, not by accuracy, ETDRK2 is cheapest.

Why exponential weights rather than an integrating factor: for a state at rest under a symbol (``\theta_t = 0``,
so ``R = -\sigma\hat\phi``) the exponential step returns ``e^{z}\hat\phi - h\varphi_1(z)\sigma\hat\phi = \hat\phi``,
whatever ``h``. An integrating-factor (Lawson) step does not, so a shape that only turns would drift. Lawson's
midpoint rule remains in the code as `ThetaL.Lawson2`, a reference for the tests.

## The error estimate

Each scheme's end state and its embedded solution of one order less (``\hat b``, from the same stages) differ by
``h \sum_i (b_i - \hat b_i)(z) \hat R^{(i)}``, known after the last stage, before the end evaluation; for ETDRK2,
``2h\varphi_2(z)(\hat R^{(2)} - \hat R^{(1)})``. `advance!(integ, t; errtol)` rejects the step there when the
estimate exceeds `errtol`, so a rejected step costs one evaluation less than a whole step. The estimate of the
last step is `integ.stats.error_estimate` (relative, the largest over the curves of ``\phi``, ``L`` and ``x_0``).
It is ``O(h^{q+1})`` for an embedded solution of order ``q`` once the small scales have relaxed, and lower in an
initial layer ([Limits](@ref)). `evolve` and `solve` control the step on it with `adaptive = true`: the next step is
``h \cdot \mathrm{clamp}(0.9\,(\mathrm{errtol}/\mathrm{err})^{1/(q+1)}, 0.2, 5)`` (``q`` = `ThetaL.error_order`:
1, 2, 3), a step over `errtol` is retried with the step so shrunk. `examples/step_control.jl` runs it, and the same
few lines by hand.

`errtol` bounds the estimate per step, not the error at the end. With ETDRK2 and ETDRK3 the final error comes out
below it (the estimate is that of the lower order, an overestimate). ETDRK4's nodes are only ``0, \tfrac12, 1``,
on which the third-order quadrature is unique, so its embedded solution can differ only in which ``\tfrac12``-stage
it uses: the estimate sees the stages' errors but not all of the quadrature's. Its final error is a few times
`errtol` (2.5 to 5 on the star above, at `errtol` from ``10^{-4}`` to ``10^{-8}``): set `errtol` lower by that
factor. (An order-2 embedded solution, which would see it, sizes the steps for second order and costs more
evaluations than ETDRK3.)

## The step of x₀

The point ``x_0`` (complex ``z``) moves on the rigid motion at it plus the drift of the deformation,
``z' = i\Omega(t)(z - x_c(t)) + V(t) + d(t)``. With ``\Theta(t) = \int\Omega`` the rotation since the start of the
step and ``\zeta = z - c_1`` (``c_1`` the start's center),

```math
\zeta(t) = e^{i\Theta(t)} \Big[\zeta_0 + \int_0^t e^{-i\Theta(s)} \big(g(s) + d(s)\big)\, ds\Big],
\qquad g = V + i\Omega(c_1 - x_c).
```

``\Theta`` at each stage and at the end comes from the same weights at ``z = 0`` as the mean of ``\phi``, so ``x_0``
turns exactly as the tangent angles do (a noisy ``\Omega`` near a circle only slides the points along it). The drift
turns with the curve, so ``e^{-i\Theta}d`` is integrated with those weights as it is. Under a constant rigid motion
``g`` is the same at every stage. ETDRK3 and ETDRK4 apply the scheme to ``\Theta`` and the
bracket (``\Theta' = \Omega``, ``w' = e^{-i\Theta}(g + d)``) with these weights; at the end the rigid part is also made
exact: its integrand is ``e^{-i\bar\Omega s} G(s)``, ``G = e^{-i(\Theta - \bar\Omega s)} g``, ``\bar\Omega = \Theta/h``,
constant under a constant rigid motion, so that part is integrated exactly,
``\int_0^h e^{-i\bar\Omega s}\, ds = h\,\varphi_1(-i\bar\Omega h)``, and the rest with the weights. The change is the
quadrature error of ``e^{-i\bar\Omega s}``, ``O(h^{p+1})``, so the order is kept. (The stages keep the plain weights:
their values must be the scheme's own, or the order conditions fail for a velocity that depends on where the curve
is.)

The schemes of order 2 or less (ETDRK2, ExpEuler) use a simpler step: the stages' rigid motions averaged with the
weights, ``z' = i\bar\Omega z + \bar a``, integrated exactly, plus the drift turned with the curve. It is second order
and kinder to an ill-conditioned rotation fit. A curve that starts round (the vortex wind-up from a disk) hardly
shows its rotation in ``U``, so the fitted ``\Omega`` changes fast from stage to stage; there the higher-order step
gives ETDRK2 three times the error (``1.6 \times 10^{-3}`` against ``5.0 \times 10^{-4}`` at ``\Delta t = 0.05``), and
ETDRK3 and ETDRK4 too are second order on that problem, while from an ellipse ETDRK4's error is below
``10^{-6}`` already at ``\Delta t = 0.02``. Either way rigid motion is exact at any step.

## Adding a scheme

A scheme is a type with one field, the spectral filter, and three methods (`src/stepping/schemes.jl`):

```julia
struct MyScheme <: ThetaL.OneStepScheme
    filter::SpectralFilter
end
MyScheme(; filter_order = 36, filter_cutoff = 0) =
    MyScheme(SpectralFilter(order = filter_order, cutoff = filter_cutoff))
ThetaL.stage_nodes(::MyScheme) = (0.0, 0.5)               # c₁ = 0, c₂, …
ThetaL.scheme_weights(::MyScheme, z::Float64) = (A, b, b̂)  # tuples: A[i][j] (j < i), b[i], b̂[i]
ThetaL.has_error_estimate(::MyScheme) = true               # if b̂ differs from b
ThetaL.error_order(::MyScheme) = 1                         # the order of b̂, for the step controller
```

The generic step (`src/stepping/step.jl`) does the rest: the stages, the velocity evaluations, the rigid motion,
the filter, the estimate, the rejection. Multistep schemes are not supported.
