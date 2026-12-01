# ThetaL.jl

Boundary evolution of closed plane curves in θ–L variables (Hou, Lowengrub & Shelley 1994). N curves move with
outward normal velocities that may depend on all of them,

    (U₁, …, U_N) = F(X₁, …, X_N; t),

which the caller computes; ThetaL keeps the curves at equal arclength, treats the stiff small scales exactly with
an exponential integrator (from a symbol the caller gives), and integrates the rigid part of each curve's motion
exactly, so a curve that translates and turns without deforming does so exactly at any time step. ThetaL knows
nothing of the physics behind F: in the examples it is curve shortening, surface diffusion, a flow field, or a
mean field coupling many particles.

A curve is held as its tangent angle θ(α) and length L, α ∈ [0, 2π) an equal-arclength parameter, sampled at N
equispaced α (`ThetaLState`: φ = θ − α, L, and the point x₀ at α = 0). Conventions (outward normal
n = (sin θ, −cos θ), κ = θ_s > 0 on convex parts) and the equations are in the module docstring, `?ThetaL`. With
adaptive meshing the points are spaced by a metric instead of at equal arclength, clustered where the curve bends
(below).

Documentation: https://scottweady.github.io/ThetaL.jl/ (getting started, the method, examples, the API reference
and a code map). To build it locally: `julia --project=docs -e 'using Pkg; Pkg.instantiate()'` once, then
`julia --project=docs docs/make.jl`, and open `docs/build/index.html`.

## One call

```julia
using ThetaL, DotPlots

# curve shortening of a five-lobed star: U = −κ, whose stiff part is the growth rate σ = −q² at wavenumber q
X = ξ -> (1 + 0.3cos(5ξ)) .* (cos(ξ), sin(ξ))
sol = evolve(X, (X, t) -> -curvature(X), (0, 0.1); dt = 1e-3, symbol = q -> -q^2, saveat = 0.02)

sol.t                                # 0, 0.02, …, 0.1 (landed on exactly)
area(sol(0.1))                       # ≈ A₀ − 2π·0.1
save_curves("star.csv", sol)         # t, curve id, x, y for every saved curve
dotplot(sol)                         # the saved curves in the terminal, colored by time (DotPlots)
```

`evolve(curve, U, tspan; dt, symbol, saveat, tol, Nmax, scheme, rigid, callback, coarsen, mesh, verbose, adaptive,
errtol, dtmin, dtmax)`: `curve` is a parametrization `ξ -> (x, y)`, a `ThetaLState`, or a vector of them; `U(X, t)` (or
`U(Xs, t)` for several) returns the normal velocity at the grid points; `dt` is a number or `dt(X, t)`, or with
`adaptive = true` the step is chosen from the scheme's embedded error estimate, kept below `errtol` (default 1e-5;
`dt` then the first step, or a bound if a function; `dtmin`, `dtmax`); N is chosen to `tol`, doubled when needed
and, with `coarsen = true`, halved when the curve has become smooth; `mesh = AdaptiveMesh()` clusters the points
where the curve bends (below); `callback(integ)` runs after each step;
`verbose = true` prints the time, steps, last Δt, N and evaluations at each saved time (`progress_line(integ)` gives
that line when you drive the integrator yourself).
With [DotPlots](https://github.com/scottweady/DotPlots.jl) loaded, `dotplot(sol)` draws an `Evolution` (one frame
per saved time; `animate = true` plays them) and `dotplot(X)` a curve or a vector of curves (a package extension,
ext/ThetaLDotPlotsExt.jl).

## The problem, the integrator, the velocity protocol

```julia
function velocity(Xs, ev; warm)                      # all curves at once
    U = [κbar(Xs) .- curvature(X) for X in Xs]
    (; U, ctx = something_to_warm_start_the_next_call)   # or just return U
end
prob  = CurveProblem(Xs, velocity; symbol = q -> -q^2, rigid = :full, tags = [:a, :b])
integ = init(prob, ETDRK2())                          # evaluates the velocity at t0 (ev.kind == :init)
status = advance!(integ, 0.1; errtol = 1e-6)          # one step to t = 0.1 exactly: :success or :rejected
step!(integ, 0.01)                                    # one step of 0.01
sol = solve(prob, ETDRK2(); tspan = (0, 1), dt = 0.01, saveat = 0.1)   # or the driver
sol = solve(prob; tspan = (0, 1), adaptive = true, errtol = 1e-5)      # the step from the error estimate
```

- **`velocity(Xs, ev::Evaluation; warm)`** returns one vector per curve (the normal velocity at its grid
  points), or a named tuple `(; U, ctx)`; `ctx` comes back as `warm` at the next evaluation (a warm start). `ev`
  says what the evaluation is for: `t` (exact), `kind` (`:init`, `:stage`, `:end`; do expensive extras only at
  `:end`), `stage`, `c`, `h`, `attempt`, the curves' `ids` and `tags`, `topology` (bumped by every edit), and `base`
  (the states at the start of the step). Throw `StepFailure(reason)` to reject the step.
- **`symbol`** is the growth rate σ of a small-scale mode, θ_t ≈ σφ̂, as a function of the wavenumber along the
  curve q = 2π|k|/L: `q -> -q^2` (U = −κ), `q -> -S / 2 * q^3` (Hele-Shaw with surface tension S, scaled as in
  HLS 1994), `q -> -q^4` (U = κ_ss); or `(q, X) -> σ` when it depends on the curve X (anisotropy). σ < 0 damps;
  it is frozen per curve at the start of each step, and a positive σ gives a warning.
- **`rigid`**: the rigid motion (`:full`, `:translation`) taken out of U and integrated exactly; `:none` for the
  plain Hou–Lowengrub–Shelley step. It is fitted to U (near a circle, where U hardly shows a rotation, a noisy Ω
  only slides the points along the curve), or to U n + W τ when the problem transports fields and the velocity gives
  W (the points then follow the material).
- **The integrator** (`ThetaLIntegrator`): `integ.t`, `integ.states`, `integ.U`, `integ.ctx`, `integ.ids`,
  `integ.tags`, `integ.rigid` (each curve's `RigidMotion` over the last step), `integ.stats` (steps, evaluations,
  rejections, `error_estimate`, `last_rejection`). Read them; change them only through the functions below.
  `integ.scheme`, `prob.velocity` and `prob.symbol` may be replaced between steps.
- **Edits**: `double_grid!(integ, i)`, `halve_grid!(integ, i)` (N changed, U kept), `remesh!(integ, i, target)`
  (the points respaced, U interpolated), `set_curve!`, `add_curve!`
  (returns the new id), `remove_curve!`, `offset_curve!`, `curve_index(integ, id)`. Since F couples the curves,
  every other edit invalidates all velocities; the next `advance!` evaluates them first.
- **Rejection**: `advance!` returns `:rejected` and leaves the integrator exactly as it was when the velocity
  throws `StepFailure`, a stage has a non-positive length, the embedded error estimate exceeds `errtol` (checked
  before the end evaluation), or `prob.validate(states)` is false. A retry gets `ev.attempt = 2` and the committed
  context.
- **Restart**: `cp = checkpoint(integ)` is plain data (versioned; arrays, the ids and tags, the resolved filter);
  `init(prob, scheme; from = cp)` continues the run identically.
- **Stateless level**: `thetaL_step(scheme, prob, states, U, t, t_end; warm, …) -> StepResult`.
- **State carried with the curves**: `CurveProblem(…; bulk = BulkState(y0; symbol), fields = (; c =
  CurveField(c0; transport, symbol)))`. The velocity sees `ev.bulk` and `ev.fields.c` at each stage and returns
  `(; U, W, rates = (; c = …), ydot)`; the step advances y and c with the scheme (their stiff parts exactly, by
  their own symbols), rolls them back on rejection, carries the fields through the edits and checkpoints both.
  A field's `transport` along the curve (W the material tangential velocity, T the frame's): `:density`
  (c_t ∋ −((W − T)c)_s − c L_t/L, ∫c ds kept), `:material` (−(W − T)c_s) or `:none`. `integ.bulk`,
  `integ.fields.c`; `sol.bulk`, `sol.fields` from `solve`.

## Adaptive meshing

```julia
sol = evolve(X, U, tspan; dt, symbol, mesh = AdaptiveMesh())     # clustered where the curve bends
Y = remesh(X, AdaptiveMesh(max_ratio = 8))                        # by hand: the same curve, respaced
ds = arclength_weights(Y)                                        # ∫ f ds ≈ Σ f .* ds (L/N each at equal arclength)
```

The points may be spaced by a metric m(α) of mean 1, s_α = (L/2π) m (the state's `metric`; `nothing` is equal
arclength). The step keeps it (T_α = L_t m/2π − U θ_α); between steps `remesh` resamples the curve, spectrally, onto
a metric that equidistributes a point density w: by default (`AdaptiveMesh`) w = √(1 + (strength·κL/2π)²), each
spacing holding as much arclength as turning, compressed to at most `max_ratio` between densest and sparsest; or
`monitor = X -> w`, or a vector. The density is smoothed just enough for the remeshed curve to stay resolved
(`spectral_tail` counts the metric). `evolve`/`solve` with `mesh` remesh at the start (a parametrized curve then
starts on the fewest points that resolve it remeshed) and whenever the spacing drifts by more than `threshold`.

- **The velocity must use `arclength_weights(X)`** for quadrature (and `minimum(arclength_weights(X))` for a
  spacing-limited Δt), not `perimeter(X)/length(X)`: those are equal only at equal arclength.
- **Fewer points, larger time error.** An 8:1 ellipse under curve shortening runs on 256 points instead of 2048
  (ratio 8), but the symbol is frozen at the finest spacing and overstates the stiffness where the points are
  sparse: at the same Δt its area error is about 100× larger (still second order; test/test_mesh.jl). Worth it
  when the velocity is costly in N (a dense solve); use `adaptive = true`, or a moderate `max_ratio` (default 4).
- On a uniform state everything computes exactly as without the feature.

## Schemes

| Scheme | Order | Evaluations per step | Error estimate | With no symbol |
|:--|:--|:--|:--|:--|
| `ETDRK2()` (default) | 2 | 2 (midpoint, end) | embedded exponential Euler, before the end evaluation | explicit midpoint |
| `ETDRK3()` | 3 | 3 (c = 1/3, 2/3, end) | embedded order 2, before the end evaluation | Heun's third-order method |
| `ETDRK4()` | 4 | 5 (c = 1/2, 1/2, 1, 1/2, end) | embedded order 3, before the end evaluation | a five-stage RK of order 4 |
| `ExpEuler()` | 1 | 1 (end) | none | explicit Euler |

ETDRK3 and ETDRK4 are Hochbruck & Ostermann's schemes that keep their order under a stiff symbol (the four-stage
exponential RK4 of Cox & Matthews or Krogstad may not). Per evaluation they win once the accuracy wanted is well below
the error at the stability limit: curve shortening of a star to 10⁻⁶ per step takes 1168 evaluations with ETDRK2, 225
with ETDRK3 and 60 with ETDRK4. `errtol` bounds the estimate per step; ETDRK2 and ETDRK3 end below it, ETDRK4 a few
times above (its embedded solution shares its nodes 0, ½, 1, so the estimate misses part of the quadrature error).

All take `filter_order = 36` and `filter_cutoff` (`0`: N/2; an integer; `:auto`: from `noise_cutoff` after the
first evaluation). The end evaluation is the next step's first stage. Per curve and mode the step is

    stage i:  φ̂⁽ⁱ⁾ = e^{cᵢz} φ̂ + h Σⱼ Aᵢⱼ(z) Rⱼ,   end:  φ̂ₙ₊₁ = e^{z} φ̂ + h Σᵢ bᵢ(z) Rᵢ,   z = σh,

with R = θ_t − σφ̂ explicit, L by the same weights at z = 0, and x₀ on the rigid motion (exact when it is constant):
averaged over the stages for ETDRK2 and ExpEuler, of the scheme's order for ETDRK3 and ETDRK4. On a curve that starts
round the fitted rotation is ill-conditioned and costs the higher orders their order (the vortex wind-up from a disk:
second order for all three). Rigid motion is exact for every scheme; the exponential weights keep a state at rest fixed under a
symbol.

## Limits

- **Close approach.** The stiff part of F is assumed local to each curve and diagonal in k. Where two curves, or two
  parts of one, come within a gap d, the coupling is stiff at k ~ L/d in a way no symbol expresses, and the step
  needs Δt ≲ d·(scale). `min_distance(states)` monitors it.
- **Smoothness of F.** θ_t contains U_α by spectral differentiation: U must be smooth to `tol` at the grid points.
  A velocity interpolated from a finite element trace or a grid flux jump is not; fit it first.
- **Tangential transport.** After the rigid part is taken out, the tangential velocity of the deformation moves the
  points along the curve explicitly: Δt ≲ s_α/(k_max |T|). A first-order symbol damps it; steps beyond it are
  unstable (test/test_stepping.jl, the manufactured ellipse).
- **Frozen symbols** must bound the true stiffness (anisotropy: the maximum of γ + γ″ on the curve). With ETDRK2 a
  symbol may overstate the true rate but must not understate it by more than a third (0 ≤ σ_true/σ ≤ 3/2; ETDRK3
  1.62, ETDRK4 2);
  `check_symbol(problem)` measures the rates of the velocity and reports the step limit a weaker symbol leaves.
- **Non-uniform grid.** On a remeshed curve the stiffness varies along it (mode k has wavenumber k/s_α); the symbol
  at the finest spacing keeps the step stable but costs accuracy where the points are sparse (Adaptive meshing).
- **Initial layer.** From a shape far from equilibrium under a stiff symbol (surface diffusion, σ = −q⁴), the first steps
  are first order in Δt: the small scales decay within a step and drive L_t, which the explicit update of L follows
  only for Δt ≪ 1/|σ|. Second order once relaxed (test/test_stepping.jl); `adaptive = true` in `evolve`/`solve`
  lets the error estimate pick small steps there (`examples/step_control.jl`).

## Utilities

`min_distance(states)`, `curve_integral(X, f)`, `offset_curve(X, δ)` (the parallel curve), `remove_area_rate(states,
U; per_curve)` (per curve, or one constant for all: only the total area kept), `frame_velocity(X, U)` (the velocity
of the tracked points, for a mesh that follows them), `rigid_part(X, U; W)`, `noise_cutoff`, `spectral_tail`,
`double_grid`/`halve_grid`, `remesh`, `arclength_weights`, `measure_symbol(problem)` (the small-scale rates of the velocity, measured by perturbing
each mode) and `check_symbol(problem; dt)` (whether the symbol bounds them); geometry of a state: `curve_points`,
`curve_function`, `tangent_angles`, `curvature`, `arclength_derivative`, `area`, `centroid`, `perimeter`, `curve_moments`, `velocity_components`, `velocity_vectors`.

## Examples

`examples/` has its own environment: ThetaL by path, and [DotPlots](https://github.com/scottweady/DotPlots.jl)
from its repository, to draw the curves in the terminal (played in place, then overlaid):

| Example | Shows |
|:--|:--|
| `mean_curvature_flow.jl` | `evolve`, a star under U = −κ, `q -> -q^2`, Δt ∝ 1/κ² |
| `surface_diffusion.jl` | a flower relaxing under U = κ_ss (`arclength_derivative`), `q -> -q^4` |
| `rigid_rotation.jl` | a star turning about a point outside it, ten steps a turn, keeping its shape |
| `vortex_windup.jl` | a disk wound into a spiral by a vortex; N doubles as the curve sharpens |
| `coarsening.jl` | a coupled mean field, `init`/`advance!` by hand, particles removed as they vanish |
| `step_control.jl` | step size from the embedded estimate: `evolve(…; adaptive = true, errtol)`, and by hand (`advance!(…; errtol)`, `stats.error_estimate`) |
| `anisotropy.jl` | a curve-dependent symbol `(q, X) -> σ`, `solve` on a `CurveProblem` |
| `hele_shaw.jl` | an expanding bubble growing fingers: U from a boundary integral solve, `q -> -S * q^3`, N doubling, points clustered at the tips (`mesh = AdaptiveMesh()`, `arclength_weights`) |
| `vesicles.jl` | Willmore flow of membranes with area and length held: a pressure and a tension per curve, `q -> -q^4` |
| `hele_shaw_bubbles.jl` | three bubbles screening each other: one coupled velocity for all, Δt from `integ.U`, stopped at close approach |

```bash
julia --project=examples examples/coarsening.jl
```

## Extending

- **A scheme**: a struct `<: OneStepScheme` with one field `filter::SpectralFilter`, a keyword constructor, and
  methods `stage_nodes(scheme)` (the cᵢ, c₁ = 0), `scheme_weights(scheme, z) -> (A, b, b̂)` (tuples of the weights at
  z = σh) and optionally `has_error_estimate(scheme) = true` and `error_order(scheme)` (the order of b̂, for the step
  controller) (src/stepping/schemes.jl). The generic step does the rest.

## Layout

| Path | |
|:--|:--|
| `src/ThetaL.jl` | module docstring (equations, conventions, code map), exports, includes, the PrecompileTools workload |
| `src/grid/` | `fourier.jl` (periodic grid functions: wavenumbers, spectral derivative and antiderivative, `double_grid`, `halve_grid`, a trigonometric interpolant), `work.jl` (their work arrays: in-place FFT plans and scratch vectors per N, kept per task) |
| `src/curves/` | `state.jl` (the state and its geometry), `construct.jl` (`from_curve`, `from_arclength_samples`), `measures.jl` (utilities for callers), `remesh.jl` (adaptive meshing: `remesh`, `AdaptiveMesh`) |
| `src/stepping/` | `symbols.jl` (the rates σ(q) of a curve), `filter.jl` (`SpectralFilter`, `noise_cutoff`), `kinematics.jl` (`thetaL_rhs`, `rigid_part`, `frame_velocity`), `schemes.jl` (`ETDRK2`, `ExpEuler`, their weights), `carried.jl` (the step's part for carried state: transport, combination), `step.jl` (the generic step, `thetaL_step`) |
| `src/problem/` | `evaluation.jl` (`Evaluation`, `StepFailure`, reading the velocity's result), `problem.jl` (`CurveProblem`), `carried.jl` (`CurveField`, `BulkState`: state carried with the curves) |
| `src/integrator/` | `integrator.jl` (`ThetaLIntegrator`, `init`, `advance!`, `step!`), `edits.jl`, `checkpoint.jl` |
| `src/drivers/` | `evolve.jl` (`evolve`, `solve`, `Evolution`, `save_curves`) |
| `ext/ThetaLDotPlotsExt.jl` | `dotplot` of a curve, of curves and of an `Evolution`, loaded with DotPlots (a weak dependency) |
| `examples/` | the examples above, and their environment |
| `test/` | `test_curves.jl`, `test_stepping.jl` (kinematics and schemes), `test_integrator.jl`, `test_drivers.jl`, `test_carried.jl` (state carried with the curves), `test_mesh.jl` (adaptive meshing); `common/` (shared helpers) |
| `docs/` | the documentation: `make.jl`, `src/` (pages, assets), `figures/` (`make_data.jl`, `plot_figures.py`, the data), `codemap.jl` (the code map) |

Compile time: the kernels are loops on `Vector{Float64}`/`Vector{ComplexF64}` (no fused broadcasts or
comprehensions, each of which compiles on first use), and the functions a caller passes in are left unspecialized
(`@nospecialize`), so one compiled step per scheme serves every curve, velocity and symbol.

## Tests

From this directory (one file: `test_args=["integrator"]`):

```bash
julia -t 8 --project -e 'using Pkg; Pkg.test()'
```

Dependencies: FFTW, StaticArrays, PrecompileTools, and the standard library LinearAlgebra. Not registered: use it by
path, `Pkg.develop(path = "path/to/ThetaL")`.
