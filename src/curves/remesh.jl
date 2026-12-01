# Adaptive meshing: the points of a curve spaced by a metric, s_α = (L/2π) m(α) with mean m = 1 (the state's
# `metric`; `nothing` is equal arclength). The step keeps the metric (the tangential velocity keeps s_α/L = m/2π,
# src/stepping/kinematics.jl); between steps the curve is resampled onto a new metric (`remesh`) that
# equidistributes a point density w(s): ∫ w ds is the same between any two neighbouring points. The density is the
# caller's, or from the curvature (`AdaptiveMesh`); `evolve`/`solve` remesh when the grid has drifted from it.
#
# The resampling is spectral, as `double_grid` is: the new points are found on the trigonometric interpolant in α
# (Newton on ∫ w ds), and φ, a velocity and fields are interpolated there. x₀ (at s = 0) and L do not change.
#
# Resolution: the new φ and m are the old functions composed with the map, and 1/w; where the points are sparse
# the map compresses them, and a density with fast changes (√(1 + ε²κ²) near an inflection point, where κ crosses
# 0 quickly, has branch points close to the real axis) needs more modes than the curve did. So the density is
# smoothed, by a Gaussian on log w (which makes it entire), as much as needed: `remesh` tries the cutoffs
# kc = N/6, N/12, …, N/192 and takes the first whose result is resolved to max(the old tail, tol/100)
# (`spectral_tail`, which counts the metric); none: equal arclength, if that is, or the curve as it was. (Weakening
# w to a power w^p instead keeps its branch points, and clusters far less for the same resolution.) With more
# points, after N doubles, the next remesh clusters more.

"""
    AdaptiveMesh(; strength = 1.0, max_ratio = 4.0, threshold = 1.5, monitor = nothing)

How `remesh`, `remesh!` and the `mesh` keyword of `evolve`/`solve` space the points of a curve: with a point
density w (per unit length; only its shape matters) equidistributed, so that the spacing is ∝ 1/w.

- The density: `monitor(X)` (a positive value at each grid point of the curve `X`), or by default
  w = √(1 + (strength · κ L/2π)²), the length of the curve in arclength and turning angle together: each spacing
  holds as much arclength as it turns tangent angle (in units of L/2π). Points cluster where the curve bends;
  a circle stays at equal arclength. `strength = 0` is equal arclength.
- Its range is compressed (w ↦ w^p) to at most `max_ratio` between the densest and sparsest points: the symbol is
  frozen at the finest spacing, so this bounds how much it overstates the stiffness elsewhere. It is then smoothed
  as much as N needs (`remesh`).
- `threshold`: `evolve`/`solve` remesh a curve when its spacing has drifted from the target by more than this
  factor (`mesh_mismatch`), checked after every step.
"""
struct AdaptiveMesh
    strength::Float64
    max_ratio::Float64
    threshold::Float64
    monitor::Any
end
function AdaptiveMesh(; strength::Real=1.0, max_ratio::Real=4.0, threshold::Real=1.5, monitor=nothing)
    strength >= 0 || throw(ArgumentError("strength = $strength: must be non-negative"))
    max_ratio >= 1 || throw(ArgumentError("max_ratio = $max_ratio: must be at least 1"))
    threshold > 1 || throw(ArgumentError("threshold = $threshold: must be greater than 1"))
    AdaptiveMesh(Float64(strength), Float64(max_ratio), Float64(threshold), monitor)
end

"""
    mesh_density(mesh::AdaptiveMesh, X) -> Vector{Float64}

The point density `mesh` asks for at the grid points of `X` (compressed to `max_ratio`, before any smoothing),
scaled to mean 1 in arclength (∫ w ds = L). A grid that follows it has spacing ∝ 1/w: `mesh_mismatch(X, w)` is
then 1.
"""
Base.@nospecializeinfer function mesh_density(mesh::AdaptiveMesh, X::ThetaLState)
    N = length(X.φ)
    raw = if mesh.monitor === nothing
        κ = curvature(X); ε = mesh.strength * X.L / 2π
        for j in 1:N
            κ[j] = sqrt(1 + (ε * κ[j])^2)
        end
        κ
    else
        v = mesh.monitor(X)
        length(v) == N || throw(DimensionMismatch("the monitor gave $(length(v)) values for $N points"))
        Vector{Float64}(v)
    end
    all(v -> isfinite(v) && v > 0, raw) || throw(ArgumentError("the point density must be positive and finite"))
    lw = Vector{Float64}(undef, N)
    for j in 1:N
        lw[j] = log(raw[j])
    end
    lo, hi = extrema(lw); r = hi - lo; rmax = log(mesh.max_ratio)
    p = r > rmax ? rmax / r : 1.0                          # w ↦ w^p: the range down to max_ratio
    w = Vector{Float64}(undef, N); s = 0.0
    for j in 1:N
        w[j] = exp(p * (lw[j] - hi)); s += w[j] * _mj(X, j)
    end
    s /= N
    for j in 1:N
        w[j] /= s
    end
    w
end

"""
    mesh_mismatch(X, w) -> Float64

How far the spacing of the points of `X` is from equidistributing the density `w` (at its grid points): the ratio of
the largest to the smallest of s_α w. 1 when the grid follows w exactly; `evolve`/`solve` remesh above the
`AdaptiveMesh`'s `threshold` (measured against the density as smoothed at the curve's last remesh).
"""
function mesh_mismatch(X::ThetaLState, w::AbstractVector{<:Real})
    lo = Inf; hi = 0.0
    for j in eachindex(w)
        q = _mj(X, j) * w[j]; lo = min(lo, q); hi = max(hi, q)
    end
    hi / lo
end

"""
    remesh(X, target; tol = 1e-6) -> ThetaLState

The same curve on N points spaced by `target`: an `AdaptiveMesh`, a point density (a positive vector at the grid
points of `X`, or a function `X -> density`), or `nothing` for equal arclength. The new points equidistribute the
density (s_α ∝ 1/w; the result's `metric`), found spectrally on the curve; L and x₀ are kept.

The new φ and metric must be resolved on the N points, so the density is smoothed (a Gaussian on log w, cutoff
kc = N/6, then N/12, … N/192) until the result's `spectral_tail` is at most max(that of `X`, tol/100); if none is,
equal arclength, or `X` itself. A curve on more points (`double_grid`) carries more clustering.
"""
remesh(X::ThetaLState, target; tol::Real=1e-6) = _remesh_resolved(X, _target_density(target, X), Float64(tol))[1]

const _SMOOTHING_LEVELS = 6                                # kc = N/6 · 2^{−level}, level 0 … 5; 6: equal arclength

# the density w smoothed at `level`: a Gaussian e^{−(k/kc)²} on log w, kc = N/(6·2^level) (constant past the last)
function _smoothed_density(w::Vector{Float64}, level::Int)
    N = length(w)
    level >= _SMOOTHING_LEVELS && return ones(N)
    lw = Vector{Float64}(undef, N)
    for j in 1:N
        lw[j] = log(w[j])
    end
    h = _rfft(lw); kc = N / (6 * 2.0^level)
    for j in eachindex(h)
        h[j] *= exp(-((j - 1) / kc)^2)
    end
    lw = _irfft(h, N)
    for j in 1:N
        lw[j] = exp(lw[j])
    end
    lw
end

# the remesh to the least smoothed density that stays resolved (above); returns the state, the old α of its points
# (`nothing` if the curve is kept as it was) and the smoothing level taken (−1: kept)
function _remesh_resolved(X::ThetaLState, w::Vector{Float64}, tol::Float64)
    X.metric === nothing && all(==(w[1]), w) && return X, nothing, 0             # (equal arclength already)
    bound = max(spectral_tail(X), tol / 100)
    for level in 0:_SMOOTHING_LEVELS
        level == _SMOOTHING_LEVELS && X.metric === nothing && return X, nothing, level   # (equal arclength already)
        Y, a = _remesh(X, _smoothed_density(w, level))
        spectral_tail(Y) <= bound && return Y, a, level
    end
    X, nothing, -1
end

Base.@nospecializeinfer function _target_density(@nospecialize(target), X::ThetaLState)
    target === nothing && return ones(length(X.φ))
    target isa AdaptiveMesh && return mesh_density(target, X)
    w = target isa AbstractVector ? target : target(X)
    w isa AbstractVector{<:Real} && length(w) == length(X.φ) ||
        throw(ArgumentError("the point density must be one positive number per grid point"))
    all(v -> isfinite(v) && v > 0, w) || throw(ArgumentError("the point density must be positive and finite"))
    Vector{Float64}(w)
end

# The remeshed state and the α of its points on the old grid (to interpolate what lives on the curve there)
function _remesh(X::ThetaLState, w::Vector{Float64})
    N = length(X.φ)
    uniform = all(==(w[1]), w)                             # equal arclength: the metric comes back as `nothing`
    g = Vector{Float64}(undef, N)                          # w s_α (up to L/2π): ∫ w ds = (L/2π) ∫ g dα
    for j in 1:N
        g[j] = w[j] * _mj(X, j)
    end
    ḡ = sum(g) / N
    f = Vector{Float64}(undef, N)
    for j in 1:N
        f[j] = g[j] - ḡ
    end
    P = _intα(f)                                           # G(α) = ḡ α + P(α), increasing; the new α_j at G = ḡ α_j
    a = _invert_map(_rfft(P), _rfft(g), P, ḡ, N)
    vals = _series_at_points([_phihat(X), _rfft(w)], a, N)
    φ = Vector{Float64}(undef, N); m = Vector{Float64}(undef, N); msum = 0.0
    for j in 1:N
        φ[j] = a[j] + vals[1][j] - _α(j, N)                # θ(a) − α_j
        m[j] = ḡ / vals[2][j]; msum += m[j]                # s_α′ = s_α dα/dα′ = (L/2π) ḡ/w
    end
    for j in 1:N
        m[j] *= N / msum                                   # (mean 1 exactly; it is analytically)
    end
    ThetaLState(φ, X.L, X.x0, uniform ? nothing : m, _StateCache()), a
end

# the α at which G(α) = ḡ α + P(α) takes the values ḡ α_j: Newton from the linear inverse of G on the grid, kept in
# its bracket (G′ = g > 0), on the series of P and g (half spectra Ph, gh)
function _invert_map(Ph::Vector{ComplexF64}, gh::Vector{ComplexF64}, P::Vector{Float64}, ḡ::Float64, N::Int)
    G = Vector{Float64}(undef, N + 1)
    for j in 1:N
        G[j] = ḡ * _α(j, N) + P[j]
    end
    G[N+1] = 2π * ḡ
    a = zeros(N); H = [Ph, gh]
    Threads.@threads for j in 2:N
        y = ḡ * _α(j, N); i = clamp(searchsortedlast(G, y), 1, N)
        lo = _α(i, N); hi = i == N ? 2π : _α(i + 1, N)
        x = lo + (y - G[i]) / (G[i+1] - G[i]) * (hi - lo); v = zeros(2)
        for _ in 1:50
            _series_at!(v, H, x, N)
            F = ḡ * x + v[1] - y
            F > 0 ? (hi = x) : (lo = x)
            xn = x - F / v[2]
            (lo < xn < hi) || (xn = (lo + hi) / 2)
            done = abs(xn - x) < 1e-15 * 2π
            x = xn
            done && break
        end
        a[j] = x
    end
    a
end

# the trigonometric interpolants of real grid functions (half spectra H, unnormalized as rfft; the Nyquist mode a
# cosine) at the point x, into v: one pass over the modes for all of them, e^{ikx} by recurrence
function _series_at!(v::Vector{Float64}, H::Vector{Vector{ComplexF64}}, x::Float64, N::Int)
    fill!(v, 0.0); e = cis(x); p = complex(1.0); n = N ÷ 2 + 1
    for j in 1:n
        k = j - 1; wk = k == 0 || (iseven(N) && k == N ÷ 2) ? 1.0 : 2.0
        for s in eachindex(H)
            v[s] += wk * real(H[s][j] * p)
        end
        p *= e
        j % 64 == 0 && (p = cis(j * x))                    # (the recurrence restarted now and then: no drift)
    end
    for s in eachindex(v)
        v[s] /= N
    end
    v
end

# the same at each of the points a: one vector per function
function _series_at_points(H::Vector{Vector{ComplexF64}}, a::Vector{Float64}, N::Int)
    out = [Vector{Float64}(undef, length(a)) for _ in H]
    Threads.@threads for j in eachindex(a)
        v = _series_at!(zeros(length(H)), H, a[j], N)
        for s in eachindex(H)
            out[s][j] = v[s]
        end
    end
    out
end

# a function on the curve (values at the old grid) at the remeshed points (their old α in a)
_resample_at(f::Vector{Float64}, a::Vector{Float64}) = _series_at_points([_rfft(f)], a, length(f))[1]
