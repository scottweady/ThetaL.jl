# Geometry and conservation utilities for callers: distances between and within curves (the close-approach monitor),
# integrals along a curve, the parallel curve, and the projection of a normal velocity that removes area change.

"""
    min_distance(states; within = true) -> Float64

The smallest distance between grid points of different curves, and, with `within`, between points of one curve
that are more than a quarter of its length apart along it (a neck; measured in arclength on a remeshed curve). The small-scale decomposition fails where this
becomes comparable to the grid spacing; use it to stop, refine or shorten the step. O(N²) per pair of curves.
"""
function min_distance(states::AbstractVector{ThetaLState}; within::Bool=true)
    pts = [curve_points(X) for X in states]
    d = Inf
    for a in eachindex(pts), b in a+1:length(pts), x in pts[a], y in pts[b]
        d = min(d, hypot(x[1] - y[1], x[2] - y[2]))
    end
    if within
        for (X, p) in zip(states, pts)
            N = length(p)
            if X.metric === nothing
                for i in 1:N, j in i+1:N
                    min(j - i, N - (j - i)) > N ÷ 4 || continue
                    d = min(d, hypot(p[i][1] - p[j][1], p[i][2] - p[j][2]))
                end
            else                                     # (points not equispaced: apart in arclength)
                s = _grid_arclength(X); L = X.L
                for i in 1:N, j in i+1:N
                    min(s[j] - s[i], L - (s[j] - s[i])) > L / 4 || continue
                    d = min(d, hypot(p[i][1] - p[j][1], p[i][2] - p[j][2]))
                end
            end
        end
    end
    d
end

"""
    curve_integral(X, f) -> ∫ f ds

The integral along the curve `X` of `f` given at its grid points (the trapezoidal rule in α with the weights
`arclength_weights(X)`, spectrally accurate for smooth periodic `f`).
"""
function curve_integral(X::ThetaLState, f::AbstractVector)
    length(f) == length(X.φ) || throw(DimensionMismatch("$(length(f)) values for $(length(X.φ)) points"))
    X.metric === nothing && return sum(f) * X.L / length(f)
    s = 0.0
    for j in eachindex(f)
        s += f[j] * X.metric[j]
    end
    s * X.L / length(f)
end

"""
    offset_curve(X, δ) -> ThetaLState

The parallel curve at distance `δ` along the outward normal (δ < 0: inward), on the same number of points: the
points x(α) + δ n(α), put back at equal arclength (its length is L + 2πδ, its area A + δL + πδ²). Valid while
δ > −1/max κ (the parallel curve of a convex part stays smooth only so far inward). On a remeshed curve (a metric)
the points x(α) + δ n(α) are kept as they are: the same tangent angles, the metric (L m + 2πδ θ_α)/(L + 2πδ).
"""
function offset_curve(X::ThetaLState, δ::Real)
    X.L + 2π * δ > 0 || throw(ArgumentError("offset $δ leaves no curve (length $(X.L + 2π * δ))"))
    X.metric === nothing || return _offset_with_metric(X, Float64(δ))
    z = curve_function(X); φ = _trig_interpolant(X.φ)
    parallel(α) = (θ = α + φ(α); z(α) + δ * Vec2(sin(θ), -cos(θ)))
    from_curve(parallel, length(X.φ))
end

# the parallel curve on the same α: s_α′ = s_α + δ θ_α, θ and so φ unchanged, x₀ moved by δ n(0)
function _offset_with_metric(X::ThetaLState, δ::Float64)
    N = length(X.φ); θα = _theta_alpha(X); L′ = X.L + 2π * δ; m = Vector{Float64}(undef, N)
    for j in 1:N
        m[j] = (X.L * X.metric[j] + 2π * δ * θα[j]) / L′
    end
    all(>(0), m) || throw(ArgumentError("offset $δ: the parallel curve has a cusp (δ < −1/κ somewhere)"))
    sn, cs = sincos(X.φ[1])
    ThetaLState(copy(X.φ), L′, X.x0 + δ * Vec2(sn, -cs); metric=m)
end

"""
    remove_area_rate(states, U; per_curve = true) -> U′

The normal velocities with the part that changes area taken out: ∫ U′ ds = 0 on every curve (`per_curve = true`), or
one constant subtracted from all curves so that only the total area is kept, Σᵢ ∫ U′ᵢ ds = 0 (`per_curve = false`,
e.g. Ostwald ripening, where area moves between particles). Area then drifts only at the time error of the step.
"""
function remove_area_rate(states::AbstractVector{ThetaLState}, U::AbstractVector; per_curve::Bool=true)
    means = [X.metric === nothing ? sum(u) / length(u) : curve_integral(X, u) / X.L   # ∫ U ds / L on each curve
             for (X, u) in zip(states, U)]
    if per_curve
        return [Vector{Float64}(u) .- m for (u, m) in zip(U, means)]
    end
    shift = sum(X.L * m for (X, m) in zip(states, means)) / sum(X.L for X in states)
    [Vector{Float64}(u) .- shift for u in U]
end
