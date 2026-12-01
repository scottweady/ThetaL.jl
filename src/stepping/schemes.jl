# One-step schemes. A scheme is a value carrying its settings (the spectral filter) and defining its weights; the
# generic step (src/stepping/step.jl) does everything else. Per curve and Fourier mode, with z = σh,
#
#   stage i:  φ̂⁽ⁱ⁾ = e^{cᵢ z} φ̂ + h Σⱼ Aᵢⱼ(z) Rⱼ          end:  φ̂ₙ₊₁ = e^{z} φ̂ + h Σᵢ bᵢ(z) Rᵢ
#
# with Rⱼ = θ_t − σφ̂ at stage j (the explicit remainder). L uses the same weights at z = 0, and x₀ the rigid motion
# averaged with them (exact when the motion is constant over the step). An embedded b̂ gives an error estimate.
#
# To add a scheme: a struct with one field `filter::SpectralFilter`, a keyword constructor, and methods for
# `stage_nodes`, `scheme_weights` and (optionally) `has_error_estimate` and `error_order`. Nothing else changes.
#
# The weights are those of Hochbruck & Ostermann (2005, SIAM J. Numer. Anal. 43, 1069), whose schemes keep their
# order on stiff (parabolic) problems: ETDRK2 (c₂ = 1/2), ETDRK3 (their three-stage scheme, c = 0, 1/3, 2/3) and
# ETDRK4 (their five-stage scheme). The classical exponential RK4 of Cox & Matthews, and Krogstad's, use four stages
# but can drop to order 2 or 3 under a stiff symbol; the fifth stage buys stiff order 4. Each has an embedded solution
# of one order less from the same stages, so the estimate is ready before the end evaluation.

"""Supertype of the one-step schemes of `thetaL_step` (`ETDRK2`, `ETDRK3`, `ETDRK4`, `ExpEuler`)."""
abstract type OneStepScheme end

"""
    ETDRK2(; filter_order = 36, filter_cutoff = 0)

Exponential Runge–Kutta of order 2 (Hochbruck & Ostermann 2005, c₂ = 1/2), the default: two velocity evaluations
per step (the one at the end is the next step's first stage). Embedded exponential Euler: an error estimate
available after the midpoint stage, before the end evaluation. Keeps a state at rest fixed with a symbol present;
with no symbol it is the explicit midpoint rule.
"""
struct ETDRK2 <: OneStepScheme
    filter::SpectralFilter
end

"""
    ETDRK3(; filter_order = 36, filter_cutoff = 0)

Exponential Runge–Kutta of order 3 (Hochbruck & Ostermann 2005, three stages at c = 0, 1/3, 2/3): three velocity
evaluations per step. Embedded order-2 solution from the same stages (error estimate before the end evaluation).
Keeps a state at rest fixed with a symbol present; with no symbol it is Heun's third-order method.
"""
struct ETDRK3 <: OneStepScheme
    filter::SpectralFilter
end

"""
    ETDRK4(; filter_order = 36, filter_cutoff = 0)

Exponential Runge–Kutta of order 4 (Hochbruck & Ostermann 2005, five stages at c = 0, 1/2, 1/2, 1, 1/2): five
velocity evaluations per step, one more than the classical exponential RK4 (Cox & Matthews, Krogstad), which can
lose order under a stiff symbol; this one keeps order 4. Embedded order-3 solution from the same stages (Krogstad's
weights on its first four), so the error estimate is ready before the end evaluation. Keeps a state at rest fixed
with a symbol present; with no symbol, a five-stage explicit Runge–Kutta method of order 4.
"""
struct ETDRK4 <: OneStepScheme
    filter::SpectralFilter
end

"""
    ExpEuler(; filter_order = 36, filter_cutoff = 0)

Exponential Euler, order 1: one velocity evaluation per step. For checks and debugging; with no symbol it is the
explicit Euler method.
"""
struct ExpEuler <: OneStepScheme
    filter::SpectralFilter
end

# Lawson's integrating-factor midpoint rule (order 2, two evaluations per step), kept as a reference for
# tests. Not exported: it does not keep a state at rest fixed under a symbol.
struct Lawson2 <: OneStepScheme
    filter::SpectralFilter
end

for S in (:ETDRK2, :ETDRK3, :ETDRK4, :ExpEuler, :Lawson2)
    @eval $S(; filter_order::Int=36, filter_cutoff::Union{Int,Symbol}=0) =
        $S(SpectralFilter(order=filter_order, cutoff=filter_cutoff))
end

"""The same scheme with another spectral filter."""
with_filter(scheme::S, filter::SpectralFilter) where {S<:OneStepScheme} = S(filter)

"""The stage nodes cᵢ of a scheme (fractions of the step; c₁ = 0, the start of the step)."""
stage_nodes(::ETDRK2) = (0.0, 0.5)
stage_nodes(::ETDRK3) = (0.0, 1 / 3, 2 / 3)
stage_nodes(::ETDRK4) = (0.0, 0.5, 0.5, 1.0, 0.5)
stage_nodes(::ExpEuler) = (0.0,)
stage_nodes(::Lawson2) = (0.0, 0.5)

"""Whether the scheme has an embedded solution for an error estimate."""
has_error_estimate(::OneStepScheme) = false
has_error_estimate(::Union{ETDRK2,ETDRK3,ETDRK4}) = true

"""The order q of the embedded solution (the estimate is ∝ h^{q+1}; the step controller uses that): one less than
the scheme's order."""
error_order(::ETDRK2) = 1
error_order(::ETDRK3) = 2
error_order(::ETDRK4) = 3
error_order(::OneStepScheme) = 1

"""
    scheme_weights(scheme, z) -> (A, b, b̂)

The weights of one mode at z = σh (σ the symbol's rate): `A[i][j]` for stage i from stage j < i, `b[i]` for the
end, `b̂[i]` for the embedded solution (equal to `b` when there is none). Tuples, so nothing is allocated.
"""
function scheme_weights(::ETDRK2, z::Float64)
    p1h, _ = _ϕ12(z / 2); p1, p2 = _ϕ12(z)
    ((), (0.5 * p1h,)), (p1 - 2p2, 2p2), (p1, 0.0)
end
# A₂₁ = c₂ϕ₁(c₂z), A₃₁ = c₃ϕ₁(c₃z) − (c₃²/c₂)ϕ₂(c₃z), A₃₂ = (c₃²/c₂)ϕ₂(c₃z) with c₂ = 1/3, c₃ = 2/3;
# b = (ϕ₁ − (3/2)ϕ₂, 0, (3/2)ϕ₂); embedded b̂ = (ϕ₁ − 3ϕ₂, 3ϕ₂, 0), order 2 (Σb̂ = ϕ₁, Σb̂c = ϕ₂)
function scheme_weights(::ETDRK3, z::Float64)
    p12, _, _ = _ϕ123(z / 3); p13, p23, _ = _ϕ123(2z / 3); p1, p2, _ = _ϕ123(z)
    ((), (p12 / 3,), (2p13 / 3 - 4p23 / 3, 4p23 / 3)), (p1 - 1.5p2, 0.0, 1.5p2), (p1 - 3p2, 3p2, 0.0)
end
# Hochbruck & Ostermann (5.19), ϕⱼ,ᵢ = ϕⱼ(cᵢz) (c₂ = c₃ = c₅ = 1/2, c₄ = 1); embedded b̂ with Krogstad's weights,
# (ϕ₁ − 3ϕ₂ + 4ϕ₃, 2ϕ₂ − 4ϕ₃, 2ϕ₂ − 4ϕ₃, 4ϕ₃ − ϕ₂, 0): order 3 (the fourth-order condition on these stages needs
# b₅ = 4ϕ₂ − 8ϕ₃), so b − b̂ = (2ϕ₂ − 4ϕ₃)(2R₅ − R₂ − R₃)
function scheme_weights(::ETDRK4, z::Float64)
    q1, q2, q3 = _ϕ123(z / 2); p1, p2, p3 = _ϕ123(z)
    a52 = q2 / 2 - p3 + p2 / 4 - q3 / 2; a54 = q2 / 4 - a52
    A = ((), (q1 / 2,), (q1 / 2 - q2, q2), (p1 - 2p2, p2, p2), (q1 / 2 - 2a52 - a54, a52, a52, a54))
    b = (p1 - 3p2 + 4p3, 0.0, 0.0, 4p3 - p2, 4p2 - 8p3)
    k = 2p2 - 4p3
    A, b, (p1 - 3p2 + 4p3, k, k, 4p3 - p2, 0.0)
end
function scheme_weights(::ExpEuler, z::Float64)
    p1, _ = _ϕ12(z)
    ((),), (p1,), (p1,)
end
function scheme_weights(::Lawson2, z::Float64)
    eh = exp(z / 2)
    ((), (0.5 * eh,)), (0.0, eh), (0.0, eh)
end

"""Evaluations of the velocity per step: one per stage after the first (the first reuses the previous end), and
the end."""
evaluations_per_step(scheme::OneStepScheme) = length(stage_nodes(scheme))

# ϕ₁, ϕ₂, ϕ₃: ϕₖ(z) = Σⱼ zʲ/(j + k)!, so ϕₖ₊₁ = (ϕₖ − 1/k!)/z. By the series for |z| < 1 (terms to z¹⁶: below
# 10⁻¹⁶ of the sum), where the recurrence loses digits to cancellation; by the recurrence from expm1 beyond.
function _ϕ123(z::T) where {T<:Union{Float64,ComplexF64}}
    if abs(z) < 1
        p1 = one(T); p2 = one(T) / 2; p3 = one(T) / 6; zk = one(T); f1 = 1.0; f2 = 2.0; f3 = 6.0
        for k in 1:16
            zk *= z; f1 *= k + 1; f2 *= k + 2; f3 *= k + 3
            p1 += zk / f1; p2 += zk / f2; p3 += zk / f3
        end
        return p1, p2, p3
    end
    p1 = expm1(z) / z; p2 = (p1 - 1) / z
    p1, p2, (p2 - one(T) / 2) / z
end

# ϕ₁(z) = (eᶻ − 1)/z and ϕ₂(z) = (eᶻ − 1 − z)/z², by their series near 0 (the last term kept is z⁷)
function _ϕ12(z::T) where {T<:Union{Float64,ComplexF64}}
    if abs(z) < 0.05
        p1 = one(T); p2 = one(T) / 2; zk = one(T); f1 = 1.0; f2 = 2.0
        for k in 1:7
            zk *= z; f1 *= k + 1; f2 *= k + 2
            p1 += zk / f1; p2 += zk / f2
        end
        return p1, p2
    end
    e = expm1(z)
    e / z, (e - z) / z^2
end
