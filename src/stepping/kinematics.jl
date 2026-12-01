# θ–L kinematics (Hou, Lowengrub & Shelley 1994): the time derivatives of a state from its normal velocity, with
# the tangential velocity that keeps the points at equal arclength, or on a non-uniform grid at the state's metric,
# s_α = (L/2π) m with m fixed (equations and conventions: the module
# docstring); the rigid motion in a normal velocity (`rigid_part`), which the step takes out and integrates
# exactly; and the velocity of the tracked points (`frame_velocity`).

# The tangential velocity T of Hou, Lowengrub & Shelley for the normal velocity Uf (already filtered): equal
# arclength kept, T(0) = 0, written into T (one real FFT and its inverse); returns L_t. θ_α from the state's cache.
# On a non-uniform grid, s_α,t = T_α + U θ_α = L_t m/2π keeps s_α/L = m/2π: T_α = L_t m/2π − U θ_α (mean m = 1, so
# L_t = ∫ U θ_α dα as before).
function _hls_tangential_velocity!(T::Vector{Float64}, X::ThetaLState, Uf::Vector{Float64})
    N = length(X.φ); w = _work(N); θα = _theta_alpha(X)
    Lt = 0.0
    for j in 1:N
        Lt += Uf[j] * θα[j]
    end
    Lt *= 2π / N
    f = _take_r(w)
    for j in 1:N
        f[j] = Lt / 2π * _mj(X, j) - Uf[j] * θα[j]
    end
    _intα!(T, f); _give!(w, f)
    Lt
end

"""
    thetaL_rhs(X, U, filt) -> (θ_t, L_t, x₀_t)

Time derivatives of the state `X` under the normal velocity `U` (filtered by the mode weights `filt` first): θ_t on
the grid, L_t, and the velocity of the point x₀. No rigid part is taken out here (the step does that).
"""
function thetaL_rhs(X::ThetaLState, U::AbstractVector, filt::AbstractVector)
    N = length(X.φ); θth = Vector{ComplexF64}(undef, N ÷ 2 + 1)
    Lt, drift = _thetaL_rhs_hat!(θth, X, _vec64(U), Vector{Float64}(filt[1:N÷2+1]))   # filt on the half spectrum
    _irfft!(_work(N), Vector{Float64}(undef, N), θth), Lt, drift
end

# The half spectrum of θ_t = (T θ_α − U_α)/s_α into θth (and T into Td, if given); returns L_t and the velocity of
# x₀. Five real FFTs: U, the filtered U back on the grid, the tangential velocity T (two), and T θ_α; U_α only as
# the spectrum ik·filt·Û, and θ_α from the state's cache. On a non-uniform grid s_α varies: U_α is brought to the
# grid (a sixth FFT) and the division done there.
function _thetaL_rhs_hat!(θth::Vector{ComplexF64}, X::ThetaLState, U::Vector{Float64}, filt::Vector{Float64},
                          Td::Union{Nothing,Vector{Float64}}=nothing)
    N = length(X.φ); sα = X.L / 2π; w = _work(N)
    Uh = _rfft!(w, _take_h(w), U); c = _take_h(w)
    for j in eachindex(Uh)
        c[j] = filt[j] * Uh[j]
    end
    Uf = _irfft!(w, _take_r(w), c)
    T = _take_r(w); Lt = _hls_tangential_velocity!(T, X, Uf); θα = _theta_alpha(X)
    Td === nothing || copyto!(Td, T)                     # the deformation's tangential velocity, if asked for
    for j in 1:N
        T[j] *= θα[j]
    end
    if X.metric === nothing
        _rfft!(w, θth, T)
        for j in eachindex(θth)
            k = j - 1
            Uαh = _nyquist(k, N) ? 0.0im : im * k * filt[j] * Uh[j]
            θth[j] = (θth[j] - Uαh) / sα
        end
    else
        for j in eachindex(c)
            k = j - 1
            c[j] = _nyquist(k, N) ? 0.0im : im * k * filt[j] * Uh[j]
        end
        Uα = _irfft!(w, _take_r(w), c); m = X.metric
        for j in 1:N
            T[j] = (T[j] - Uα[j]) / (sα * m[j])
        end
        _rfft!(w, θth, T); _give!(w, Uα)
    end
    sn, cs = sincos(X.φ[1]); drift = Uf[1] * Vec2(sn, -cs)
    _give!(w, Uh, c, Uf, T)
    Lt, drift
end

"""
    RigidMotion(translation, rotation_rate, center)

A rigid velocity field u(x) = translation + rotation_rate · ẑ × (x − center) (`rigid_velocity(m, x)`).
"""
struct RigidMotion
    translation::Vec2
    rotation_rate::Float64
    center::Vec2
end
const NO_RIGID_MOTION = RigidMotion(Vec2(0.0, 0.0), 0.0, Vec2(0.0, 0.0))

"""The velocity of the rigid motion `m` at the point `x`."""
function rigid_velocity(m::RigidMotion, x)
    r = Vec2(x[1], x[2]) - m.center
    m.translation + m.rotation_rate * Vec2(-r[2], r[1])
end

"""
    rigid_part(X, U; mode = :full, W = nothing) -> (motion::RigidMotion, U_deformation)

The rigid motion in the velocity of the curve `X`, and the rest of its normal velocity `U`. The motion is the
translation V and rotation rate Ω about the center x_c (the mean of the curve's points by arclength), fitted by least
squares in arclength (each grid point weighted by its `arclength_weights`, all equal at equal arclength);
`U_deformation = U − U_rig`, with U_rig = V·n − Ω (x − x_c)·τ its normal velocity.

- Without `W`, the fit is to the normal velocity: U_rig closest to `U`. A curve near a circle hardly shows its
  rotation in U (a circle turning about its center has U = 0), so its Ω is then poorly determined: noise in U
  becomes a rotation rate. The step is built so that this does not move the curve (only the points slide along it).
- With `W` (the material's tangential velocity), the fit is to the whole velocity u = U n + W τ: V the mean of u,
  Ω = ∫ (x − x_c) × u ds / ∫ |x − x_c|² ds, well determined for every curve.
- `mode = :full`: translation and rotation; `mode = :translation`: translation only; `mode = :none`: no rigid part
  (`NO_RIGID_MOTION`, U returned as it is).
"""
function rigid_part(X::ThetaLState, U::AbstractVector; mode::Symbol=:full, W::Union{Nothing,AbstractVector}=nothing)
    Ud = Vector{Float64}(undef, length(X.φ))
    _rigid_part!(Ud, X, U, mode, W === nothing ? nothing : _vec64(W)), Ud
end

# the rigid motion, with U_deformation written into Ud; from U alone, or from u = U n + W τ when W is given
function _rigid_part!(Ud::Vector{Float64}, X::ThetaLState, U::AbstractVector, mode::Symbol,
                      W::Union{Nothing,Vector{Float64}}=nothing)
    mode in (:full, :translation, :none) || throw(ArgumentError("rigid mode must be :full, :translation or :none, got :$mode"))
    N = length(X.φ)
    if mode === :none
        for j in 1:N
            Ud[j] = U[j]
        end
        return NO_RIGID_MOTION
    end
    w = _work(N); x = _points(X)
    xc = Vec2(0.0, 0.0); msum = 0.0                 # (weights m_j: all 1 at equal arclength, which changes nothing)
    for j in 1:N
        xc += _mj(X, j) * x[j]; msum += _mj(X, j)
    end
    xc /= msum
    sn = _take_r(w); cs = _take_r(w); b = _take_r(w)                    # n = (sin θ, −cos θ); b = −(x − xc)·τ
    r2 = 0.0
    for j in 1:N
        sn[j], cs[j] = sincos(_α(j, N) + X.φ[j]); r = x[j] - xc
        b[j] = -(r[1] * cs[j] + r[2] * sn[j]); r2 += _mj(X, j) * (r[1]^2 + r[2]^2)
    end
    W === nothing || return _rigid_from_velocity!(Ud, X, U, W, mode, x, xc, sn, cs, b, r2, w)
    # translation: the 2×2 normal equations for n_x = sin θ, n_y = −cos θ, applied to U and to b
    g11 = 0.0; g12 = 0.0; g22 = 0.0; u1 = 0.0; u2 = 0.0; b1 = 0.0; b2 = 0.0
    for j in 1:N
        mj = _mj(X, j); ms = mj * sn[j]; mc = mj * cs[j]
        g11 += ms * sn[j]; g12 -= ms * cs[j]; g22 += mc * cs[j]
        u1 += ms * U[j]; u2 -= mc * U[j]; b1 += ms * b[j]; b2 -= mc * b[j]
    end
    det = g11 * g22 - g12^2                         # (no closure here: it would box the sums above)
    tU = Vec2((g22 * u1 - g12 * u2) / det, (g11 * u2 - g12 * u1) / det)
    tb = Vec2((g22 * b1 - g12 * b2) / det, (g11 * b2 - g12 * b1) / det)
    # rotation: U against the part of b that no translation gives
    Ω = 0.0
    if mode === :full
        bb = 0.0; bU = 0.0
        for j in 1:N
            p = b[j] - (tb[1] * sn[j] - tb[2] * cs[j]); mp = _mj(X, j) * p
            bb += mp * p; bU += mp * U[j]
        end
        Ω = bb > 1e-24 * r2 ? bU / bb : 0.0
    end
    V = tU - Ω * tb
    for j in 1:N
        Ud[j] = U[j] - (V[1] * sn[j] - V[2] * cs[j] + Ω * b[j])
    end
    _give!(w, sn, cs, b)
    RigidMotion(V, Ω, xc)
end

# the rigid motion closest to u = U n + W τ in arclength: V the mean of u, Ω = ∫ r × u ds / ∫ |r|² ds (r = x − x_c,
# x_c the mean of x, so the two decouple); U_deformation = U − (V·n + Ω b), b = −r·τ. (Gives back the work vectors.)
function _rigid_from_velocity!(Ud::Vector{Float64}, X::ThetaLState, U::AbstractVector, W::Vector{Float64}, mode::Symbol,
                               x::Vector{Vec2}, xc::Vec2, sn::Vector{Float64}, cs::Vector{Float64}, b::Vector{Float64},
                               r2::Float64, w::_GridWork)
    N = length(X.φ); length(W) == N || throw(DimensionMismatch("W has $(length(W)) values for $N points"))
    V = Vec2(0.0, 0.0); L = 0.0; msum = 0.0
    for j in 1:N                                    # u = U n + W τ, n = (sin θ, −cos θ), τ = (cos θ, sin θ)
        u = Vec2(U[j] * sn[j] + W[j] * cs[j], -U[j] * cs[j] + W[j] * sn[j]); r = x[j] - xc; mj = _mj(X, j)
        V += mj * u; L += mj * (r[1] * u[2] - r[2] * u[1]); msum += mj
    end
    V /= msum
    Ω = mode === :full && r2 > 0 ? L / r2 : 0.0
    for j in 1:N
        Ud[j] = U[j] - (V[1] * sn[j] - V[2] * cs[j] + Ω * b[j])
    end
    _give!(w, sn, cs, b)
    RigidMotion(V, Ω, xc)
end

"""
    frame_velocity(X, U; rigid = :full, W = nothing) -> Vector{Vec2}

The velocity of the tracked grid points of `X` under the normal velocity `U`: U n + T τ, with T the tangential
velocity of the step (the rigid motion's, plus the equal-arclength one of the deformation, T(0) = 0). This is what
a moving bulk mesh attached to the curve's points follows. `rigid` and `W` as in `rigid_part` (the step passes W
when the problem has fields transported along the curves).
"""
function frame_velocity(X::ThetaLState, U::AbstractVector; rigid::Symbol=:full, W::Union{Nothing,AbstractVector}=nothing)
    N = length(X.φ)
    motion, Ud = rigid_part(X, U; mode=rigid, W=W)
    Td = Vector{Float64}(undef, N); _hls_tangential_velocity!(Td, X, Ud)
    x = curve_points(X); u = Vector{Vec2}(undef, N)
    for j in 1:N
        sn, cs = sincos(_α(j, N) + X.φ[j])
        n = Vec2(sn, -cs); τ = Vec2(cs, sn)
        u[j] = rigid_velocity(motion, x[j]) + Ud[j] * n + Td[j] * τ
    end
    u
end
