# Adaptive meshing (src/curves/remesh.jl and the metric s_α = (L/2π) m wherever s_α enters): a remeshed state is the
#   same curve (on it, area, length, a round trip back to equal arclength) and follows its density; the geometry
#   and the quadrature weights on it; the kinematics (the points move normally at U, L_t as at equal arclength);
#   rigid motion still exact; second order in Δt on a fixed metric; the symbol at the finest spacing; edits,
#   checkpoints and fields keep or interpolate it; `evolve(…; mesh)`: fewer points, few remeshes.
#   julia -t 8 --project -e 'using Pkg; Pkg.test(test_args=["mesh"])'   (from the package root)
using ThetaL, LinearAlgebra, Printf, Test
using ThetaL: Vec2
include(joinpath(@__DIR__, "common", "curves.jl"))

star(a, k) = ξ -> (1 + a * cos(k * ξ)) .* (cos(ξ), sin(ξ))
ellipse(b) = ξ -> (cos(ξ), b * sin(ξ))
grid(N) = 2π .* (0:N-1) ./ N
on_ellipse(X, b) = maximum(abs(p[1]^2 + (p[2] / b)^2 - 1) for p in curve_points(X))

@testset "a remeshed state: the same curve, spaced by its density" begin
    X = from_curve(star(0.1, 3), 256)
    w = 1 .+ 0.5 .* cos.(grid(256))                                   # a smooth density
    Y = remesh(X, w)
    @test Y.metric !== nothing && sum(Y.metric) / 256 ≈ 1 && Y.L == X.L && Y.x0 == X.x0
    @test 2.9 < maximum(Y.metric) / minimum(Y.metric) < 3.1          # spacing ∝ 1/w: the ratio of w
    @test curve_distance(curve_function(X), curve_points(Y)) < 1e-12
    @test abs(area(Y) - area(X)) < 1e-13 && norm(centroid(Y) - centroid(X)) < 1e-13
    Z = remesh(Y, nothing)                                           # back to equal arclength
    @test Z.metric === nothing && maximum(abs.(Z.φ .- X.φ)) < 1e-12
    @test remesh(X, nothing) === X
    # the new points equidistribute w: s_α w the same everywhere (w at the new points, from the old curve)
    @test mesh_mismatch(Y, 1 ./ Y.metric) ≈ 1
    # a curvature-based mesh on a thin ellipse: points clustered at the ends, to max_ratio
    E = from_curve(ellipse(0.125), 2048; tol=1e-12)
    F = remesh(E, AdaptiveMesh(max_ratio=8))
    m = F.metric; κ = curvature(F)
    @test 7 < maximum(m) / minimum(m) <= 8 + 1e-9 && m[argmax(κ)] ≈ minimum(m)
    @test on_ellipse(F, 0.125) < 1e-11 && spectral_tail(F) <= 1e-8
    # resolution kept: on a curve too coarse for the density, the density is smoothed (or the curve kept)
    G = from_curve(star(0.3, 5), 128)
    @test spectral_tail(remesh(G, AdaptiveMesh(max_ratio=8))) <= spectral_tail(G)
    @test_throws ArgumentError remesh(X, -w)
    @test_throws ArgumentError AdaptiveMesh(threshold=1.0)
end

@testset "geometry and quadrature on a non-uniform grid" begin
    E = from_curve(ellipse(0.5), 512; tol=1e-12); b = 0.5
    F = remesh(E, AdaptiveMesh(max_ratio=4))
    @test sum(arclength_weights(F)) ≈ F.L && sum(arclength_weights(E)) ≈ E.L
    @test curve_integral(F, ones(512)) ≈ F.L && curve_integral(F, curvature(F)) ≈ 2π
    # κ exact on the ellipse: b / (b² cos² + sin²)^{3/2} at the point's parameter t (x = cos t)
    κex =[b / (b^2 * c^2 + (1 - c^2))^(3 / 2) for c in (p[1] for p in curve_points(F))]
    @test maximum(abs.(curvature(F) .- κex)) < 1e-9
    # ∂/∂s of x along the curve is the unit tangent
    x = [p[1] for p in curve_points(F)]
    @test maximum(abs.(arclength_derivative(F, x) .- cos.(tangent_angles(F)))) < 1e-10
    # the parallel curve: L + 2πδ, A + δL + πδ², still on the metric
    δ = 0.05; O = offset_curve(F, δ)
    @test O.metric !== nothing && O.L ≈ F.L + 2π * δ && area(O) ≈ area(F) + δ * F.L + π * δ^2
    @test min_distance([F]) ≈ min_distance([E]) rtol = 0.05
    # N doubled and halved with the metric (spectral)
    @test double_grid(F).metric !== nothing && area(double_grid(F)) ≈ area(F) && area(halve_grid(F)) ≈ area(F)
    @test spectral_tail(F) >= ThetaL._half_tail(ThetaL._phihat(F), 512) / 512      # the tail counts the metric
end

@testset "kinematics: the points move normally at U; L_t as at equal arclength" begin
    X = from_curve(star(0.1, 3), 256); Y = remesh(X, 1 .+ 0.5 .* cos.(grid(256)))
    Uf(X) = [1 + 0.3p[1] + 0.2p[2]^2 for p in curve_points(X)]
    h = 1e-6
    for Z in (X, Y)
        Z1 = evolve(Z, (Z, t) -> Uf(Z), (0, h); dt=h, scheme=ExpEuler(), rigid=:none)(h)
        p0 = curve_points(Z); p1 = curve_points(Z1); θ = tangent_angles(Z)
        dn = [dot(p1[j] - p0[j], Vec2(sin(θ[j]), -cos(θ[j]))) for j in eachindex(p0)]
        @test maximum(abs.(dn ./ h .- Uf(Z))) < 1e-6
        @test Z1.metric === Z.metric                                  # the step keeps the metric
    end
    filt = ones(256)
    @test thetaL_rhs(X, Uf(X), filt)[2] ≈ thetaL_rhs(Y, Uf(Y), filt)[2] rtol = 1e-12
end

@testset "rigid motion exact on a non-uniform grid" begin
    Y = remesh(from_curve(star(0.2, 5), 512), AdaptiveMesh())        # (resolved: the filter leaves it as it is)
    V = Vec2(0.3, -0.2); Ω = 2.0; c = Vec2(1.5, 0.5)
    u(x) = V + Ω * Vec2(-(x[2] - c[2]), x[1] - c[1])
    T = 1.0; Y1 = evolve(Y, field(u), (0, T); dt=0.25, Nmax=512)(T)  # four steps for a third of a turn
    # the flow of u: rotation by ΩT about c, plus the translation's part
    function R(x)
        r = x - c; s, co = sincos(Ω * T)
        c + Vec2(co * r[1] - s * r[2], s * r[1] + co * r[2])
    end
    shift = (exp(im * Ω * T) - 1) / (im * Ω) * complex(V...)
    flow(x) = R(x) + Vec2(real(shift), imag(shift))
    @test maximum(norm.(curve_points(Y1) .- flow.(curve_points(Y)))) < 1e-10
end

@testset "second order in Δt on a fixed metric; the symbol at the finest spacing" begin
    X = from_curve(star(0.1, 3), 256); Y = remesh(X, 1 .+ 0.5 .* cos.(grid(256)))
    k = collect(0:128)
    @test ThetaL._curve_rates(q -> -q^2, Y, k) ≈ -(2π .* k ./ (Y.L * minimum(Y.metric))) .^ 2
    errs = map((2e-4, 1e-4, 5e-5)) do dt                              # curve shortening: A_t = −2π exactly
        Z = evolve(Y, (Z, t) -> -curvature(Z), (0, 0.01); dt, symbol=q -> -q^2, Nmax=256)(0.01)
        abs(area(Z) - (area(Y) - 2π * 0.01))
    end
    @printf("curve shortening on a metric (ratio 3): area errors %.2e %.2e %.2e, ratios %.2f %.2f\n", errs...,
            errs[1] / errs[2], errs[2] / errs[3])
    @test all(3.6 .< (errs[1] / errs[2], errs[2] / errs[3]) .< 4.4)
end

@testset "the integrator: remesh!, edits, checkpoints, fields" begin
    γ = star(0.2, 3)
    velocity(Xs, ev; warm) = (; U=[-curvature(X) for X in Xs], W=[0.1 .* sin.(tangent_angles(X)) for X in Xs],
                              rates=(; c=[zeros(length(X)) for X in Xs]))
    c0(X) = [1 + 0.5p[1] for p in curve_points(X)]
    prob = CurveProblem([γ], velocity; symbol=q -> -q^2, fields=(; c=CurveField(c0; transport=:density)))
    integ = init(prob; tol=1e-8)
    total = curve_integral(integ.states[1], integ.fields.c[1])
    U0 = integ.U[1]; top = integ.topology
    remesh!(integ, 1, AdaptiveMesh())
    X = integ.states[1]
    @test X.metric !== nothing && integ.topology == top + 1 && integ.U !== nothing
    @test maximum(abs.(integ.U[1] .+ curvature(X))) < 1e-6           # U interpolated: still −κ at the new points
    @test maximum(abs.(integ.fields.c[1] .- c0(X))) < 1e-8           # the field interpolated with the curve
    @test curve_integral(X, integ.fields.c[1]) ≈ total rtol = 1e-8
    for _ in 1:5
        step!(integ, 1e-3)
    end
    @test integ.states[1].metric === X.metric                         # kept by the step
    @test curve_integral(integ.states[1], integ.fields.c[1]) ≈ total rtol = 1e-8   # ∫c ds kept by the step
    double_grid!(integ, 1); @test length(integ.states[1].metric) == 2length(X)
    # a checkpoint keeps the metric and continues identically
    cp = checkpoint(integ); b = init(prob; from=cp)
    @test b.states[1].metric == integ.states[1].metric
    step!(integ, 1e-3); step!(b, 1e-3)
    @test b.states[1].φ == integ.states[1].φ && b.fields.c[1] == integ.fields.c[1]
    remesh!(integ, 1, nothing); @test integ.states[1].metric === nothing
end

@testset "evolve(…; mesh): fewer points, few remeshes, the same curve" begin
    b = 0.125; T = 0.004
    remeshes = Ref(0); last = Ref(0)
    count(integ) = (integ.topology != last[] && (remeshes[] += 1); last[] = integ.topology; nothing)
    uni = evolve(ellipse(b), (X, t) -> -curvature(X), (0, T); dt=1e-5, symbol=q -> -q^2)
    ada = evolve(ellipse(b), (X, t) -> -curvature(X), (0, T); dt=1e-5, symbol=q -> -q^2, mesh=AdaptiveMesh(max_ratio=8),
                 callback=count)
    Nu, Na = length(uni(T)), length(ada(T))
    eu = abs(area(uni(T)) - (π * b - 2π * T)); ea = abs(area(ada(T)) - (π * b - 2π * T))
    @printf("thin ellipse under curve shortening: N %d (equal arclength) → %d (mesh), area errors %.1e, %.1e, %d remeshes in %d steps\n",
            Nu, Na, eu, ea, remeshes[], ada.steps)
    @test Na <= Nu ÷ 4 && ada(0.0).metric !== nothing
    @test ea < 1e-4 && remeshes[] <= ada.steps ÷ 20
    @test curve_distance(curve_function(uni(T)), curve_points(ada(T))) < 5e-5   # (the mesh's time error, as ea)
end
