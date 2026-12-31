# The hierarchy of hypersurface equations against solutions known without it: closed
# forms, the linearised solution, and the null cone followed out to scri⁺ on exact
# nonlinear metrics.

using LinearAlgebra
using SpacetimeMetrics
using StaticArrays
using Test
using GravitationalWaveExtraction
using GravitationalWaveExtraction: one_minus_y

const UNIT = SVector(0.0, 0.0, 0.0)
directions(cone) = ExtractionSphere(UNIT, 1.0, GravitationalWaveExtraction.lmax(cone)).normals

# A closed form on the cone of a worldtube of Bondi radius `R` that moves with `∂uR`, as
# the reference of `at_y`. `H` at fixed `y` is `Hr + r (∂_uR/R) ∂_rJ`.
function exact_on_cone(m, u, cone, R, ∂uR)
    ns = directions(cone)
    values = map(CartesianIndices(size(cone))) do ijk
        n, y = ns[ijk[1], ijk[2]], cone.radial.y[ijk[3]]
        Rn, dRn = R(n), ∂uR(n)
        r = y == 1 ? 1e100 : 2Rn / (1 - y)
        e = bondi_exact(m, u, r, n)
        (; e..., H=e.Hr + r * dRn / Rn * e.∂rJ)
    end
    fields = map(f -> getfield.(values, f), (; β=:β, Q=:Q, U=:U, W=:W, J=:J, H=:H))
    return (; fields..., R=R.(ns), ∂uR=∂uR.(ns))
end
solve(cone, data) = solve_cone(cone, data.J; boundary(data)...)

const SHAPE = n -> 5 * (1 + 0.2 * (n[1] * n[3] + n[2] / 2))
const MOTION = n -> 0.06 * n[2] + 0.04 * n[1]

@testset "Schwarzschild at rest has H = 0 and W = −2M/r² on the cone" begin
    # Guards the terms that cancel, −1/2R against the curvature of the sphere in W and all
    # of H's sources with J = 0, from the worldtube's data and on a worldtube of any shape.
    for lmax in (8, 24), filter in (nothing, ConeFilter(6))
        cone = NullCone(lmax, 12; filter)
        sphere = ExtractionSphere(UNIT, 15.0, lmax)
        b = bondi_worldtube(sample(analytic_provider(KerrSchild(1.0), 0.0), sphere, 0.0))
        s = solve_cone(cone, zeros(ComplexF64, size(cone)), b)
        W = -2 * (one_minus_y(cone) / 30) .^ 2
        @test maximum(abs, s.H) < 1e-14
        @test maximum(abs, s.W .- W) < 2e-14
        @test maximum(abs, s.β) < 1e-15 && maximum(abs, s.U) < 1e-14
    end
    cone = NullCone(16, 12; filter=nothing)
    data = exact_on_cone(rotating(; ω=0.0), 0.0, cone, SHAPE, MOTION)
    errs = cone_errors(solve(cone, data), data)
    @info "Schwarzschild on a deformed worldtube" errs
    @test errs.H < 1e-13 && errs.W < 1e-13 && errs.U == errs.Q == errs.β == 0
end

@testset "The rotating hole keeps its closed form through the volume" begin
    # Guards the terms of W and H that are linear in U alone, with a U that does not
    # fall off: its ðU has to drop out, as it is a rotation.
    for (R, ∂uR) in ((n -> 3.0, n -> 0.0), (SHAPE, MOTION))
        cone = NullCone(16, 12; filter=nothing)
        data = exact_on_cone(rotating(; ω=0.1), 1.0, cone, R, ∂uR)
        errs = cone_errors(solve(cone, data), data)
        @test maximum(abs, data.U) > 0.09
        @test maximum(errs) < 1e-12
    end
end

@testset "The linearised solution holds to second order in the amplitude" begin
    # Guards every term linear in J, β, Q, U and W and every Jacobian of the deformed,
    # moving worldtube; ∂_u R multiplies ∂_rJ in H at fixed y. The solution is exact to
    # first order only, so that what is left has to scale as the square.
    for (R, ∂uR) in ((n -> 5.0, n -> 0.0), (SHAPE, MOTION))
        errs = map((1e-2, 1e-3, 1e-4)) do amplitude
            cone = NullCone(20, 12; filter=nothing)
            data = exact_on_cone(LinearizedBondi(; amplitude, ν=0.8), 0.3, cone, R, ∂uR)
            @test all(f -> maximum(abs, data[f]) > amplitude / 10, (:β, :Q, :U, :W, :H))
            cone_errors(solve(cone, data), data)
        end
        @info "the linearised solution at amplitudes 1e-2, 1e-3, 1e-4" errs
        for f in keys(errs[1])
            @test errs[1][f] / errs[2][f] ≈ 100 rtol = 0.02
            @test errs[2][f] / errs[3][f] ≈ 100 rtol = 0.02
        end
        @test errs[2].β < 1e-8 && errs[2].U < 5e-8 && errs[2].Q < 5e-7
        @test errs[2].W < 2e-7 && errs[2].H < 1e-6
    end
end

@testset "The linearised solution converges in ℓ_max and the radial points" begin
    # Guards the resolution's part of the error, at an amplitude whose square is below it.
    # The solution is a polynomial of degree 5 in 1 − y at most, so that 6 points hold it
    # and 4 and 5 do not; on the deformed worldtube the angles converge geometrically.
    amplitude = 1e-7
    floor = 5e-8                            # the square, over the amplitude
    m = LinearizedBondi(; amplitude, ν=0.8)
    err(lmax, n) = begin
        cone = NullCone(lmax, n; filter=nothing)
        data = exact_on_cone(m, 0.3, cone, SHAPE, MOTION)
        map(x -> x / amplitude, cone_errors(solve(cone, data), data))
    end
    angular_errs = [err(lmax, 8) for lmax in (6, 9, 12, 15)]
    radial_errs = [err(18, n) for n in (4, 5, 6, 8)]
    @info "the linearised solution over its amplitude" Tuple(angular_errs) Tuple(radial_errs)
    for f in (:Q, :U, :W, :H)
        for i in 1:3
            @test angular_errs[i + 1][f] < max(angular_errs[i][f] / 10, floor)
        end
        @test angular_errs[4][f] < floor
        @test radial_errs[2][f] < radial_errs[1][f] / 10
        @test radial_errs[3][f] < floor && radial_errs[4][f] < floor
    end
end

@testset "The null cone's reference has the closed form where there is one" begin
    # Guards the reference of the test below, which shares nothing with the hierarchy but
    # ð: a metric that is exactly of the Bondi–Sachs form has the rays θ, φ, u = const, and
    # any surface R(n) on them as its worldtube.
    m = LinearizedBondi(; amplitude=1e-2, ν=0.8)
    cone = NullCone(10, 10)
    R(n) = 5 + 0.1 * n[1] * n[3] + 0.05 * n[2]
    volume = cone_volume(m, (u, n) -> SVector(u + R(n), (R(n) * n)...), 0.3, 10)
    data = at_y(volume, cone.radial.y)
    exact = exact_on_cone(m, 0.3, cone, R, n -> 0.0)
    errs = map((a, b) -> maximum(abs, a - b), data, NamedTuple{keys(data)}(exact))
    @info "the reference against the closed form" errs
    @test errs.J < 2e-10 && errs.β < 5e-11 && errs.R < 1e-12 && errs.∂uR < 1e-12
    @test errs.U < 5e-11 && errs.H < 1e-8 && errs.Q < 2e-8 && errs.W < 1e-8
end

# A spinning, boosted hole off the centre of a small sphere.
const VOLUME_HOLE =
    translate(boost(rotate(KerrSchild(1.0, 0.8), 0.3, 0.7, 0.2), SVector(0.3, 0.1, -0.2)),
              SVector(0.0, 1.0, -2.0, 0.5))
const HOLE_SPHERE = ExtractionSphere(SVector(0.5, -0.25, 1.0), 12.0, 24)
const BOUNCING_SPHERE = ExtractionSphere(UNIT, 15.0, 20)
# The quick tier has flat space, whose J is the largest.
const NONLINEAR = [
    (; name="flat space on the cones of a wavy surface", metric=Minkowski(),
     surface=wavy_surface, u=0.7, lmax=24, J=0.25,
     floor=(β=2e-11, Q=5e-9, U=1e-9, W=5e-8, H=1e-8), tier=:quick),
    (; name="a spinning, boosted, displaced hole", metric=VOLUME_HOLE, u=0.5, lmax=24,
     sphere=HOLE_SPHERE, surface=coordinate_sphere(HOLE_SPHERE), J=0.1,
     floor=(β=2e-11, Q=5e-8, U=2e-9, W=5e-8, H=3e-8), tier=:gate),
    (; name="the bouncing hole", metric=bouncing(), u=7.0, lmax=20,
     sphere=BOUNCING_SPHERE, surface=coordinate_sphere(BOUNCING_SPHERE), J=0.005,
     floor=(β=1e-10, Q=1e-8, U=2e-10, W=1e-8, H=3e-9), tier=:gate)]

@tier_each c.tier @testset "The hierarchy is the vacuum equations: $(c.name)" for c in NONLINEAR
    # Guards every nonlinear term, which nothing above does: the reference has no field
    # equation in it. In flat space J is 0.3, and leaving out any single term, or taking
    # one of the misprints of Moxon et al. (2020), leaves an error of 5·10⁻⁷ or more. The
    # holes have the mass terms, and the worldtubes of a run.
    volume = cone_volume(c.metric, c.surface, c.u, c.lmax)
    err(lmax, n) = begin
        cone = NullCone(lmax, n; filter=nothing)
        data = at_y(volume, cone.radial.y, lmax)
        @test maximum(abs, data.J) > c.J
        cone_errors(solve(cone, data), data)
    end
    if !(c.metric isa Minkowski)
        # At the worldtube the reference is the package's own data there.
        b = bondi_worldtube(sample(analytic_provider(c.metric, c.u), c.sphere, c.u))
        data = at_y(volume, [-1.0])
        for f in keys(data)
            tol = f === :Q ? 2e-8 : f in (:β, :W) ? 1e-9 : 1e-11
            @test maximum(abs, data[f][:, :, 1] - getfield(b, f)) < tol
        end
    end
    ls = c.lmax .- (12, 8, 4, 0)
    angular_errs = [err(lmax, 12) for lmax in ls]
    radial_errs = [err(c.lmax, n) for n in (5, 7, 9)]
    @info c.name ls Tuple(angular_errs) Tuple(radial_errs)
    for f in keys(c.floor)
        @test angular_errs[4][f] < c.floor[f]
        for errs in (angular_errs, radial_errs), i in 1:(length(errs) - 1)
            @test errs[i + 1][f] < max(errs[i][f] / 4, c.floor[f])
        end
    end
end

@testset "At scri⁺ every variable is finite and has the value the equations give" begin
    # Guards what step 7 reads off y = 1, where the singular equations have no freedom:
    # Q = −2ðβ, W = Re ð̄U, and H = S^P, Moxon et al. (2020), Eqs. (56), (62), (66b).
    cone = NullCone(20, 12; filter=nothing)
    data = exact_on_cone(LinearizedBondi(; amplitude=1e-2, ν=0.8), 0.3, cone, SHAPE, MOTION)
    s = solve(cone, data)
    last(f) = f[:, :, end:end]
    ð(f, s, which...) = GravitationalWaveExtraction.angular_derivatives(cone, last(f), s, which...)
    @test all(f -> all(isfinite, getfield(s, f)), fieldnames(ConeFields))
    ðβ, = ð(s.β, 0, :ð)
    ðU, ð̄U = ð(s.U, 1, :ð, :ð̄)
    ð̄J, = ð(s.J, 2, :ð̄)
    J, U, W = last(s.J), last(s.U), last(s.W)
    ðJŪ, = ð(s.J .* conj(s.U), 1, :ð)
    @test maximum(abs, last(s.Q) + 2ðβ) < 1e-13
    @test maximum(abs, W - real(ð̄U)) < 1e-13
    SP = @. -(ðJŪ + U * ð̄J + J * ð̄U + 2J * conj(ð̄U)) / 2 + 2W * J - sqrt(1 + abs2(J)) * ðU
    @test maximum(abs, last(s.H) - SP) < 1e-13
    @test maximum(abs, SP) > 1e-3
end

@testset "The hierarchy filters H and nothing else, and refuses data of another grid" begin
    data = let cone = NullCone(12, 8)
        exact_on_cone(LinearizedBondi(; amplitude=1e-2, ν=0.8), 0.3, cone, SHAPE, MOTION)
    end
    plain, filtered = NullCone(12, 8; filter=nothing), NullCone(12, 8)
    a, b = solve(plain, data), solve(filtered, data)
    for f in (:β, :Q, :U, :W, :J)
        @test getfield(a, f) == getfield(b, f)
    end
    @test b.H == filter_cone(filtered, a.H, 2) != a.H
    @test b.β isa Array{Float64,3} && b.W isa Array{Float64,3}

    kw = boundary(data)
    @test_throws ArgumentError solve_cone(NullCone(12, 9), data.J; kw...)
    @test_throws ArgumentError solve_cone(plain, data.J; kw..., W=zeros(3, 3))
    @test_throws ArgumentError solve_cone(plain, data.J; kw..., R=-kw.R)
    sphere = ExtractionSphere(UNIT, 15.0, 8)
    worldtube = bondi_worldtube(sample(analytic_provider(KerrSchild(1.0), 0.0), sphere, 0.0))
    @test_throws ArgumentError solve_cone(plain, data.J, worldtube)
end
