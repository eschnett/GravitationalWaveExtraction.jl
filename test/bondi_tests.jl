# The Bondi–Sachs data on the worldtube: against closed forms, against the null cone
# followed off the worldtube, their spin weights, and the two ways into them.

using AbstractSphericalHarmonics
using HDF5
using LinearAlgebra
using SpacetimeMetrics
using StaticArrays
using Test
using TreeWaveExtract
using TreeWaveExtract: bondi_point, dyad_vector, mode_matrix, null_metric, transform

isdefined(@__MODULE__, :OpaqueMetric) || include("helpers/opaque.jl")
isdefined(@__MODULE__, :TeukolskyWave) || include("helpers/teukolsky.jl")
include("helpers/bondi_solutions.jl")
include("helpers/null_cone.jl")

const FIELDS = keys(BONDI_QUANTITIES)
const ORIGIN = SVector(0.0, 0.0, 0.0)

direct(m, sphere, t) = bondi_worldtube(sample(analytic_provider(m, t), sphere, t))
by_modes(m, sphere, t; kw...) =
    bondi_worldtube(worldtube_modes(sample(analytic_provider(m, t), sphere, t)); kw...)
apart(a, b, f) = maximum(abs, getfield(a, f) - getfield(b, f))

# The largest error of each quantity of `bondi_exact` at retarded time `u`, and of
# `R` against the coordinate radius, which it is in every closed form.
function errors(b, m, u)
    R = b.sphere.radius
    exact = [bondi_exact(m, u, R, n) for n in b.sphere.normals]
    found = map(f -> maximum(abs, getfield(b, f) - getindex.(exact, f)),
                NamedTuple{keys(exact[1])}(keys(exact[1])))
    # With `R` constant on the worldtube its derivatives vanish, and `H` is `Hr`.
    return (; found..., H=maximum(abs, b.H - getindex.(exact, :Hr)),
            R=maximum(abs, b.R .- R), ∂uR=maximum(abs, b.∂uR), ðR=maximum(abs, b.ðR))
end

# A spinning, boosted hole off the centre of a small sphere: nothing vanishes.
const MOVING_HOLE =
    translate(boost(rotate(KerrSchild(1.0, 0.8), 0.3, 0.7, 0.2), SVector(0.3, 0.1, -0.2)),
              SVector(0.0, 1.0, -2.0, 0.5))
const NEAR = (SVector(0.5, -0.25, 1.0), 12.0)
const DISPLACED_GAUGE_WAVE = translate(gauge_wave(; u0=0.0), SVector(0.0, 1.0, 0.5, -1.0))

@testset "Schwarzschild at rest has J = β = U = 0, R = r and W = −2M/R²" begin
    # Guards the normalisation of the null generator and the sign of every term that
    # cancels: a generator scaled by the lapse gives a β, a wrong shift a U.
    for R in (3.0, 15.0, 100.0), path in (direct, by_modes)
        b = path(KerrSchild(1.0), ExtractionSphere(ORIGIN, R, 8), 0.7)
        @test maximum(abs, b.R .- R) < 1e-15 * R * 8
        @test maximum(abs, b.W .+ 2 / R^2) < 1e-15
        for f in (:β, :U, :J, :H, :Hr, :∂uR, :∂rβ, :∂rU, :∂rJ)
            @test maximum(abs, getfield(b, f)) < 5e-15
        end
        @test maximum(abs, b.ðR) < 5e-14 * R
        @test maximum(abs, b.Q) < 5e-14 * R
    end
    # On and inside the horizon there are no outgoing rays from the worldtube.
    @test_throws ArgumentError direct(KerrSchild(1.0), ExtractionSphere(ORIGIN, 1.9, 8), 0.0)
end

@testset "The rotating hole and the gauge wave have their closed forms" begin
    # Guards the sign of U against the shift's, the time dependence of the gauge in β
    # and W, and that the angles are those of the worldtube and not of the hole.
    for path in (direct, by_modes)
        b = path(rotating(; ω=0.1), ExtractionSphere(ORIGIN, 3.0, 8), 1.0)
        @test maximum(abs, b.U) ≈ 0.1
        @test maximum(errors(b, rotating(; ω=0.1), 1.0)) < 5e-14
        for mass in (0.0, 1.0)
            m = gauge_wave(; mass)
            b = path(m, ExtractionSphere(ORIGIN, 50.0, 8), 88.0)
            @test maximum(b.β) > 4e-3
            @test maximum(errors(b, m, 88.0)) < 2e-13
        end
    end
end

@testset "The linearised solution comes back, and its square with it" begin
    # Guards every quantity's amplitude, phase and angular dependence, and their radial
    # and time derivatives. The metric of the exact Bondi–Sachs form has to give its
    # own variables to rounding; the one that is linear in the amplitude differs from
    # the analytic ones at second order, and in the quantities of spin 2 at third: there
    # J = a/√(1 − |a|²), `a` the analytic J.
    sphere = ExtractionSphere(ORIGIN, 5.0, 16)
    t = 0.3
    for (m2, m3) in ((2, 3), (-1, 2), (0, 0))
        m = LinearizedBondi(; amplitude=1e-3, ν=0.8, m2, m3)
        @test maximum(errors(direct(m, sphere, t), m, t - 5)) < 1e-13
        @test maximum(errors(by_modes(m, sphere, t), m, t - 5)) < 1e-13
    end
    errs = map((1e-2, 1e-3, 1e-4)) do amplitude
        m = LinearizedBondi(; amplitude, ν=0.8, truncated=true)
        exact = LinearizedBondi(; amplitude, ν=0.8)
        errors(by_modes(m, sphere, t), exact, t - 5)
    end
    for f in keys(errs[1])
        ratio = f in (:J, :∂rJ, :H, :Hr) ? 1000 : 100
        @test errs[1][f] / errs[2][f] ≈ ratio rtol = 0.02
        @test errs[2][f] / errs[3][f] ≈ ratio rtol = 0.02
    end
    @test errs[2].J < 1e-9 && errs[2].β < 1e-7 && errs[2].U < 1e-6 && errs[2].W < 5e-6
    @test errs[2].Q < 5e-6 && errs[2].H < 1e-5
end

@testset "The linearised solution's news is that of its strain" begin
    # Guards the news step 7 is held to: the constants that are pure gauge drop out of
    # it, and where J vanishes at scri⁺ it is ∂_u of the 1/r part of J̄.
    n = SVector(0.48, -0.6, 0.64)
    u, ν = 0.4, 0.8
    none = (B2=0, C2a=0, C2b=0, B3=0, C3a=0, C3b=0)
    for k in ((B2=1.0 + 2im,), (C2a=1.0 + 2im,), (B3=1.0 + 2im,), (C3a=1.0 + 2im,))
        @test abs(news_exact(LinearizedBondi(; amplitude=1, ν, none..., k...), u, n)) < 1e-14
    end
    # Twice Barkett et al. (2020), Eqs. (139) and (140), conjugated.
    m = LinearizedBondi(; amplitude=1, ν, C2b=0.5, C3b=0.5im)
    θ, φ = acos(n[3]), atan(n[2], n[1])
    Z(l) = (sYlm(2, l, l, θ, φ) + (-1)^l * sYlm(2, l, -l, θ, φ)) / √2
    N = real(im * ν^3 * 0.5 * cis(ν * u)) / √24 * Z(2) +
        real(-ν^4 * 0.5im * cis(ν * u)) / √30 * Z(3)
    @test news_exact(m, u, n) ≈ 2 * conj(N) rtol = 1e-13
    flat = LinearizedBondi(; amplitude=1, ν, B2=0, B3=0, C2a=1.5, C2b=4.5 / ν^2, C3a=1.5,
                           C3b=-4.5im / ν^3)
    r = 1e6
    @test r * conj(bondi_exact(flat, u, r, n).Hr) ≈ news_exact(flat, u, n) rtol = 1e-8
end

@testset "The analytic worldtubes solve the vacuum equations" begin
    # Guards the misprinted coefficients of W for l = 3 (a wrong one leaves a Ricci
    # tensor of first order in the amplitude) and the Jacobians of the mapped metrics.
    x = SVector(0.3, 2.0, -3.0, 1.5)
    largest(m) = maximum(abs, RicciTensor(OpaqueMetric(m), x))
    for m in (bouncing(), rotating(), gauge_wave(; mass=1.0, u0=0.0), gauge_wave(; u0=0.0))
        @test largest(m) < 1e-15
    end
    none = (B2=0, C2a=0, C2b=0, B3=0, C3a=0, C3b=0)
    for k in ((B2=0.5im,), (C2a=1.5,), (C2b=0.5,), (B3=0.5im,), (C3a=1.5,), (C3b=0.5im,)),
        truncated in (true, false)
        ricci = [largest(LinearizedBondi(; amplitude, ν=0.8, truncated, none..., k...))
                 for amplitude in (1e-2, 1e-3, 1e-4)]
        @test ricci[1] / ricci[2] ≈ 100 rtol = 0.05
        @test ricci[2] / ricci[3] ≈ 100 rtol = 0.05
    end
end

@testset "The data are those of the null cone followed off the worldtube" begin
    # Guards every formula where no term vanishes, and the use of the vacuum equations
    # for ∂_λβ: the reference differences the pulled-back metric twice instead. With the
    # sign of Moxon et al. (2020), Eq. (52), ∂_rβ fails, and Q with it.
    for (m, (center, R), t, lmax) in ((MOVING_HOLE, NEAR, 0.5, 28),
                                      (bouncing(), (ORIGIN, 15.0), 7.0, 28),
                                      (DISPLACED_GAUGE_WAVE, (ORIGIN, 12.0), 12.5, 20))
        sphere = ExtractionSphere(center, R, lmax)
        b = direct(m, sphere, t)
        for ij in (CartesianIndex(10, 14), CartesianIndex(17, 30))
            θ, φ = ash_point_coord(sphere.grid, ij)
            exact = null_cone_bondi(m, center, R, t, θ, φ)
            @test Set(keys(exact)) == Set(FIELDS)
            for f in FIELDS
                tol = f in (:R, :ðR, :Q) ? 1e-13 : 1e-15
                @test abs(getfield(b, f)[ij] - exact[f]) < tol
            end
        end
    end
    sphere = ExtractionSphere(NEAR..., 28)
    b = direct(MOVING_HOLE, sphere, 0.5)
    @test maximum(abs, b.J) > 0.01 && maximum(abs, b.∂uR) > 0.01
    @test maximum(b.∂rβ) > 1e-5
end

@testset "The data satisfy the identities of their definitions" begin
    # Guards the fields against each other: the determinant condition, Moxon et al.
    # (2020), Eq. (58), and the two time derivatives of J.
    for (m, sphere, t) in ((MOVING_HOLE, ExtractionSphere(NEAR..., 24), 0.5),
                           (bouncing(), ExtractionSphere(ORIGIN, 15.0, 24), 7.0),
                           (rotating(MOVING_HOLE), ExtractionSphere(NEAR..., 24), 0.5))
        s = sample(analytic_provider(m, t), sphere, t)
        b = bondi_worldtube(s)
        K = map(b.R, s.values, sphere.normals) do R, v, n
            γ = v.g[SVector(2, 3, 4), SVector(2, 3, 4)]
            d = dyad_vector(n)
            real(transpose(d) * γ * conj(d)) * sphere.radius^2 / 2R^2
        end
        @test maximum(abs, K .^ 2 .- 1 .- abs2.(b.J)) < 1e-14
        ∂rU = @. exp(2b.β) / b.R^2 * (K * b.Q - b.J * conj(b.Q))
        @test maximum(abs, ∂rU - b.∂rU) < 1e-16
        @test maximum(abs, b.H - b.∂uR .* b.∂rJ - b.Hr) < 1e-17
        # ∂_uR against the radius a little later and earlier.
        h = 1e-4
        ∂uR = (direct(m, sphere, t + h).R - direct(m, sphere, t - h).R) / 2h
        @test maximum(abs, ∂uR - b.∂uR) < 1e-9
        ∂uJ = (direct(m, sphere, t + h).J - direct(m, sphere, t - h).J) / 2h
        @test maximum(abs, ∂uJ - b.H) < 1e-10
    end
end

@testset "Every quantity has its spin weight under a rotation of the dyad" begin
    # Guards a stated weight that is wrong, which no transform notices, and a formula
    # that mixes weights.
    sphere = ExtractionSphere(NEAR..., 16)
    s = sample(analytic_provider(MOVING_HOLE, 0.5), sphere, 0.5)
    ðR = direct(MOVING_HOLE, sphere, 0.5).ðR
    zs = null_metric.(s.jets, sphere.normals, dyad_vector.(sphere.normals), sphere.radius)
    ð∂λR = TreeWaveExtract.eth(sphere.grid, getfield.(zs, :∂λR), 0)
    for ij in (CartesianIndex(3, 5), CartesianIndex(9, 20), CartesianIndex(17, 1))
        n = sphere.normals[ij]
        before = bondi_point(zs[ij], ðR[ij], ð∂λR[ij])
        for ψ in (0.4, 2.1)
            c = cis(ψ)
            z = null_metric(s.jets[ij], n, c * dyad_vector(n), sphere.radius)
            after = bondi_point(z, c * ðR[ij], c * ð∂λR[ij])
            for (k, f) in enumerate(FIELDS)
                @test abs(after[k] - cis(BONDI_QUANTITIES[f] * ψ) * before[k]) < 2e-14
            end
        end
    end
end

@testset "A rotated sphere grid gives the same modes after rotating back" begin
    # Guards a dependence on the grid's axis, by the poles or by the dyad there, and the
    # weights once more: the rotated metric's fields at the rotated points differ by the
    # phase between the two dyads. What is left is the resolution's, and converges.
    hole = translate(MOVING_HOLE, SVector(0.0, -0.5, 0.25, -1.0))
    turned = rotate(hole, 0.9, 1.3, -0.4)
    Rot = turned.R[SVector(2, 3, 4), SVector(2, 3, 4)]
    errs = map((12, 20, 28)) do lmax
        sphere = ExtractionSphere(ORIGIN, 12.0, lmax)
        a, b = by_modes(hole, sphere, 0.5), by_modes(turned, sphere, 0.5)
        @test maximum(abs, bondi_modes(a, :J) - bondi_modes(b, :J)) > 1e-3
        ns = [Rot * n for n in vec(sphere.normals)]
        θ, φ = acos.(getindex.(ns, 3)), [atan(n[2], n[1]) for n in ns]
        # m(Rn) = e^{iχ} R m(n).
        phase = [sum(dyad_vector(n′) .* conj(Rot * dyad_vector(n))) / 2
                 for (n′, n) in zip(ns, sphere.normals)]
        @test all(p -> abs(p) ≈ 1, phase)
        evaluation = [mode_matrix(s, lmax, θ, φ) for s in 0:2]
        map(BONDI_QUANTITIES, NamedTuple{FIELDS}(FIELDS)) do s, f
            back = evaluation[s + 1] * bondi_modes(b, f) .* phase .^ (-s)
            modes = transform(sphere.grid, reshape(back, size(sphere.points)), s)
            maximum(abs, modes - bondi_modes(a, f))
        end
    end
    for f in FIELDS
        @test errs[2][f] < errs[1][f] / 500
        @test errs[3][f] < errs[2][f] / 500
        @test errs[3][f] < (f === :Q ? 5e-12 : 2e-13)
    end
end

@testset "The way through the modes converges to the provider's" begin
    # Guards the angular derivatives taken from the modes, their sign and factor of R,
    # which the provider's own ∂_i g does not need.
    for (m, (center, R), t) in ((MOVING_HOLE, NEAR, 0.5), (bouncing(), (ORIGIN, 15.0), 7.0))
        errs = map((8, 12, 16, 20, 24)) do lmax
            sphere = ExtractionSphere(center, R, lmax)
            a, b = by_modes(m, sphere, t), direct(m, sphere, t)
            maximum(f -> apart(a, b, f), FIELDS)
        end
        for k in 1:4
            @test errs[k + 1] < errs[k] / 10 || errs[k + 1] < 1e-12
        end
        @test errs[end] < 5e-11
    end
    # On a finer grid the modes are the same metric's.
    sphere = ExtractionSphere(NEAR..., 24)
    fine = by_modes(MOVING_HOLE, sphere, 0.5; lmax=32)
    @test lastindex(fine.R, 1) == 33
    exact = direct(MOVING_HOLE, ExtractionSphere(NEAR..., 32), 0.5)
    @test maximum(f -> apart(fine, exact, f), FIELDS) < 5e-11
    @test_throws ArgumentError by_modes(MOVING_HOLE, sphere, 0.5; lmax=20)
    @test_throws ArgumentError bondi_modes(fine, :V)
end

@testset "The Teukolsky wave's J̄ is its strain at the worldtube" begin
    # Guards J's conjugation and sign against the package's strain h₊ − i h×: in the
    # transverse-traceless gauge the two are equal to first order at any radius. All the
    # other modes are of second order.
    sphere = ExtractionSphere(ORIGIN, 4.0, 12)
    errs = map((1e-2, 1e-3, 1e-4)) do a
        s = sample(analytic_provider(TeukolskyWave(; amplitude=a, width=1.0), 4.3), sphere, 4.3)
        b = bondi_worldtube(worldtube_modes(s))
        h = map(s.values, sphere.normals) do v, n
            m̄ = conj(-dyad_vector(n)) / √2
            transpose(m̄) * (v.g[SVector(2, 3, 4), SVector(2, 3, 4)] - I) * m̄
        end
        others = maximum(abs(bondi_modes(b, f)[k])
                         for f in (:J, :β, :U, :W) for k in 1:169 if k != 7)
        maximum(abs, conj(b.J) - h) / a^2, maximum(abs, h) / a, others / a^2
    end
    @test errs[1][2] > 0.09
    # The coefficient of a², up to the third order, which is relative to it of order a.
    @test errs[1][1] ≈ errs[2][1] rtol = 0.05
    @test errs[2][1] ≈ errs[3][1] rtol = 0.005
    @test errs[1][3] ≈ errs[2][3] rtol = 0.05
    @test errs[2][3] ≈ errs[3][3] rtol = 0.005
end

module BondiScripts
include("../scripts/compare_bondi.jl")
end

@testset "SpECTRE's Bondi–Sachs file is read, from a file in its layout" begin
    # Guards the comparison before there is a file of SpECTRE's: with m ≥ 0 only for the
    # real fields, and a known error in one quantity.
    mktempdir() do dir
        sphere = ExtractionSphere(NEAR..., 10)
        worldtube, bondi = joinpath(dir, "w.h5"), joinpath(dir, "BondiCceR0012.h5")
        times = [0.5, 0.75, 1.0]
        ws = [worldtube_modes(sample(analytic_provider(MOVING_HOLE, t), sphere, t))
              for t in times]
        open_worldtube(file -> foreach(w -> push!(file, w), ws), worldtube, sphere)
        bs = bondi_worldtube.(ws)
        h5open(bondi, "w") do h5
            for (name, f) in BondiScripts.SPECTRE_BONDI
                real_field = BONDI_QUANTITIES[f] == 0
                legend, rows = ["Time"], [[t] for t in times]
                for l in 0:8, m in (real_field ? 0 : -l):l
                    c = [bondi_modes(b, f)[l^2 + l + m + 1] for b in bs]
                    f === :U && l == 2 && m == 1 && (c .+= 1e-3im)
                    push!(legend, "Re($l,$m)")
                    push!.(rows, real.(c))
                    (real_field && m == 0) && continue
                    push!(legend, "Im($l,$m)")
                    push!.(rows, imag.(c))
                end
                h5["$name.dat"] = stack(rows)
                attributes(h5["$name.dat"])["Legend"] = legend
            end
        end
        result = BondiScripts.compare_bondi(worldtube, bondi)
        @test length(result) == 9
        for (f, r) in result
            @test r.times == 3 && r.size > 0
            @test isapprox(r.difference, f === :U ? 1e-3 : 0; atol=1e-13)
        end
    end
end
