# `Ψ₄` at finite radius: pointwise against SpacetimeMetrics' Riemann tensor, its sign
# and its modes against the Teukolsky wave, and what the sphere has to resolve.
#
# The package forms `Ψ₄` from the slice's `E` and `B` and the vacuum equations.
# The references share neither: one is the contraction of the four-dimensional
# Riemann tensor, by automatic differentiation of the Christoffel symbols, and the
# other the wave's own radial functions, differentiated by hand below.

using LinearAlgebra
using SpacetimeMetrics
using StaticArrays
using Test
using TreeWaveExtract
using TreeWaveExtract: curvature, radial_triad, transform

isdefined(@__MODULE__, :OpaqueMetric) || include("helpers/opaque.jl")
include("helpers/teukolsky.jl")

const WAVE_WIDTH = 1.0
wave(a) = OpaqueMetric(TeukolskyWave(; amplitude=a, width=WAVE_WIDTH))
second_kind(m, sphere, t) = sample(analytic_provider(m, t; order=2), sphere, t)
mode(modes, l, m) = modes[l^2 + l + m + 1]
modes_except(modes, lms...) =
    [modes[l^2 + l + m + 1] for l in 0:(isqrt(length(modes)) - 1) for m in (-l):l
     if (l, m) ∉ lms]

# The null vectors `k` and `m̄` as spacetime vectors.
function null_vectors(m, x, n; tetrad=:coordinate)
    α, β, γ = adm_decompose(m, x)
    er, eθ, eφ = radial_triad(γ, n; tetrad)
    k = SVector(1 / α, (-β / α - er)...) / √2
    m̄ = SVector(0, (eθ - im * eφ)...) / √2
    return k, m̄
end

# `C_abcd k^a m̄^b k^c m̄^d`, `R_ab m̄^a m̄^b` and the size of the Riemann tensor. The
# Weyl and the Riemann tensor have the same contraction: they differ by terms with
# g(k, k), g(k, m̄) or g(m̄, m̄), which vanish, in vacuum or not.
function by_riemann(m, x, n; tetrad=:coordinate)
    k, m̄ = null_vectors(m, x, n; tetrad)
    Rm = RiemannTensor(m, x)
    kl = metric(m, x) * k
    full = sum(kl[a] * Rm[a, b, c, d] * m̄[b] * k[c] * m̄[d]
               for a in 1:4, b in 1:4, c in 1:4, d in 1:4)
    ricci = sum(Rm[c, a, c, b] * m̄[a] * m̄[b] for a in 1:4, b in 1:4, c in 1:4)
    return full, ricci, maximum(abs, Rm)
end

# F⁽ⁿ⁾ of the wave's F(x) = (a λ⁵/24)(x/λ) e^{−x²/λ²} = −(a λ⁶/48) d/dx e^{−x²/λ²}.
function profile(n, x, a, λ)
    u = x / λ
    h0, h1 = 1.0, 2u
    for k in 1:n
        h0, h1 = h1, 2u * h1 - 2k * h0
    end
    return a / 48 * λ^(5 - n) * (-1)^n * h1 * exp(-u^2)
end

# The wave's `Ψ₄/sin²θ`, exact to first order in the amplitude at any radius. In the
# transverse-traceless gauge `E_ij = −½ ∂_t² h_ij` and `K_ij = −½ ∂_t h_ij`, and with
# `h₊ = 3 sin²θ D`, `D = C − A/2` and `h_rθ = −3 sinθ cosθ B` in the orthonormal frame,
#
#     Ψ₄ = −½ ḧ₊ + ½ (∂_r + 1/r) ḣ₊ − (3 sin²θ/4r) Ḃ.
function analytic_psi4(t, r, a, λ)
    # The terms c [F⁽ⁿ⁾(t − r) + s F⁽ⁿ⁾(t + r)]/rᵖ, written out again here.
    A = ((3, 2, 3, -1), (9, 1, 4, 1), (9, 0, 5, -1))
    B = ((-1, 3, 2, 1), (-3, 2, 3, -1), (-6, 1, 4, 1), (-6, 0, 5, -1))
    C = ((1 / 4, 4, 1, -1), (1 / 2, 3, 2, 1), (9 / 4, 2, 3, -1), (21 / 4, 1, 4, 1),
         (21 / 4, 0, 5, -1))
    F(n, x) = profile(n, x, a, λ)
    dt(X, k) = sum(c * (F(n + k, t - r) + s * F(n + k, t + r)) / r^p for (c, n, p, s) in X)
    drdt(X) = sum(c * (-F(n + 2, t - r) + s * F(n + 2, t + r)) / r^p -
                  p * c * (F(n + 1, t - r) + s * F(n + 1, t + r)) / r^(p + 1)
                  for (c, n, p, s) in X)
    D(f) = f(C) - f(A) / 2
    return 3 / 2 * (-D(X -> dt(X, 2)) + D(drdt) + D(X -> dt(X, 1)) / r) -
           3 / 4 * dt(B, 1) / r
end
const SIN2 = sqrt(32π / 15)     # sin²θ = SIN2 ₋₂Y₂₀

@testset "The triad is orthonormal, right-handed and of spin −2's phase" begin
    # Guards the tetrad: a left-handed triad gives conj(Ψ₄) for the magnetic part,
    # and e_θ with the wrong sign is a wrong dyad for the harmonics.
    γ = SMatrix{3,3}(1.3, 0.1, -0.2, 0.1, 0.9, 0.15, -0.2, 0.15, 1.1)
    for n in ExtractionSphere((0, 0, 0), 1.0, 4).normals
        er, eθ, eφ = radial_triad(γ, n)
        e = hcat(er, eθ, eφ)
        @test e' * γ * e ≈ I atol = 1e-15
        @test det(e) > 0
        θ, φ = acos(n[3]), atan(n[2], n[1])
        er, eθ, eφ = radial_triad(one(γ), n)
        @test er ≈ n atol = 1e-15
        @test eθ ≈ SVector(cos(θ) * cos(φ), cos(θ) * sin(φ), -sin(θ)) atol = 1e-15
        @test eφ ≈ SVector(-sin(φ), cos(φ), 0) atol = 1e-15
    end
end

const KERR = OpaqueMetric(
    translate(boost(rotate(KerrSchild(1.0, 0.8), 0.3, 0.7, 0.2), SVector(0.3, 0.1, -0.2)),
              SVector(0.0, 1.0, -2.0, 0.5)))

@testset "Ψ₄ of a boosted Kerr hole is the Riemann tensor's" begin
    # Guards every formula of `curvature`, the vacuum substitution and the
    # contraction: the hole spins, moves and is off the sphere's centre, so no term
    # vanishes by symmetry.
    t = 1.75
    s = second_kind(KERR, ExtractionSphere((0.5, -0.25, 1.0), 10.0, 6), t)
    err, size, scale, slice, vacuum = zeros(5)
    for (jet, x, n) in zip(s.jets, s.sphere.points, s.sphere.normals)
        p = SVector(t, x...)
        full, _, riemann = by_riemann(KERR, p, n)
        err = max(err, abs(psi4(jet, n) - full))
        size, scale = max(size, abs(full)), max(scale, riemann)
        c = curvature(jet)
        slice = max(slice, maximum(abs, c.K - ExtrinsicCurvature(KERR, p)))
        vacuum = max(vacuum, abs(dot(c.γu, c.E)), abs(dot(c.γu, c.B)))
    end
    @info "Ψ₄ of boosted Kerr" err size scale slice vacuum
    @test size > 1e-4                   # it is not a comparison of zeros
    @test err < 1e-15 * scale
    @test slice < 1e-17
    @test vacuum < 1e-14 * scale        # E and B are traceless in vacuum
end

@testset "On a metric that is not vacuum Ψ₄ is off by half its Ricci tensor" begin
    # Guards the vacuum substitution, by stating what it costs. The Teukolsky wave
    # solves the vacuum equations to first order in its amplitude, and by the Gauss
    # equation the two forms differ by ½ R_ab m̄^a m̄^b, of second order, exactly.
    sphere = ExtractionSphere((0, 0, 0), 4.0, 4)
    t = 3.6
    rows = map((1e-1, 1e-2, 1e-3)) do a
        m = wave(a)
        s = second_kind(m, sphere, t)
        size, off, rest = zeros(3)
        for (jet, x, n) in zip(s.jets, sphere.points, sphere.normals)
            full, ricci, _ = by_riemann(m, SVector(t, x...), n)
            P = psi4(jet, n)
            size, off = max(size, abs(P)), max(off, abs(P - full))
            rest = max(rest, abs(P - full - ricci / 2))
        end
        @info "Ψ₄ of the Teukolsky wave against Riemann" a size off rest
        (; size, off, rest)
    end
    for k in 1:3
        @test rows[k].rest < 1e-14 * rows[k].size
    end
    for k in 1:2
        @test rows[k].off / rows[k + 1].off ≈ 100 rtol = 5e-3
        @test rows[k].size / rows[k + 1].size ≈ 10 rtol = 5e-3
    end
end

@testset "The Teukolsky wave has its (2, 0) mode and no other" begin
    # Guards the sign, the normalisation, the factor R and the spin weight of the
    # transform. The analytic mode is exact in the radius and of first order in the
    # amplitude, so what is left has to fall as its square; the wave is
    # axisymmetric and even, so the m ≠ 0 and odd modes are zero but for rounding.
    R = 4.0
    sphere = ExtractionSphere((0, 0, 0), R, 12)
    errs = map((1e-3, 1e-4, 1e-5)) do a
        main, even, zero_ = 0.0, 0.0, 0.0
        for t in (2.8, 3.6, 4.5)
            p = psi4_modes(second_kind(wave(a), sphere, t))
            @test (p.t, p.radius, p.lmax, length(p.modes)) == (t, R, 8, 81)
            exact = SIN2 * R * analytic_psi4(t, R, a, WAVE_WIDTH)
            @test abs(exact) > 0.1a
            main = max(main, abs(mode(p.modes, 2, 0) - exact) / a)
            even = max(even, maximum(l -> abs(mode(p.modes, l, 0)), (4, 6, 8)) / a)
            zero_ = max(zero_, maximum(abs, modes_except(p.modes, (2, 0), (4, 0), (6, 0),
                                                         (8, 0))) / a)
        end
        @info "modes of R Ψ₄ over the amplitude" a main even zero_
        (; main, even, zero_)
    end
    for k in 1:2
        @test errs[k].main / errs[k + 1].main ≈ 10 rtol = 0.01
        @test errs[k].even / errs[k + 1].even ≈ 10 rtol = 0.01
    end
    @test all(e -> e.zero_ < 1e-13, errs)
end

@testset "Ψ₄ is −∂_t² (h₊ − i h×) far out" begin
    # Guards the convention against the wave's strain, read off the metric itself and
    # differenced in time: r h = ¾ sin²θ F⁗(t − r) is its limit, positive where F⁗ is.
    a = 1e-6
    errs = map((5.0, 10.0, 20.0, 40.0, 80.0)) do R
        sphere = ExtractionSphere((0, 0, 0), R, 8)
        maximum((-0.9, 0.0, 0.4)) do u
            t = R + u
            strain(t) = map(sphere.points, sphere.normals) do x, n
                h = metric(wave(1.0), SVector(t, x...))[2:4, 2:4] - I
                _, eθ, eφ = radial_triad(one(SMatrix{3,3,Float64}), n)
                R * ((eθ' * h * eθ - eφ' * h * eφ) / 2 - im * (eθ' * h * eφ))
            end
            δ = 5e-3
            ḧ = a * (-strain(t + 2δ) + 16strain(t + δ) - 30strain(t) + 16strain(t - δ) -
                     strain(t - 2δ)) / 12δ^2
            hlm = mode(transform(sphere.grid, complex.(strain(t)), -2), 2, 0)
            @test abs(hlm - SIN2 * 3 / 4 * profile(4, u, 1.0, 1.0)) < 2 / R
            p = psi4_modes(second_kind(wave(a), sphere, t))
            abs(mode(p.modes, 2, 0) + mode(transform(sphere.grid, ḧ, -2), 2, 0)) / a
        end
    end
    @info "R Ψ₄ + ∂_t² (R h) over the amplitude, R = 5, 10, …, 80" repr(errs)
    # Both sides have the same finite-radius terms down to R⁻⁴; at R = 80 the
    # difference in time and the square of the amplitude are left.
    for k in 1:3
        @test errs[k] / errs[k + 1] ≈ 16 rtol = 0.15
    end
    @test errs[5] < 1e-7
end

@testset "The Teukolsky wave radiates its closed-form energy" begin
    # Guards the whole chain, provider to integral, and the 16π against the wave's own
    # strain: ∮|∂_t(r h)|² = (9/16)(32π/15) F⁽⁵⁾², and
    # ∫F⁽⁵⁾² = (a/48)² λ √(π/2) 11!!.
    a = 1e-5
    exact = 3 / 40 * (a / 48)^2 * WAVE_WIDTH * sqrt(π / 2) * 10395
    errs = map((10.0, 20.0, 40.0)) do R
        sphere = ExtractionSphere((0, 0, 0), R, 8)
        at(t) = psi4_modes(second_kind(wave(a), sphere, t))
        ts = (R - 6):(1 / 64):(R + 6)
        r = RadiatedIntegrals(at(first(ts)))
        foreach(t -> push!(r, at(t)), ts[2:end])
        @test norm(r.momentum) < 1e-12 * exact && norm(r.angular_momentum) < 1e-12 * exact
        r.energy / exact - 1
    end
    @info "the wave's radiated energy, relative errors at R = 10, 20, 40" exact / a^2 errs
    # What depends on the radius falls as 1/R²; the rest, 5·10⁻⁴, is the time step's.
    @test (errs[1] - errs[2]) / (errs[2] - errs[3]) ≈ 4 rtol = 0.02
    @test abs(errs[3]) < 1e-3
end

@testset "A rotated wave has the rotated modes" begin
    # Guards the magnetic part and the m ≠ 0 modes, which the wave about its own
    # axis has none of: with e_φ → −e_φ everything above still passes. Tilted by
    # (α, β), the mode m has the factor √(4π/5) conj(Y₂ₘ(β, α)).
    a, R, t, α, β = 1e-5, 4.0, 3.6, 0.4, 1.1
    tilted = OpaqueMetric(rotate(TeukolskyWave(; amplitude=a, width=WAVE_WIDTH), α, β, 0.0))
    p = psi4_modes(second_kind(tilted, ExtractionSphere((0, 0, 0), R, 12), t))
    exact = SIN2 * R * analytic_psi4(t, R, a, WAVE_WIDTH)
    Y2 = (sqrt(15 / 32π) * sin(β)^2 * cis(-2α), sqrt(15 / 8π) * sin(β) * cos(β) * cis(-α),
          sqrt(5 / 16π) * (3cos(β)^2 - 1), -sqrt(15 / 8π) * sin(β) * cos(β) * cis(α),
          sqrt(15 / 32π) * sin(β)^2 * cis(2α))
    err = maximum(m -> abs(mode(p.modes, 2, m) - exact * sqrt(4π / 5) * conj(Y2[m + 3])) / a,
                  -2:2)
    @info "the tilted wave's l = 2 modes" err abs(exact) / a
    @test err < 1e-4
end

@testset "The reported modes converge in the sphere's lmax, not their own" begin
    # Guards the choice of transforming at the sphere's lmax and cutting: what the
    # sphere does not resolve is aliased into every reported mode. The hole is 2.3
    # off the centre of a sphere of radius 10.
    at(L) = psi4_modes(second_kind(KERR, ExtractionSphere((0, 0, 0), 10.0, L), 0.0)).modes
    exact = at(40)
    errs = [maximum(abs, at(L) - exact) for L in 8:4:28]
    @info "error of the modes l ≤ 8 at lmax = 8, 12, …, 28" maximum(abs, exact) repr(errs)
    @test all(k -> errs[k + 1] < max(errs[k] / 50, 1e-17), 1:5)
    @test errs[end] < 1e-17
    p = psi4_modes(second_kind(KERR, ExtractionSphere((0, 0, 0), 10.0, 12), 0.0); lmax=4)
    @test length(p.modes) == 25 && all(iszero, p.modes[1:4])
end

@testset "What Ψ₄ cannot be formed from is refused" begin
    # Guards against a first-kind provider's sample, whose missing second
    # derivatives would otherwise be a MethodError deep inside.
    sphere = ExtractionSphere((0, 0, 0), 10.0, 6)
    @test_throws ArgumentError psi4(sample(analytic_provider(KerrSchild(1.0), 0.0), sphere, 0.0))
    s = second_kind(KERR, sphere, 0.0)
    @test_throws ArgumentError psi4_modes(s)            # lmax = 8 from a sphere of 6
    @test_throws ArgumentError psi4_modes(s; lmax=1)
    @test_throws ArgumentError Psi4Modes(0.0, 10.0, 8, zeros(ComplexF64, 80))
end

# The rest is about the second tetrad, `tetrad = :normal`, whose `e_r` is the unit
# normal of the coordinate sphere.

@testset "The normal-based triad is the sphere's normal and an orthonormal tangent frame" begin
    # Guards what the option is for: an `e_r` with its index not raised, or an `e_θ`
    # left as the default's, is orthonormal in flat space only or not tangent to the
    # sphere. The default's `e_r` has to fail the same check, or it says nothing.
    γ = SMatrix{3,3}(1.3, 0.1, -0.2, 0.1, 0.9, 0.15, -0.2, 0.15, 1.1)
    ortho, normal, tangent, default = zeros(4)
    for n in ExtractionSphere((0, 0, 0), 1.0, 4).normals
        er, eθ, eφ = radial_triad(γ, n; tetrad=:normal)
        e = hcat(er, eθ, eφ)
        ortho = max(ortho, maximum(abs, e' * γ * e - I))
        @test det(e) > 0
        @test dot(n, er) > 0
        θ, φ = acos(n[3]), atan(n[2], n[1])
        ∂θ = SVector(cos(θ) * cos(φ), cos(θ) * sin(φ), -sin(θ))
        ∂φ = SVector(-sin(θ) * sin(φ), sin(θ) * cos(φ), 0)
        normal = max(normal, abs(dot(er, γ * ∂θ)), abs(dot(er, γ * ∂φ)))
        tangent = max(tangent, abs(sum(n .* (eθ + im * eφ))))
        # The spin phase: `e_φ` is the default's, along ∂_φ.
        c = radial_triad(γ, n)
        @test c[3] == eφ
        @test dot(eθ, γ * c[2]) > 0
        default = max(default, abs(dot(c[1], γ * ∂θ)))
    end
    @info "the normal-based triad" ortho normal tangent default
    @test ortho < 1e-15
    @test normal < 1e-15
    @test tangent < 1e-15
    @test default > 0.1
end

@testset "Ψ₄ with the normal-based tetrad is the Riemann tensor's" begin
    # Guards the contraction with the other triad: `(E − i B)(m̄, m̄)` stands for the
    # Weyl tensor with `k` and `m̄` only if `e_r` is orthogonal to `m̄` and the triad is
    # right-handed. The sphere and the hole are those of the default's test.
    t = 1.75
    s = second_kind(KERR, ExtractionSphere((0.5, -0.25, 1.0), 10.0, 6), t)
    err, size, scale, apart = zeros(4)
    for (jet, x, n) in zip(s.jets, s.sphere.points, s.sphere.normals)
        full, _, riemann = by_riemann(KERR, SVector(t, x...), n; tetrad=:normal)
        P = psi4(jet, n; tetrad=:normal)
        err = max(err, abs(P - full))
        size, scale = max(size, abs(full)), max(scale, riemann)
        apart = max(apart, abs(P - psi4(jet, n)))
    end
    @info "Ψ₄ of boosted Kerr, normal-based" err size scale apart
    @test size > 1e-4
    @test apart > 1e-5                  # it is not the default again
    @test err < 1e-15 * scale
end

@testset "The tetrads agree where the radius is orthogonal to the sphere" begin
    # Guards the claim of when the choice does not matter, `γ_rθ = γ_rφ = 0`. `Ψ₄`
    # itself vanishes on both metrics, so the triads are compared too.
    for (name, m) in ("Minkowski" => Minkowski(), "Schwarzschild" => KerrSchild(1.0, 0.0))
        s = second_kind(OpaqueMetric(m), ExtractionSphere((0, 0, 0), 5.0, 6), 0.0)
        triads = maximum(zip(s.jets, s.sphere.normals)) do (jet, n)
            γ = curvature(jet).γ
            maximum(maximum.(abs, radial_triad(γ, n) .- radial_triad(γ, n; tetrad=:normal)))
        end
        Ψ = maximum(abs, psi4(s) - psi4(s; tetrad=:normal))
        @info "the tetrads on $name" triads Ψ
        @test triads < 2e-15
        @test Ψ < 1e-16
    end
end

@testset "Between the tetrads Ψ₄ of a hole differs by a known power of the radius" begin
    # Guards the number `CODE.md` gives for what the choice is worth. The tilt between
    # the two `e_r` and the component of the curvature it brings in fall by `n` powers
    # together: 7 for a spin, 6 for a displacement, 4 for a boost, against 5, 5 and 3 of
    # `Ψ₄` itself.
    cases = (("spinning", KerrSchild(1.0, 0.8), 7, 5),
             ("displaced", translate(KerrSchild(1.0, 0.0), SVector(0.0, 1.0, -2.0, 0.5)), 6, 5),
             ("boosted", boost(KerrSchild(1.0, 0.0), SVector(0.3, 0.1, -0.2)), 4, 3))
    for (name, m, n, nΨ) in cases
        rows = map((40.0, 80.0, 160.0, 320.0)) do R
            s = second_kind(OpaqueMetric(m), ExtractionSphere((0, 0, 0), R, 6), 0.0)
            Ψ = psi4(s)
            (maximum(abs, Ψ - psi4(s; tetrad=:normal)), maximum(abs, Ψ))
        end
        diff, size = first.(rows), last.(rows)
        rate(q) = [log2(q[k] / q[k + 1]) for k in 1:3]
        @info "Ψ₄ of a $name hole, R = 40, 80, 160, 320" repr(diff) repr(diff ./ size) repr(
            rate(diff)) repr(rate(size))
        @test all(≈(n; atol=0.05), rate(diff))
        @test all(≈(nΨ; atol=0.1), rate(size))
    end
end

@testset "On the Teukolsky wave the tetrads differ at second order in the amplitude" begin
    # Guards the convention: both the tilt and the curvature are of first order there,
    # so a phase, a sign or a factor between the two would show at first order.
    sphere = ExtractionSphere((0, 0, 0), 4.0, 12)
    diffs = map((1e-3, 1e-4, 1e-5)) do a
        s = second_kind(wave(a), sphere, 3.6)
        c, n = psi4_modes(s), psi4_modes(s; tetrad=:normal)
        abs(mode(n.modes, 2, 0) - mode(c.modes, 2, 0)) / a^2
    end
    @info "the (2, 0) modes' difference over the amplitude squared" diffs
    @test all(<(3e-4), diffs)
    @test diffs[1] ≈ diffs[2] rtol = 1e-3
    @test diffs[2] ≈ diffs[3] rtol = 1e-3
end

@testset "With either tetrad Ψ₄ is −∂_t² (h₊ − i h×) far out" begin
    # Guards the option's sign and phase against the strain, as the default's are above.
    # The step in time is half of that test's: with it the differences' own error, 1e-8,
    # is a third of what is left at R = 40.
    a, u, δ = 1e-6, 0.4, 2.5e-3
    errs = map((5.0, 10.0, 20.0, 40.0)) do R
        sphere = ExtractionSphere((0, 0, 0), R, 8)
        strain(t) = map(sphere.points, sphere.normals) do x, n
            h = metric(wave(1.0), SVector(t, x...))[2:4, 2:4] - I
            _, eθ, eφ = radial_triad(one(SMatrix{3,3,Float64}), n)
            R * ((eθ' * h * eθ - eφ' * h * eφ) / 2 - im * (eθ' * h * eφ))
        end
        t = R + u
        ḧ = (-strain(t + 2δ) + 16strain(t + δ) - 30strain(t) + 16strain(t - δ) -
             strain(t - 2δ)) / 12δ^2
        s = second_kind(wave(a), sphere, t)
        map((:coordinate, :normal)) do tetrad
            maximum(abs, R * psi4(s; tetrad) / a + ḧ)
        end
    end
    @info "R Ψ₄ + ∂_t² (R h) over the amplitude, R = 5, 10, 20, 40" repr(first.(errs)) repr(
        last.(errs))
    for tetrad in 1:2, k in 1:3
        @test errs[k][tetrad] / errs[k + 1][tetrad] ≈ 16 rtol = 0.02
    end
end

@testset "The tetrad is :coordinate unless it is asked for, and a wrong name is refused" begin
    # Guards the callers that do not name one, and against a misspelt name giving the
    # default's `Ψ₄` in silence.
    s = second_kind(KERR, ExtractionSphere((0, 0, 0), 10.0, 6), 0.0)
    n = first(s.sphere.normals)
    @test psi4(s) == psi4(s; tetrad=:coordinate) != psi4(s; tetrad=:normal)
    @test psi4_modes(s; lmax=6).modes == psi4_modes(s; lmax=6, tetrad=:coordinate).modes
    γ = curvature(first(s.jets)).γ
    for f in (() -> radial_triad(γ, n; tetrad=:sphere),
              () -> psi4(first(s.jets), n; tetrad=:sphere), () -> psi4(s; tetrad=:sphere),
              () -> psi4_modes(s; lmax=6, tetrad=:sphere))
        @test_throws ArgumentError f()
        @test_throws [":coordinate", ":normal"] f()
    end
end
