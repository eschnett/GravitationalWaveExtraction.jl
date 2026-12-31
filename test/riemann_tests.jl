# What is compared with SpacetimeMetrics' Riemann or Ricci tensor: `Ψ₄` at finite radius, the
# Weyl scalars at scri⁺, and the metrics the other tests take for exact solutions.
#
# They are in one file for the compiler. The tensor, by automatic differentiation of the
# Christoffel symbols, costs a process a minute and 5 GB the first time, and next to nothing
# after that where the metric's type is hidden behind `OpaqueMetric`. Beside two other test
# processes that is more than the 8 GB a run may take on the laptop, so the file is the gate
# tier's.

using LinearAlgebra
using SpacetimeMetrics
using StaticArrays
using Test
using GravitationalWaveExtraction
using GravitationalWaveExtraction: curvature, evaluate, radial_triad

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

@testset "Ψ₄ of a boosted Kerr hole is the Riemann tensor's" begin
    # Guards every formula of `curvature`, the vacuum substitution and the
    # contraction: the hole spins, moves and is off the sphere's centre, so no term
    # vanishes by symmetry.
    t = 1.75
    s = second_kind(KERR, ExtractionSphere((0.5, -0.25, 1.0), 10.0, 6), t)
    err, size, scale, slice, bend, vacuum = zeros(6)
    for (jet, x, n) in zip(s.jets, s.sphere.points, s.sphere.normals)
        p = SVector(t, x...)
        full, _, riemann = by_riemann(KERR, p, n)
        err = max(err, abs(psi4(jet, n) - full))
        size, scale = max(size, abs(full)), max(scale, riemann)
        c = curvature(jet)
        K = ExtrinsicCurvature(KERR, p)
        slice, bend = max(slice, maximum(abs, c.K - K)), max(bend, maximum(abs, K))
        vacuum = max(vacuum, abs(dot(c.γu, c.E)), abs(dot(c.γu, c.B)))
    end
    @info "Ψ₄ of boosted Kerr" err size scale slice bend vacuum
    @test size > 1e-4                   # it is not a comparison of zeros
    @test err < 1e-15 * scale
    # To rounding of the extrinsic curvature's own size, as the other bounds here are of
    # theirs: `1e-17` outright held on arm64 (`2e-18`) and not on x86-64, where the first
    # gate on a cluster had `3.8e-17`.
    @test slice < 1e-14 * bend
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

@testset "The Weyl scalars are the Riemann tensor's: $name" for (name, metric, R, u0, u1, h, u,
                                                              scale, tol) in [
    ("a moving, displaced hole", boost(translate(KerrSchild(1e-4), SVector(0, 1.0, 0.3, 0.5)),
                                       SVector(0.2, 0.1, -0.15)),
     15.0, 0.0, 3.0, 0.25, -14.0, 1e-4, (3e-1, 1e-2, 1e-3, 5e-4, 5e-4)),
    ("the Teukolsky wave", TeukolskyWave(; amplitude=1e-4, width=1.0), 10.0, 4.0, 12.0, 0.05,
     0.8, 1e-4, (3e-3, 1e-3, 1e-3, 1e-3, 1e-3))]
    # Guards the tetrad, sign and factor of each, Ψ₁ and Ψ₀ above all, which no other exact
    # solution here has. To first order in the curvature the tetrad of scri⁺ is flat space's.
    l = 10
    sphere = ExtractionSphere((0, 0, 0), R, l)
    J = metric isa TeukolskyWave ? nothing :
        exact_J(exact_volume(Moving(metric, R), u0; lmax=14), NullCone(l, 8))
    (; w) = extract(metric, sphere, u0, u1, h; J, flatten=J !== nothing, n=8)
    k = findfirst(t -> abs(t - R - u) < 1e-9, w.t)
    ns = sphere.normals[2:3:end, 1:5:end]
    opaque = OpaqueMetric(metric)
    at(r) = map(ns) do n
        x = SVector(u + r, (r * n)...)
        flat_weyl(RiemannTensor(opaque, x), SpacetimeMetrics.metric(opaque, x), n)
    end
    a, b = at(500.0), at(1000.0)
    for (i, (q, s)) in enumerate((:psi0 => 2, :psi1 => 1, :psi2 => 0, :psi3 => -1, :psi4 => -2))
        # Without the term in 1/r.
        exact = @. 2 * 1000.0^(6 - i) * getindex(b, i) - 500.0^(6 - i) * getindex(a, i)
        ours = evaluate(sphere.grid, w[q][:, k], s)[2:3:end, 1:5:end]
        @info "$name, $q" largest(exact) / scale largest(ours - exact) / scale
        @test largest(ours - exact) < tol[i] * scale
        i in (1, 2, 3) && @test largest(exact) > 20tol[i] * scale
    end
end
