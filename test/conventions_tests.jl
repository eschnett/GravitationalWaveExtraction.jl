# What CODE.md's "Conventions" states about the spin-weighted harmonics, `ð`,
# the dyad and the Bondi–Sachs scalars, checked numerically. No Einstein
# equations are involved.

using AbstractSphericalHarmonics
using LinearAlgebra: det
using Test
using GravitationalWaveExtraction

# Derivatives by second-order central differences in BigFloat: with a step of
# 1e-20 their error is about 1e-40, far below Float64's rounding.
const FD_STEP = big"1e-20"
ddθ(f, θ, φ) = (f(θ + FD_STEP, φ) - f(θ - FD_STEP, φ)) / (2 * FD_STEP)
ddφ(f, θ, φ) = (f(θ, φ + FD_STEP) - f(θ, φ - FD_STEP)) / (2 * FD_STEP)

const ANGLES = [(big"0.3", big"0.2"), (big"1.1", big"2.5"), (big"2.7", big"5.9")]

# The coordinate forms, for a function `f(θ, φ)` of spin weight `s`.
eth(f, s) = (θ, φ) -> -sin(θ)^s * (ddθ((t, p) -> sin(t)^(-s) * f(t, p), θ, φ) +
                                   im / sin(θ) * sin(θ)^(-s) * ddφ(f, θ, φ))
ethbar(f, s) = (θ, φ) -> -sin(θ)^(-s) * (ddθ((t, p) -> sin(t)^s * f(t, p), θ, φ) -
                                         im / sin(θ) * sin(θ)^s * ddφ(f, θ, φ))

Y(s, l, m) = (θ, φ) -> sYlm(s, l, m, θ, φ)

@testset "The harmonics have the standard phase" begin
    # Guards against a Condon–Shortley phase or a sign (−1)^s other than the
    # one stated: either flips the sign of single modes of a waveform and
    # leaves every round trip exact.
    for (θ, φ) in ANGLES
        @test sYlm(0, 1, 1, θ, φ) ≈ -sqrt(3 / (8 * big(π))) * sin(θ) * cis(φ)
        @test sYlm(-2, 2, 2, θ, φ) ≈ sqrt(5 / (64 * big(π))) * (1 + cos(θ))^2 * cis(2φ)
        @test sYlm(-2, 2, 0, θ, φ) ≈ sqrt(15 / (32 * big(π))) * sin(θ)^2
        @test sYlm(2, 2, 2, θ, φ) ≈ sqrt(5 / (64 * big(π))) * (1 - cos(θ))^2 * cis(2φ)
    end
end

# Moxon et al. (2023), Eqs. (C1) to (C3), arXiv v1 numbering, with the Jacobi
# polynomial as its explicit sum.
function moxon_sYlm(s, l, m, θ, φ)
    a, b = abs(s + m), abs(s - m)
    n = l - (a + b) ÷ 2
    λ = s ≥ -m ? 0 : s + m
    x = cos(θ)
    P = sum(binomial(big(n + a), n - k) * binomial(big(n + b), k) *
            ((x - 1) / 2)^k * ((x + 1) / 2)^(n - k) for k in 0:n)
    N = sqrt(factorial(big(n)) * factorial(big(n + a + b)) /
             (factorial(big(n + a)) * factorial(big(n + b))))
    d = (-1)^abs(λ) * N * sin(θ / 2)^a * cos(θ / 2)^b * P
    return (-1)^abs(m) * sqrt((2l + 1) / (4 * big(π))) * cis(m * φ) * d
end

@testset "The harmonics are those of SpECTRE's CCE paper" begin
    # Guards the comparison with SpECTRE: a relative sign (−1)^m or (−1)^s
    # between the two codes' modes would read as an error in the waveform.
    err = maximum(abs(sYlm(s, l, m, θ, φ) - moxon_sYlm(s, l, m, θ, φ))
                  for (θ, φ) in ANGLES for s in -2:2 for l in abs(s):6 for m in (-l):l)
    @info "against Moxon et al. (2023), Eq. (C1)" err = Float64(err)
    @test err < 1e-60
end

@testset "ð and ð̄ raise and lower the harmonics as stated" begin
    # Guards the overall sign of ð, which conventions differ in: the
    # coordinate form with its leading minus sign has to give +√ for ð and −√
    # for ð̄ on every harmonic.
    errs = map(ANGLES) do (θ, φ)
        maximum(-2:2) do s
            maximum(max(abs(s), 1):5) do l
                maximum((-l):l) do m
                    up = abs(s + 1) ≤ l ? sqrt(big((l - s) * (l + s + 1))) * sYlm(s + 1, l, m, θ, φ) : 0
                    dn = abs(s - 1) ≤ l ? -sqrt(big((l + s) * (l - s + 1))) * sYlm(s - 1, l, m, θ, φ) : 0
                    max(abs(eth(Y(s, l, m), s)(θ, φ) - up),
                        abs(ethbar(Y(s, l, m), s)(θ, φ) - dn))
                end
            end
        end
    end
    @info "coordinate ð, ð̄ against the ladder" err = Float64(maximum(errs))
    @test maximum(errs) < 1e-30
end

@testset "ð in mode space is the coordinate ð on the grid, for spin $s" for s in -2:2
    # Guards the whole chain a right-hand side uses (transform, ash_eth or
    # ash_ethbar, evaluate with the new spin): a backend's own basis signs
    # must not leak into the derivative.
    lmax = 5
    grid = EquiangularGrid(lmax)
    modes = [(l, m, cis(big(3l + 5m)) / (l + 1)) for l in abs(s):lmax for m in (-l):l]
    F(θ, φ) = sum(c * sYlm(s, l, m, θ, φ) for (l, m, c) in modes)
    points = [big.(ash_point_coord(grid, ij)) for ij in CartesianIndices(ash_grid_size(grid))]
    flm = ash_transform(grid, [ComplexF64(F(θ, φ)) for (θ, φ) in points], s)
    errs = Float64[]
    for (op, ds, exact) in ((ash_eth, +1, eth(F, s)), (ash_ethbar, -1, ethbar(F, s)))
        # A harmonic of spin ±3 is outside what the design needs, but the
        # chain has to hold there too.
        values = ash_evaluate(grid, op(grid, flm, s), s + ds)
        push!(errs, maximum(abs(values[i] - exact(points[i]...)) for i in eachindex(points)))
    end
    @info "mode-space ð, ð̄ on the grid" s errs
    @test maximum(errs) < 1e-12
end

# The dyad, with the index up and down.
qup(θ) = (-one(θ), -im / sin(θ))
qdown(θ) = (-one(θ), -im * sin(θ))

@testset "ð is the derivative along the dyad" begin
    # Guards the sign of the dyad against that of ð: with q^A = +(1, i/sinθ)
    # the odd-spin scalars Q and U would change sign against every ð of a
    # scalar.
    for (θ, φ) in ANGLES
        @test sum(qup(θ) .* conj.(qdown(θ))) ≈ 2
        @test abs(sum(qup(θ) .* qdown(θ))) < 1e-70
        f = Y(0, 3, 2)
        @test abs(eth(f, 0)(θ, φ) - (qup(θ)[1] * ddθ(f, θ, φ) + qup(θ)[2] * ddφ(f, θ, φ))) < 1e-30
        # ð²f = q^A q^B D_A D_B f, the Hessian written out in the orthonormal frame.
        H11 = ddθ((t, p) -> ddθ(f, t, p), θ, φ)
        H22 = ddφ((t, p) -> ddφ(f, t, p), θ, φ) / sin(θ)^2 + cot(θ) * ddθ(f, θ, φ)
        H12 = ddθ((t, p) -> ddφ(f, t, p), θ, φ) / sin(θ) - cot(θ) / sin(θ) * ddφ(f, θ, φ)
        @test abs(eth(eth(f, 0), 1)(θ, φ) - (H11 - H22 + 2im * H12)) < 1e-25
        @test abs(ethbar(eth(f, 0), 1)(θ, φ) - (H11 + H22)) < 1e-25
    end
end

@testset "Conjugation maps spin s to −s with the stated sign" begin
    # Guards the reality condition on modes, which strain and Ψ₄ are read with.
    for (θ, φ) in ANGLES, s in -2:2, l in abs(s):4, m in (-l):l
        @test conj(sYlm(s, l, m, θ, φ)) ≈ (-1)^abs(s + m) * sYlm(-s, l, -m, θ, φ) atol = 1e-60
    end
end

@testset "The modes are stored at l² + l + m + 1" begin
    # Guards the layout that worldtube files will carry.
    grid = EquiangularGrid(6)
    @test ash_nmodes(grid) == (49,)
    @test all(ash_mode_index(grid, 0, l, m) == CartesianIndex(l^2 + l + m + 1)
              for l in 0:6 for m in (-l):l)
    # The entries with l < |s| are there and are zero.
    f = ash_evaluate(grid, ComplexF64.(1:49), -2)
    @test all(iszero, ash_transform(grid, f, -2)[1:4])
end

@testset "EquiangularGrid is the stated grid" begin
    # Guards the point order, (θ, φ) with θ first, that sampled data come in,
    # and that no point is at a pole.
    lmax = 7
    grid = EquiangularGrid(lmax)
    @test ash_grid_size(grid) == (lmax + 1, 2lmax + 1)
    for ij in CartesianIndices(ash_grid_size(grid))
        i, j = Tuple(ij)
        @test all(ash_point_coord(grid, ij) .≈ (π * (i - 1 / 2) / (lmax + 1), 2π * (j - 1) / (2lmax + 1)))
    end
    # The weights integrate harmonics up to l = lmax exactly, and not beyond:
    # a product of two band-limited fields needs a finer grid. `Y_{l0}` at the
    # first even l above lmax is off by a finite amount.
    integral(l) = sum(CartesianIndices(ash_grid_size(grid))) do ij
        θ, φ = ash_point_coord(grid, ij)
        dθ, dφ = ash_point_delta(grid, ij)
        real(sYlm(0, l, 0, θ, φ)) * sin(θ) * dθ * dφ
    end
    @test integral(0) ≈ sqrt(4π)
    @test maximum(abs(integral(l)) for l in 1:lmax) < 1e-14
    @info "the quadrature beyond the band limit" l = lmax + 1 error = integral(lmax + 1)
    @test abs(integral(lmax + 1)) > 1e-3
end

@testset "J and K of a unit-determinant angular metric" begin
    # Guards three signs: K² = 1 + JJ̄ (Moxon et al. 2020 have 1 − JJ̄ in
    # Eq. (10e) and 1 + JJ̄ in Eq. (19e)), J̄ = h₊ − i h× for this dyad, and
    # the spin weights under q → q e^{iψ}.
    θ = 0.8
    # h_AB in the orthonormal frame, symmetric with det h = 1.
    a, b = 0.3, -0.2
    c = sqrt(1 + a^2 + b^2)
    hhat = [c+a b; b c-a]
    @test det(hhat) ≈ 1
    e = (1, sin(θ))
    h = [hhat[A, B] * e[A] * e[B] for A in 1:2, B in 1:2]
    contract(p, q) = sum(p[A] * q[B] * h[A, B] for A in 1:2, B in 1:2) / 2
    q = qup(θ)
    J, K = contract(q, q), contract(q, conj.(q))
    @test K^2 ≈ 1 + abs2(J)
    @test conj(J) ≈ (hhat[1, 1] - hhat[2, 2]) / 2 - im * hhat[1, 2]
    U = sum((0.4, 0.7) .* qdown(θ))
    for ψ in (0.6, 2.0)
        q′ = q .* cis(ψ)
        @test contract(q′, q′) ≈ cis(2ψ) * J
        @test contract(q′, conj.(q′)) ≈ K
        @test sum((0.4, 0.7) .* qdown(θ) .* cis(ψ)) ≈ cis(ψ) * U
    end
end

@testset "∂_u at fixed y and at fixed r differ by (1 − y)(∂_u R/R) ∂_y" begin
    # Guards H's definition: ∂_u J at fixed y already has the moving grid's
    # term, so adding the term again to ∂_u J = H counts it twice.
    R(u) = 10 + sin(u)
    dR(u) = cos(u)
    J(u, r) = cos(u) / r + u^2 / r^3
    Jy(u, y) = J(u, 2R(u) / (1 - y))
    δ = big"1e-20"
    d(f, x) = (f(x + δ) - f(x - δ)) / 2δ
    u = big"0.7"
    for y in (big"-1.0", big"-0.2", big"0.9")
        r = 2R(u) / (1 - y)
        fixed_y = d(u -> Jy(u, y), u)
        fixed_r = d(u -> J(u, r), u)
        shift = (1 - y) * dR(u) / R(u) * d(y -> Jy(u, y), y)
        @test abs(fixed_y - (fixed_r + shift)) < 1e-30
        @test abs(shift - r * dR(u) / R(u) * d(r -> J(u, r), r)) < 1e-30
    end
end
