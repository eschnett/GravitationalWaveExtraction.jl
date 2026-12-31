# The radiated energy and momenta: the mode sums against integrals over the sphere,
# and the running integrals against signals whose integrals are known.

using AbstractSphericalHarmonics: ash_point_coord, sYlm
using LinearAlgebra
using Random
using StaticArrays
using Test
using GravitationalWaveExtraction
using GravitationalWaveExtraction: evaluate, transform

const LRAD = 5
rad_index(l, m) = l^2 + l + m + 1
function random_modes(rng)
    f = randn(rng, ComplexF64, (LRAD + 1)^2)
    f[1:4] .= 0
    return f
end
padded(f, L) = [f; zeros(ComplexF64, (L + 1)^2 - length(f))]

# The modes of the wave rotated by Q. `h = H_ab m̄^a m̄^b` with the Cartesian tensor
# `H = h m m + conj(h) m̄ m̄`, and the rotated wave is `Q H(Qᵀ n) Qᵀ` at `n`.
function rotated_modes(Q, f)
    sphere = ExtractionSphere((0, 0, 0), 1.0, LRAD)
    dyad(θ, φ) = (SVector(cos(θ) * cos(φ), cos(θ) * sin(φ), -sin(θ)) +
                  im * SVector(-sin(φ), cos(φ), 0)) / √2
    values = map(sphere.normals) do n
        n0 = Q' * n
        θ0, φ0 = acos(clamp(n0[3], -1, 1)), atan(n0[2], n0[1])
        h = sum(f[rad_index(l, m)] * sYlm(-2, l, m, θ0, φ0) for l in 2:LRAD for m in (-l):l)
        m0 = Q * dyad(θ0, φ0)
        m1 = conj(dyad(acos(n[3]), atan(n[2], n[1])))
        h * sum(m0 .* m1)^2 + conj(h) * sum(conj(m0) .* m1)^2
    end
    return transform(sphere.grid, values, -2)
end

@testset "The mode sums are the integrals over the sphere" begin
    # Guards the coefficients transcribed from Ruiz et al. (2008) and the harmonics'
    # phases, against dE = |N|²/16π, dP_i = n_i |N|²/16π and
    # dJ_z = −Re(∂_φ h conj(N))/16π on a grid of twice the lmax, fine enough for the
    # products. J_x and J_y follow by rotating the wave.
    rng = Xoshiro(2)
    I1, I2 = random_modes(rng), random_modes(rng)
    sphere = ExtractionSphere((0, 0, 0), 1.0, 2LRAD + 2)
    grid, L = sphere.grid, 2LRAD + 2
    integral(q) = sqrt(4π) * real(first(transform(grid, complex.(q), 0)))
    N = evaluate(grid, padded(I1, L), -2)
    ∂φh = evaluate(grid, padded([im * m * I2[rad_index(l, m)] for l in 0:LRAD for m in (-l):l],
                                L), -2)
    q = radiated_flux(LRAD, I1, I2)
    @test q.energy ≈ integral(abs2.(N)) / 16π rtol = 1e-13
    for i in 1:3
        @test q.momentum[i] ≈ integral(getindex.(sphere.normals, i) .* abs2.(N)) / 16π atol =
            1e-13 * q.energy
    end
    @test q.angular_momentum[3] ≈ -integral(real.(∂φh .* conj.(N))) / 16π atol = 1e-13 * q.energy
    for _ in 1:3
        Q = SMatrix{3,3}(Matrix(qr(randn(rng, 3, 3)).Q))
        Q *= det(Q)
        r = radiated_flux(LRAD, rotated_modes(Q, I1), rotated_modes(Q, I2))
        @test r.energy ≈ q.energy rtol = 1e-13
        @test r.momentum ≈ Q * q.momentum atol = 1e-13 * q.energy
        @test r.angular_momentum ≈ Q * q.angular_momentum atol = 1e-13 * q.energy
    end
    # Independent of the common sign, so of the convention of Ψ₄.
    @test radiated_flux(LRAD, -I1, -I2) == q
end

# The signal: strain modes A_lm s(t) with s = e^{−t²/2σ²} e^{−iωt}, so that
# ∫|ṡ|² = √π σ (ω² + 1/2σ²) and ∫ Im(s conj(ṡ)) = √π σ ω.
const SIGMA, OMEGA = 4.0, 0.8
chirp(t) = exp(-t^2 / 2SIGMA^2 - im * OMEGA * t)
chirp_rate(t) = -(t / SIGMA^2 + im * OMEGA) * chirp(t)
chirp_accel(t) = ((t / SIGMA^2 + im * OMEGA)^2 - 1 / SIGMA^2) * chirp(t)
signal(A, t) = Psi4Modes(t, 50.0, LRAD, -A * chirp_accel(t))
function run_integrals(A, ts)
    r = RadiatedIntegrals(signal(A, first(ts)))
    foreach(t -> push!(r, signal(A, t)), ts[2:end])
    return r
end

@testset "A pulse radiates its closed-form energy and momenta" begin
    # Guards the time integration, the normalisation and the direction of J: the
    # pattern e^{i(mφ − ωt)}, m > 0, turns about +z and carries positive J_z.
    A = zeros(ComplexF64, (LRAD + 1)^2)
    A[rad_index(2, 2)], A[rad_index(3, 2)] = 1.0, 0.5cis(0.3)
    total = sum(abs2, A)
    I_E = sqrt(π) * SIGMA * (OMEGA^2 + 1 / 2SIGMA^2)
    E = total * I_E / 16π
    Jz = 2 * total * sqrt(π) * SIGMA * OMEGA / 16π
    # ∮ cosθ ₋₂Y_lm conj(₋₂Y_l'm): 2/3 and 1/3 for (2,2) and (3,2), and √5/(3√7)
    # between them.
    Pz = I_E / 16π * (2 / 3 + 0.25 / 3 + 2 * sqrt(5 / 7) / 3 * 0.5cos(0.3))
    r = run_integrals(A, -32:0.25:32)
    errs = (abs(r.energy / E - 1), abs(r.momentum[3] / Pz - 1),
            abs(r.angular_momentum[3] / Jz - 1))
    @info "a pulse's radiated quantities, relative errors at M/4" errs
    # The rule takes a frequency ω down by (ωδ)²/12 an integration, so the energy by
    # (ωδ)²/6 = 0.007 and the angular momentum by (ωδ)²/4 = 0.010, and the pulse's
    # width adds to it.
    @test all(<(0.012), errs)
    @test norm(r.momentum[1:2]) < 1e-15 && norm(r.angular_momentum[1:2]) < 1e-15
    @test r.t == 32 && r.radius == 50
    # Second order in the step, over the whole pulse and at its middle.
    steps = (0.5, 0.25, 0.125, 0.0625)
    whole = [abs(run_integrals(A, -32:δ:32).energy / E - 1) for δ in steps]
    half = [abs(run_integrals(A, -32:δ:0).energy / (E / 2) - 1) for δ in steps]
    @info "relative error of the energy at steps 1/2, 1/4, 1/8, 1/16" repr(whole) repr(half)
    for errs in (whole, half), k in 1:3
        @test errs[k] / errs[k + 1] ≈ 4 rtol = 0.05
    end
end

@testset "The integrals continue from their stored fields to the bit" begin
    # Guards the checkpoint: a field that is not in the state is a run that differs
    # after a restart.
    rng = Xoshiro(3)
    A = random_modes(rng)
    ts = -20:0.25:20
    whole = run_integrals(A, ts)
    r = run_integrals(A, ts[1:70])
    fields = map(k -> deepcopy(getfield(r, k)), fieldnames(RadiatedIntegrals))
    foreach(t -> push!(r, signal(A, t)), ts[71:end])
    restarted = RadiatedIntegrals(fields...)
    foreach(t -> push!(restarted, signal(A, t)), ts[71:end])
    for k in fieldnames(RadiatedIntegrals)
        @test getfield(whole, k) == getfield(r, k) == getfield(restarted, k)
    end
    @test_throws ArgumentError push!(r, signal(A, 20.0))
    @test_throws ArgumentError push!(r, Psi4Modes(21.0, 60.0, LRAD, zeros(ComplexF64, 36)))
    @test_throws ArgumentError push!(r, Psi4Modes(21.0, 50.0, 4, zeros(ComplexF64, 25)))
end
