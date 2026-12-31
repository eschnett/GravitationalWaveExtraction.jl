# The ADM integrals on spheres about Kerr-Schild holes, whose mass, momentum and
# angular momentum are known.

using LinearAlgebra
using SpacetimeMetrics
using StaticArrays
using Test
using GravitationalWaveExtraction

# SpacetimeMetrics' `boost(m, v)` is the metric seen by an observer moving at `v`: the
# hole moves at `−v`.
const VELOCITY = SVector(0.3, 0.1, -0.2)
const LORENTZ = 1 / sqrt(1 - sum(abs2, VELOCITY))
const DISPLACEMENT = SVector(1.0, -2.0, 0.5)
integrals(m, R, L=20; form, center=(0, 0, 0)) =
    adm_integrals(sample(analytic_provider(m, 0.0), ExtractionSphere(center, R, L), 0.0); form)

const ADM_STATIC = KerrSchild(1.0)
const ADM_BOOSTED = translate(boost(KerrSchild(1.0), -VELOCITY), SVector(0.0, DISPLACEMENT...))
# The axis is at the polar angle 0.7 and the azimuth 0.3.
const ADM_SPINNING = rotate(KerrSchild(1.0, 0.8), 0.3, 0.7, 0.2)
const SPIN = 0.8 * SVector(sin(0.7) * cos(0.3), sin(0.7) * sin(0.3), cos(0.7))

@testset "The boosted hole moves at VELOCITY" begin
    # Guards the reference for the momentum's sign: the hole is where it should be
    # after a time, by the size of g_tt close to it.
    at(x) = metric(ADM_BOOSTED, SVector(3.0, (DISPLACEMENT + x)...))[1, 1]
    @test at(3.01 * VELOCITY) > 50 > 1 > at(-3.01 * VELOCITY)
end

@testset "The linear form is exact at every radius" begin
    # Guards the integrands' signs and factors, and the momentum's cross product. A
    # Kerr-Schild metric solves the linearised vacuum equations exactly, so these
    # are conserved surface integrals: γM, γMv and d × P, and the spin.
    errs = Float64[]
    for R in (10.0, 20.0, 40.0, 80.0)
        q = integrals(ADM_STATIC, R; form=:linear)
        push!(errs, abs(q.energy - 1), norm(q.momentum), norm(q.angular_momentum) / R)
        q = integrals(ADM_SPINNING, R; form=:linear)
        push!(errs, abs(q.energy - 1), norm(q.momentum), norm(q.angular_momentum - SPIN) / R)
        q = integrals(ADM_BOOSTED, R, 28; form=:linear)
        P = LORENTZ * VELOCITY
        push!(errs, abs(q.energy - LORENTZ), norm(q.momentum - P),
              norm(q.angular_momentum - cross(DISPLACEMENT, P)) / R)
    end
    @info "ADM integrals, linear form, largest error" maximum(errs)
    @test maximum(errs) < 5e-15
end

@testset "The physical form approaches the mass as 1/R" begin
    # Guards the integrands with the physical metric. For the static hole the sphere's
    # integral is M (1 + 2M/R)^(−1/2) by hand.
    P = LORENTZ * VELOCITY
    J = cross(DISPLACEMENT, P)
    radii = (10.0, 20.0, 40.0, 80.0, 160.0)
    rows = map(radii) do R
        q = integrals(ADM_STATIC, R; form=:physical)
        @test q.energy ≈ 1 / sqrt(1 + 2 / R) rtol = 1e-14
        @test norm(q.momentum) < 1e-15 && norm(q.angular_momentum) < 1e-14
        # About its axis a stationary hole's angular momentum is conserved exactly.
        @test integrals(ADM_SPINNING, R; form=:physical).angular_momentum ≈ SPIN rtol = 1e-13
        b = integrals(ADM_BOOSTED, R, 28; form=:physical)
        (static=q.energy - 1, energy=b.energy - LORENTZ, momentum=norm(b.momentum - P),
         angular_momentum=norm(b.angular_momentum - J))
    end
    for (R, row) in zip(radii, rows)
        @info "ADM integrals, physical form, errors" R row
    end
    # The error halves with every doubling, better the farther out.
    for k in 1:4, q in keys(rows[1])
        @test rows[k][q] / rows[k + 1][q] ≈ 2 rtol = 3 / radii[k]
    end
end

@testset "The integrals converge in the sphere's lmax" begin
    # Guards the use of the (0, 0) mode as the integral: the integrand's part above
    # the sphere's lmax is aliased into it.
    ref = integrals(ADM_BOOSTED, 10.0, 40; form=:physical).energy
    linear, physical = map((:linear, :physical)) do form
        exact = form === :linear ? LORENTZ : ref
        [abs(integrals(ADM_BOOSTED, 10.0, L; form).energy - exact) for L in 4:4:24]
    end
    @info "error of the energy at lmax = 4, 8, …, 24" repr(linear) repr(physical)
    for errs in (linear, physical)
        @test all(k -> errs[k + 1] < max(errs[k] / 20, 5e-15), 1:5)
        @test errs[end] < 5e-15
    end
end

@testset "The angular momentum is about the sphere's centre" begin
    # Guards the origin of the moment arm, which the docstring promises.
    q = integrals(ADM_BOOSTED, 20.0, 28; form=:linear, center=DISPLACEMENT)
    @test norm(q.angular_momentum) < 1e-13
    @test_throws ArgumentError integrals(ADM_STATIC, 20.0; form=:flat)
end
