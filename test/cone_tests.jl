# The null cone's grid and its linear algebra, each part alone: the radial matrices, the
# three radial solvers, the angular derivatives at fixed `r`, the filter.

using AbstractSphericalHarmonics
using LinearAlgebra
using Random
using Test
using GravitationalWaveExtraction
using GravitationalWaveExtraction: RadialGrid, along_rays, angular_at_r, evaluate,
                       integrate_conjugate, integrate_pole, integrate_ray, one_minus_y,
                       transform

const POINTS = (6, 10, 14, 18)              # the radial resolutions that converge

# A field on the cone from a function of `y` alone at each point of the sphere: `f(k, y)`,
# `k` a number that differs from point to point.
ray_field(f, cone) = [ComplexF64(f(k / 30, y)) for k in LinearIndices(size(cone)[1:2]),
                      y in cone.radial.y]
largest(a, b) = maximum(abs, a - b)

@testset "The radial grid is Legendre–Gauss–Lobatto's" begin
    # Guards the points, which come from an eigenvalue problem, and their symmetry; the
    # ends have to be −1 and 1 exactly.
    g = RadialGrid(5)
    @test g.y ≈ [-1, -√(3 / 7), 0, √(3 / 7), 1] atol = 1e-15
    for n in (4, 5, 12, 20, 30)
        g = RadialGrid(n)
        @test length(g) == n && issorted(g.y) && g.y == -reverse(g.y)
        @test g.y[1] == -1 && g.y[end] == 1
        # The quadrature Σ f(y_i) 2/(n(n−1)P²) is exact to degree 2n − 3.
        weights = 2 ./ (n * (n - 1) * g.nodal[:, n] .^ 2)
        for k in 0:(2n - 3)
            @test dot(weights, g.y .^ k) ≈ (iseven(k) ? 2 / (k + 1) : 0) atol = 1e-14
        end
        @test g.nodal * g.modal ≈ I
    end
    @test_throws ArgumentError RadialGrid(3)
end

@testset "The radial matrices are exact on the polynomials they represent" begin
    # Guards each matrix against an error in one row or column, which convergence on one
    # smooth function can hide. Roundoff grows as n² in the derivative.
    for n in (4, 9, 16, 20)
        g = RadialGrid(n)
        x = 1 .- g.y
        for k in 0:(n - 1)
            f = g.y .^ k
            df = k == 0 ? zero(f) : k * g.y .^ (k - 1)
            @test largest(g.D * f, df) < 1e-15 * n^3
            @test largest(g.integral * f, (g.y .^ (k + 1) .- (-1)^(k + 1)) / (k + 1)) < 2e-14
            for (p, solve) in ((1, g.pole1), (2, g.pole2))
                S = @. x * df + p * f
                S[1] = f[1]
                @test largest(solve * S, f) < 1e-13
            end
        end
    end
end

@testset "The integral of β and U converges geometrically" begin
    # Guards the boundary value, which is added at each angle, and complex data.
    errs = map(POINTS) do n
        cone = NullCone(4, n)
        f = ray_field((k, y) -> cis(k * y) / (3.5 + y), cone)
        S = ray_field((k, y) -> cis(k * y) * (im * k / (3.5 + y) - 1 / (3.5 + y)^2), cone)
        largest(integrate_ray(cone, S, f[:, :, 1]), f)
    end
    @info "f′ = S" POINTS errs
    @test all(errs[i + 1] < errs[i] / 100 for i in 1:3) && errs[4] < 1e-13
end

@testset "The equation of Q and W is solved with its value at scri⁺" begin
    # Guards the row of the matrix that has the boundary value, and that the solution at
    # y = 1 is S/2, which the equation says and no condition imposes.
    errs = map(POINTS) do n
        cone = NullCone(4, n)
        f = ray_field((k, y) -> cis(k * y) / (3.5 + y), cone)
        df = ray_field((k, y) -> cis(k * y) * (im * k / (3.5 + y) - 1 / (3.5 + y)^2), cone)
        S = @. $(one_minus_y(cone)) * df + 2f
        S′ = copy(S)
        S′[:, :, 1] .= NaN                  # not used: the boundary value stands there
        g = integrate_pole(cone, S′, f[:, :, 1])
        @test largest(g[:, :, end], S[:, :, end] / 2) < 1e-14
        @test largest(g[:, :, 1], f[:, :, 1]) < 1e-15
        largest(g, f)
    end
    @info "(1 − y) f′ + 2f = S" POINTS errs
    @test all(errs[i + 1] < errs[i] / 100 for i in 1:3) && errs[4] < 1e-12
end

@testset "A logarithm at scri⁺ costs the geometric convergence, and no more" begin
    # Records what happens to data that break the regularity condition: S = (1 − y)² has
    # the solution −(1 − y)² ln((1 − y)/2) with the value 0 at y = −1. It is not a
    # polynomial, and the error falls as a power of n. It must not blow up.
    ns = (8, 16, 32)
    errs = map(ns) do n
        g = RadialGrid(n)
        x = 1 .- g.y
        S = x .^ 2
        S[1] = 0
        f = [x == 0 ? 0.0 : -x^2 * log(x / 2) for x in x]
        largest(g.pole2 * S, f)
    end
    rates = log2.(errs[1:2] ./ errs[2:3])
    @info "a logarithm in Q or W" ns errs rates
    @test all(3 .< rates .< 5)
end

@testset "The equation of H, which couples it to its conjugate, is solved" begin
    # Guards the reduction to a real system of the radial grid's size: against the full
    # one for the real and the imaginary part, against polynomials, whatever J and ℒ, and
    # for convergence. The conjugate's term is not small here.
    J(k, y) = 0.6 * cis(k + y) * (1.2 - y)
    ℒ(k, y) = 0.5 * cis(2k * y) + 0.2y
    source(cone, f, df, x, Jv, L) = @. x * df + f + x * Jv * 2 * real(L * f)
    errs = map(POINTS) do n
        cone = NullCone(4, n)
        x, Jv, L = one_minus_y(cone), ray_field(J, cone), ray_field(ℒ, cone)
        # A polynomial of the highest degree the grid has.
        f = ray_field((k, y) -> (k + im) * y^(n - 1) + cis(k) * y^2 - 1, cone)
        df = ray_field((k, y) -> (k + im) * (n - 1) * y^(n - 2) + 2 * cis(k) * y, cone)
        S = source(cone, f, df, x, Jv, L)
        S[:, :, 1] .= NaN
        @test largest(integrate_conjugate(cone, S, Jv, L, f[:, :, 1]), f) < 1e-10

        f = ray_field((k, y) -> cis(k * y) / (3.5 + y), cone)
        df = ray_field((k, y) -> cis(k * y) * (im * k / (3.5 + y) - 1 / (3.5 + y)^2), cone)
        S = source(cone, f, df, x, Jv, L)
        g = integrate_conjugate(cone, S, Jv, L, f[:, :, 1])
        @test largest(g[:, :, end], S[:, :, end]) < 1e-14

        A = Diagonal(1 .- cone.radial.y) * cone.radial.D + I
        M = [A zero(A); zero(A) A]
        ij = CartesianIndex(3, 5)
        for i in 1:n
            c = 2 * x[i] * Jv[ij, i]
            M[i, i] += real(c) * real(L[ij, i])
            M[i, n + i] -= real(c) * imag(L[ij, i])
            M[n + i, i] += imag(c) * real(L[ij, i])
            M[n + i, n + i] -= imag(c) * imag(L[ij, i])
        end
        b = [real(S[ij, :]); imag(S[ij, :])]
        for (row, value) in ((1, real(f[ij, 1])), (n + 1, imag(f[ij, 1])))
            M[row, :] .= (1:(2n)) .== row
            b[row] = value
        end
        h = M \ b
        @test largest(complex.(h[1:n], h[(n + 1):end]), g[ij, :]) < 1e-11
        largest(g, f)
    end
    @info "(1 − y) f′ + f + (1 − y) J (ℒ f + c.c.) = S" POINTS errs
    @test all(errs[i + 1] < errs[i] / 100 for i in 1:3) && errs[4] < 1e-11
end

@testset "ð on the cone is taken at fixed r, although the grid is at fixed y" begin
    # Guards the Jacobian of the worldtube's shape, Moxon et al. (2020), Eq. (46c), its
    # sign and which of ðR and ð̄R goes with which: a mode times a function of r alone has
    # the mode's derivatives, whatever R(θ, φ). Twice in a row too.
    cone = NullCone(20, 12)
    grid = cone.grid
    θφ = [ash_point_coord(grid, ij) for ij in CartesianIndices(size(cone)[1:2])]
    R = [4 + 0.3 * cos(θ) + 0.2 * sin(θ) * cos(φ) for (θ, φ) in θφ]
    ϵ = GravitationalWaveExtraction.eth(grid, R, 0) ./ R
    l = 3
    for s in -1:1, m in (-2, 1)
        x = [(1 - y) / 2R[ij] for ij in CartesianIndices(R), y in cone.radial.y]   # 1/r
        mode(s′) = [sYlm(s′, l, m, θ, φ) for (θ, φ) in θφ]
        f = @. (0.3 + x - 5x^3) * $(mode(s))
        up, down = √((l - s) * (l + s + 1)), -√((l + s) * (l - s + 1))
        ðf, ð̄f = angular_at_r(cone, ϵ, f, s, :ð, :ð̄)
        @test largest(ðf, up * (@. (0.3 + x - 5x^3) * $(mode(s + 1)))) < 1e-12
        @test largest(ð̄f, down * (@. (0.3 + x - 5x^3) * $(mode(s - 1)))) < 1e-12
        @test largest(GravitationalWaveExtraction.angular_derivatives(cone, f, s, :ð)[1], ðf) > 1e-3
        ð̄ðf, = angular_at_r(cone, ϵ, ðf, s + 1, :ð̄)
        @test largest(ð̄ðf, -(l - s) * (l + s + 1) * f) < 2e-11
    end
end

@testset "The filter drops the top modes and damps the last radial coefficients" begin
    # Guards the order of the modes, l² + l + m + 1, against a cut at the wrong degree,
    # and the exponent's normalisation: the last coefficient is multiplied by e^{−α}.
    rng = Xoshiro(5)
    lmax, n = 10, 9
    for filter in (ConeFilter(7), ConeFilter(7; α=108, halfpower=8), ConeFilter(10))
        cone = NullCone(lmax, n; filter)
        flm = randn(rng, ComplexF64, (lmax + 1)^2, n)
        flm[1:4, :] .= 0                    # l < 2
        values = stack(evaluate(cone.grid, flm[:, k], 2) for k in 1:n)
        f = along_rays(cone.radial.nodal, values)
        g = along_rays(cone.radial.modal, filter_cone(cone, f, 2))
        glm = stack(transform(cone.grid, g[:, :, k], 2) for k in 1:n)
        damping = [exp(-filter.α * ((k - 1) / (n - 1))^(2 * filter.halfpower)) for k in 1:n]
        l = [isqrt(i - 1) for i in 1:((lmax + 1)^2)]
        @test glm ≈ flm .* (l .≤ filter.lmax) .* damping' atol = 1e-12
        @test damping[end] ≈ exp(-filter.α) && damping[1] == 1
    end
    cone = NullCone(lmax, n; filter=nothing)
    f = randn(rng, ComplexF64, size(cone))
    @test filter_cone(cone, f, 2) === f
    @test NullCone(12, 8).filter == ConeFilter(10)
    @test_throws ArgumentError ConeFilter(1)
    @test_throws ArgumentError ConeFilter(8; α=-1)
    @test_throws ArgumentError NullCone(1, 8)
end
