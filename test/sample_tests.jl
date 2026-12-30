# The spheres, the providers and the sampled worldtube data, pointwise.
#
# The reference is SpacetimeMetrics' `metric` and `adm_decompose` in BigFloat,
# differentiated here by central differences. The package gets its derivatives
# from automatic differentiation and its own formulas, so the two share neither
# an index convention nor a formula.

using LinearAlgebra: det, dot, norm
using SpacetimeMetrics
using StaticArrays
using Test
using TreeWaveExtract

isdefined(@__MODULE__, :OpaqueMetric) || include("helpers/opaque.jl")

const Big4 = SVector{4,BigFloat}
const FIRST_STEP = big"1e-20"       # error about 1e-40
const SECOND_STEP = big"1e-15"      # error about 1e-30

axis(c) = Big4(ntuple(d -> d == c, 4))
diff1(f, x, v) = (f(x + FIRST_STEP * v) - f(x - FIRST_STEP * v)) / (2 * FIRST_STEP)
function diff2(f, x, v, w)
    h = SECOND_STEP
    return (f(x + h * (v + w)) - f(x + h * (v - w)) - f(x - h * (v - w)) +
            f(x - h * (v + w))) / (4h^2)
end

const M = 1.0
const HOLES = [
    "static" => KerrSchild(M),
    "spinning, tilted" => rotate(KerrSchild(M, 0.8), 0.3, 0.7, 0.2),
    "boosted" => boost(KerrSchild(M), SVector(0.3, 0.1, -0.2)),
    "spinning, boosted, off centre" =>
        translate(boost(rotate(KerrSchild(M, 0.8), 0.3, 0.7, 0.2), SVector(0.3, 0.1, -0.2)),
                  SVector(0.0, 1.0, -2.0, 0.5))]
const SPHERE = ExtractionSphere((0.5, -0.25, 1.0), 20.0, 6)
const TIME = 1.75

# The metric is of order one, its derivatives are at most 1e-2 on this sphere,
# and each is held to its own roundoff.
at_roundoff(errs) = all(errs[k] < (startswith(String(k), "∂") ? 1e-16 : 2e-15)
                        for k in keys(errs))

# The largest error over the sphere of `quantity(value)` against
# `reference(x, n)`, `x` the spacetime point and `n` the spatial normal as a
# spacetime vector.
function worst(quantity, reference, values, sphere, t)
    return maximum(eachindex(values)) do i
        x = Big4(t, sphere.points[i]...)
        n = Big4(0, sphere.normals[i]...)
        Float64(maximum(abs, quantity(values[i]) .- reference(x, n)))
    end
end

@testset "A sphere's points are at the angles of its grid" begin
    # Guards the order of the points and the angle convention: with θ and φ
    # swapped, or the points about the origin, every sampled value is that of
    # another point and no norm notices.
    s = SPHERE
    @test size(s.points) == size(s.normals) == (7, 13)
    @test eltype(s.points) == SVector{3,Float64}
    θ(i) = π * (i - 0.5) / 7
    φ(j) = 2π * (j - 1) / 13
    for i in 1:7, j in 1:13
        n = SVector(sin(θ(i)) * cos(φ(j)), sin(θ(i)) * sin(φ(j)), cos(θ(i)))
        @test s.normals[i, j] ≈ n atol = 1e-15
        @test s.points[i, j] ≈ SVector(0.5, -0.25, 1.0) + 20 * n atol = 3e-14    # R times the normal's
    end
    @test s == ExtractionSphere(SVector(0.5, -0.25, 1.0), 20, 6)
    @test s != ExtractionSphere((0.5, -0.25, 1.0), 20.0, 7)
    @test_throws ArgumentError ExtractionSphere((0, 0, 0), 0.0, 6)
    @test_throws ArgumentError ExtractionSphere((0, 0), 1.0, 6)
    @test_throws ArgumentError ExtractionSphere((0, 0, NaN), 1.0, 6)
    @test_throws ArgumentError ExtractionSphere((0, 0, 0), 1.0, 0)
end

@testset "Minkowski is flat to rounding" begin
    # Guards against a derivative or a shift that a formula makes out of
    # nothing: everything but g and the lapse has to vanish.
    s = sample(analytic_provider(Minkowski(), 0.0), SPHERE, 0.0)
    η = SMatrix{4,4}(-1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1)
    err = maximum(s.values) do v
        maximum(x -> maximum(abs, x), (v.g - η, v.∂rg, v.∂tg, v.α - 1, v.∂rα, v.∂tα,
                                       v.β, v.∂rβ, v.∂tβ))
    end
    @info "Minkowski" err
    @test err ≤ 1e-15
end

@testset "The provider's derivatives are the metric's: $name" for (name, m) in HOLES
    # Guards the return layout: a transposed derivative index, or ∂_t in the
    # place of ∂_x, is a wrong array of the right shape.
    f(x) = metric(m, x)
    first_kind = analytic_provider(m, TIME)(SPHERE.points)
    @test eltype(first_kind) == MetricJet1 && isbitstype(MetricJet1)
    @test size(first_kind) == size(SPHERE.points)
    errs = (g=worst(j -> j.g, (x, n) -> f(x), first_kind, SPHERE, TIME),
            ∂tg=worst(j -> j.∂tg, (x, n) -> diff1(f, x, axis(1)), first_kind, SPHERE, TIME),
            ∂g=maximum(i -> worst(j -> j.∂g[:, :, i], (x, n) -> diff1(f, x, axis(i + 1)),
                                  first_kind, SPHERE, TIME), 1:3))
    @info "provider, first derivatives" name errs
    @test at_roundoff(errs)
end

@testset "The second kind has the second derivatives" begin
    # Guards the layout of the second kind, as above, and that its first part is
    # the first kind. One hole, with everything on, behind `OpaqueMetric`, for which
    # SpacetimeMetrics' second derivatives compile once for the suite.
    name, m = last(HOLES)
    f(x) = metric(m, x)
    first_kind = analytic_provider(m, TIME)(SPHERE.points)
    second_kind = analytic_provider(OpaqueMetric(m), TIME; order=2)(SPHERE.points)
    @test eltype(second_kind) == MetricJet2 && isbitstype(MetricJet2)
    @test size(second_kind) == size(SPHERE.points)
    @test maximum(zip(first_kind, second_kind)) do (a, b)
        maximum(k -> maximum(abs, getfield(a, k) - getfield(b, k)), (:g, :∂g, :∂tg))
    end < 2e-15
    errs = (∂∂g=maximum(worst(v -> v.∂∂g[:, :, i, j],
                              (x, n) -> diff2(f, x, axis(i + 1), axis(j + 1)),
                              second_kind, SPHERE, TIME) for i in 1:3 for j in 1:3),
            ∂∂tg=maximum(worst(v -> v.∂∂tg[:, :, i],
                               (x, n) -> diff2(f, x, axis(i + 1), axis(1)),
                               second_kind, SPHERE, TIME) for i in 1:3))
    @info "provider, second derivatives" name errs
    @test at_roundoff(errs)
end

@testset "The sampled quantities are the analytic ones: $name" for (name, m) in HOLES
    # Guards the formulas of the lapse's and the shift's derivatives, and ∂_r as
    # the derivative along the normal from the sphere's centre: the sphere is
    # off the hole in all of these.
    s = sample(analytic_provider(m, TIME), SPHERE, TIME)
    adm(x) = adm_decompose(m, x)
    lapse(x) = adm(x)[1]
    shift(x) = adm(x)[2]
    g(x) = metric(m, x)
    et = axis(1)
    check(q, r) = worst(q, r, s.values, SPHERE, TIME)
    errs = (g=check(v -> v.g, (x, n) -> g(x)),
            ∂rg=check(v -> v.∂rg, (x, n) -> diff1(g, x, n)),
            ∂tg=check(v -> v.∂tg, (x, n) -> diff1(g, x, et)),
            α=check(v -> v.α, (x, n) -> lapse(x)),
            ∂rα=check(v -> v.∂rα, (x, n) -> diff1(lapse, x, n)),
            ∂tα=check(v -> v.∂tα, (x, n) -> diff1(lapse, x, et)),
            β=check(v -> v.β, (x, n) -> shift(x)),
            ∂rβ=check(v -> v.∂rβ, (x, n) -> diff1(shift, x, n)),
            ∂tβ=check(v -> v.∂tβ, (x, n) -> diff1(shift, x, et)))
    @info "sampled" name errs
    @test at_roundoff(errs)
    # Against a time derivative that is zero in every case, and so untested.
    moving = maximum(v -> maximum(abs, v.∂tβ), s.values)
    @test occursin("boosted", name) ? moving > 1e-3 : moving < 1e-15
end

@testset "A static hole has the lapse and shift of the closed form" begin
    # Guards the reference itself: α = (1 + 2M/r)^(-1/2) and
    # β^i = 2M/(r + 2M) n^i, by hand and not by SpacetimeMetrics.
    R = 20.0
    s = sample(analytic_provider(KerrSchild(M), 0.0), ExtractionSphere((0, 0, 0), R, 6), 0.0)
    for (v, n) in zip(s.values, s.sphere.normals)
        @test v.α ≈ 1 / sqrt(1 + 2M / R) rtol = 1e-15
        @test v.∂rα ≈ M / R^2 / (1 + 2M / R)^(3 / 2) rtol = 1e-13
        @test v.β ≈ 2M / (R + 2M) * n rtol = 1e-14
        @test v.∂rβ ≈ -2M / (R + 2M)^2 * n rtol = 1e-13
    end
end

@testset "The momentum variable gives the time derivative: $name" for (name, m) in HOLES
    # Guards the helper an adapter calls with (g, ∂_i g, Π). Π is built from its
    # definition √γ n^μ ∂_μ g with the normal and √γ from the inverse and the
    # determinant of the 4-metric, so a sign of the shift or a missing √γ in the
    # helper cannot cancel.
    err = maximum(analytic_provider(m, TIME)(SPHERE.points)) do jet
        gu = inv(jet.g)
        α = 1 / sqrt(-gu[1, 1])
        sqrtγ = sqrt(-det(jet.g)) / α
        n = -α * gu[:, 1]
        Π = sqrtγ * (n[1] * jet.∂tg + sum(n[i + 1] * jet.∂g[:, :, i] for i in 1:3))
        maximum(abs, metric_time_derivative(jet.g, jet.∂g, Π) - jet.∂tg)
    end
    @info "∂_t g from Π" name err
    @test err < 1e-16
end

@testset "A sample keeps the provider's answer, and refuses a wrong one" begin
    # Guards step 2's access to the second derivatives through a sample, and
    # against a provider that answers in another shape or with bare arrays.
    m = last(HOLES[4])
    s1 = sample(analytic_provider(m, TIME), SPHERE, TIME)
    s2 = sample(analytic_provider(OpaqueMetric(m), TIME; order=2), SPHERE, TIME)
    @test s1.t == TIME && s1.sphere === SPHERE
    @test eltype(s1.jets) == MetricJet1 && eltype(s2.jets) == MetricJet2
    @test maximum(maximum(abs, a.∂rβ - b.∂rβ) for (a, b) in zip(s1.values, s2.values)) < 1e-15
    @test_throws ArgumentError sample(xs -> vec(analytic_provider(m, 0)(xs)), SPHERE, 0)
    @test_throws ArgumentError sample(xs -> map(x -> metric(m, SVector(0, x...)), xs), SPHERE, 0)
    @test_throws ArgumentError analytic_provider(m, 0; order=3)
end
