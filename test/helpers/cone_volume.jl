# The Bondi–Sachs variables through the volume of an outgoing null cone, out to scri⁺,
# from the null rays themselves: the rays are followed off a worldtube, the metric is
# pulled back to the coordinates they carry, and the variables are read off it. It uses
# the metric and the geodesic equation, no field equation and no formula of
# `src/bondi.jl` or `src/hypersurface.jl`. Of the package it uses `ð`.
#
# The worldtube is any family of closed surfaces `X(u, n)` around the direction `n`, in
# whatever coordinates the metric is given: rays do not care, so that a metric in moving
# coordinates is followed in those it is at rest in.

using AbstractSphericalHarmonics
using LinearAlgebra: SymTridiagonal, dot, eigvals
using SpacetimeMetrics: SpacetimeMetrics, AbstractMetric, Minkowski, dmetric, metric
using StaticArrays
using GravitationalWaveExtraction: GravitationalWaveExtraction, evaluate, transform

isdefined(@__MODULE__, :MappedMetric) || include("bondi_solutions.jl")

# The first derivative by the central difference of eighth order: `Σ c (f(jh) − f(−jh))/h`.
const STENCIL = (4 / 5, -1 / 5, 4 / 105, -1 / 280)

# `n` Gauss–Radau points in `[−1, 1)`, the first at `−1`: the others are the zeros of the
# Jacobi polynomial P^{(0,1)}_{n−1}. With their barycentric weights.
function radau_points(n)
    a = [1 / ((2k + 1) * (2k + 3)) for k in 0:(n - 2)]
    b = [sqrt(k * (k + 1)) / (2k + 1) for k in 1:(n - 2)]
    s = [-1.0; eigvals(SymTridiagonal(a, b))]
    w = [1 / prod(2 * (s[i] - s[j]) for j in 1:n if j ≠ i) for i in 1:n]
    return s, w
end

# The weights of the values at the points `s` in the interpolant at `x`.
function interpolation(s, w, x)
    k = findfirst(==(x), s)
    k === nothing || return [Float64(i == k) for i in eachindex(s)]
    c = w ./ (x .- s)
    return c ./ sum(c)
end

bilinear(a, g, b) = sum(a .* (g * b))         # no conjugate, unlike `dot`

function geodesic(m, x, ℓ)
    g, dg = dmetric(m, x)
    low = SVector{4}(sum((dg[μ, β, α] - dg[α, β, μ] / 2) * ℓ[α] * ℓ[β]
                         for α in 1:4, β in 1:4) for μ in 1:4)
    return -(g \ low)
end

# Position and tangent of a ray at the affine parameters `λs`, which start at zero, by
# Gragg's and Bulirsch and Stoer's extrapolation, of order 12, in `τ = ln(1 + λ/a)`.
function follow_ray(m, x, ℓ, λs, a; step=0.25)
    rate(z, τ) = begin
        e = a * exp(τ)
        x, ℓ = z[SVector(1, 2, 3, 4)], z[SVector(5, 6, 7, 8)]
        return e * vcat(ℓ, geodesic(m, x, ℓ))
    end
    function midpoint(z, τ, H, n)
        h = H / n
        z0, z1 = z, z + h * rate(z, τ)
        for i in 1:(n - 1)
            z0, z1 = z1, z0 + 2h * rate(z1, τ + i * h)
        end
        return (z0 + z1 + h * rate(z1, τ + H)) / 2
    end
    # The weights of the polynomial in h² through n = 2, 4, …, 12 at h = 0.
    ns = ntuple(k -> 2k, 6)
    c = map(n -> prod(n^2 / (n^2 - k^2) for k in ns if k ≠ n), ns)
    z = vcat(x, ℓ)
    out = [z]
    for i in 1:(length(λs) - 1)
        τ0, τ1 = log1p(λs[i] / a), log1p(λs[i + 1] / a)
        steps = ceil(Int, (τ1 - τ0) / step)
        H = (τ1 - τ0) / steps
        for j in 1:steps
            z = sum(c .* map(n -> midpoint(z, τ0 + (j - 1) * H, H, n), ns))
        end
        push!(out, z)
    end
    return out
end

# The outgoing null normal `ℓ` of the surface with the complex tangent `p`, with
# `g(ℓ, ∂_uX) = −1`; `n` points outwards.
function null_normal(g, p, Xu, n)
    A = hcat(real(p), imag(p))
    normal(v) = v - A * ((A' * g * A) \ (A' * g * v))
    e0 = normal(Xu)
    e0 /= sqrt(-dot(e0, g * e0))
    e1 = normal(SVector(0, n...))
    e1 += e0 * dot(e0, g * e1)
    e1 /= sqrt(dot(e1, g * e1))
    ℓ = e0 + e1
    return -ℓ / dot(ℓ, g * Xu)
end

# `m`'s own coordinates in which its rays are followed, and the way into them.
at_rest(m::AbstractMetric) = m, identity
at_rest(m::MappedMetric) = m.metric, x -> m.map(x)[1]

"""
    coordinate_sphere(sphere::ExtractionSphere)

The worldtube of a run, `X(u, n) = (u, center + R n)`, for [`cone_volume`](@ref).
"""
coordinate_sphere(sphere) = (u, n) -> SVector(u, (sphere.center + sphere.radius * n)...)

"""
    cone_volume(m, surface, u, lmax; nrays = 16, h = 0.1)

The Bondi–Sachs data of the metric `m` on the outgoing null cone from the worldtube
`surface(u, n)`, on the rays from the points of `EquiangularGrid(lmax)`, with `nrays`
points along each ray and the step `h` in `u` for the differences. [`at_y`](@ref) reads
them off. More points reach farther out, where rounding is worse: the farthest of 16 is at
some hundred worldtube radii.
"""
function cone_volume(m, surface, u, lmax; nrays=16, h=0.1)
    base, map_in = at_rest(m)
    grid = EquiangularGrid(lmax)
    ns = [(θφ = ash_point_coord(grid, ij);
           SVector(sin(θφ[1]) * cos(θφ[2]), sin(θφ[1]) * sin(θφ[2]), cos(θφ[1])))
          for ij in CartesianIndices(ash_grid_size(grid))]
    X(u) = [map_in(surface(u, n)) for n in ns]
    ∂u(f) = sum(c * (f(u + j * h) - f(u - j * h)) for (j, c) in enumerate(STENCIL)) / h
    # `q^A ∂_A` of a Cartesian vector.
    function ð(v)
        parts = [GravitationalWaveExtraction.eth(grid, getindex.(v, a), 0) for a in 1:4]
        return [SVector{4}(ntuple(a -> parts[a][ij], 4)) for ij in CartesianIndices(v)]
    end
    s, w = radau_points(nrays)
    a = sum(x -> hypot(x[2], x[3], x[4]), X(u)) / length(ns)    # the scale of λ
    λs = @. a * (1 + s) / (1 - s)

    # The metric's angular part in the coordinates (u, λ, x^A) at one time, and the rays.
    function rays(t)
        x0 = X(t)
        dx = sum(c * (X(t + j * h) - X(t - j * h)) for (j, c) in enumerate(STENCIL)) / h
        p0 = ð(x0)
        # Outwards is away from the middle: a metric in rotating coordinates has turned
        # the surface against the directions `ns`.
        middle = sum(x0) / length(x0)
        zs = Matrix{Vector{SVector{8,Float64}}}(undef, size(x0))
        Threads.@threads for ij in CartesianIndices(x0)
            ℓ = null_normal(metric(base, x0[ij]), p0[ij], dx[ij],
                            (x0[ij] - middle)[SVector(2, 3, 4)])
            zs[ij] = follow_ray(base, x0[ij], ℓ, λs, a)
        end
        x = [zs[ij][k][SVector(1, 2, 3, 4)] for ij in CartesianIndices(x0), k in 1:nrays]
        p = stack(k -> ð(x[:, :, k]), 1:nrays)
        g = metric.(Ref(base), x)
        A = @. bilinear(p, g, p) / 2
        K = @. real(bilinear(p, g, conj(p))) / 2
        r = @. (K^2 - abs2(A))^(1 / 4)
        return (; x, p, g, r, J=A ./ r .^ 2, K=K ./ r .^ 2)
    end
    times = Dict(t => rays(t) for t in [u; [u + j * h for j in -4:4 if j ≠ 0]])
    (; p, g, r, J, K) = times[u]
    xu, ru, Ju = map((:x, :r, :J)) do f
        ∂u(t -> getfield(times[t], f))
    end

    # Along the rays: `∂_λ = (1 − s)²/2a ∂_s`, and `r (1 − s)/2a` is regular.
    x1 = reshape(1 .- s, 1, 1, :)
    D = stack(s; dims=1) do x
        k = findfirst(==(x), s)
        row = [j == k ? 0.0 : w[j] / (w[k] * (x - s[j])) for j in 1:nrays]
        row[k] = -sum(row)
        row
    end
    ∂s(f) = reshape(reshape(f, :, nrays) * transpose(D), size(f))
    ρ = @. r * x1 / 2a
    rλ = @. $(∂s(ρ)) * x1 + ρ
    ðr = stack(k -> GravitationalWaveExtraction.eth(grid, r[:, :, k], 0), 1:nrays)

    # The metric in (u, r, x^A), with dλ = (dr − r_u du − r_A dx^A)/r_λ.
    β = @. -log(rλ) / 2
    guA = @. bilinear(p, g, xu) + ðr / rλ
    guu = @. bilinear(xu, g, xu) + 2ru / rλ
    U = @. -(K * guA - J * conj(guA)) / r^2
    V = @. rλ * (-real(U * conj(guA)) - guu)            # V/r
    W = @. (V - 1) / r
    ∂U = ∂s(U)
    Q = @. 2a * ρ^2 * (K * ∂U + J * conj(∂U))
    R, ∂uR = r[:, :, 1], ru[:, :, 1]
    H = @. Ju + $(∂s(J)) * x1 * (ρ * ∂uR / R - ru * x1 / 2a) / rλ

    return (; s, w, a, ρ, R, ∂uR, lmax, fields=(; β, Q, U, W, J, H))
end

"""
    at_y(volume, y, lmax = volume.lmax)

The fields `β, Q, U, W, J, H` of a [`cone_volume`](@ref) at the points `y = 1 − 2R/r`,
`y = 1` included, arrays over the angles and `y`, and `R` and `∂uR`: at the points of
`EquiangularGrid(lmax)`, through their modes if that is a coarser grid.
"""
function at_y(volume, y, lmax=volume.lmax)
    (; s, w, a, ρ, R, ∂uR, fields) = volume
    out = map(f -> similar(f, size(R)..., length(y)), fields)
    for ij in CartesianIndices(R), (k, yk) in enumerate(y)
        # `(1 − y)/2 = R/r = (R/2a) (1 − s)/ρ(s)`.
        excess(x) = R[ij] / 2a * (1 - x) / dot(interpolation(s, w, x), view(ρ, ij, :)) -
                    (1 - yk) / 2
        x = abs(yk) == 1 ? yk : solve_secant(excess, yk)
        c = interpolation(s, w, x)
        for (o, f) in zip(out, fields)
            o[ij, k] = sum(c[i] * f[ij, i] for i in eachindex(c))
        end
    end
    data = (; out..., R, ∂uR)
    return lmax == volume.lmax ? data : coarser(data, volume.lmax, lmax)
end

function solve_secant(f, x)
    x0, x1 = x, x + 1e-3 * (1 - x)
    f0, f1 = f(x0), f(x1)
    for _ in 1:50
        (f1 == f0 || abs(x1 - x0) < 1e-15) && break
        x0, x1, f0 = x1, x1 - f1 * (x1 - x0) / (f1 - f0), f1
        f1 = f(x1)
    end
    return x1
end

# The fields of `at_y` at the points of a coarser grid, through their modes.
const CONE_WEIGHTS = (β=0, Q=1, U=1, W=0, J=2, H=2, R=0, ∂uR=0)
function coarser(v, from, to)
    fine, coarse = EquiangularGrid(from), EquiangularGrid(to)
    return map(v, CONE_WEIGHTS) do f, s
        g = stack(eachslice(f; dims=Tuple(3:ndims(f)))) do sphere
            evaluate(coarse, transform(fine, complex(sphere), s)[1:((to + 1)^2)], s)
        end
        eltype(f) <: Real ? real(g) : g
    end
end

"""
    boundary(data)

What `solve_cone` takes from the worldtube, `y = −1`, of the fields of [`at_y`](@ref).
"""
boundary((; β, Q, U, W, H, R, ∂uR)) =
    (; R, ∂uR, β=β[:, :, 1], Q=Q[:, :, 1], U=U[:, :, 1], W=W[:, :, 1], H=H[:, :, 1])

# The largest difference of each variable from the reference on the cone.
cone_errors(solved, data) = map((; β=:β, Q=:Q, U=:U, W=:W, H=:H)) do f
    maximum(abs, getfield(solved, f) - data[f])
end

"""
    wavy_surface(u, n)

A worldtube in flat space that is an ellipsoid with bumps, moves, changes its shape, and
whose cones start at other times in other directions. On the cones of it `J` is up to
`0.3`, and no variable vanishes, although there is no curvature.
"""
wavy_surface(u, n) =
    SVector(u + 0.2 * n[1] * n[2] + 0.1 * n[3],
            (5 * (1 + 0.1 * (n[1] * n[3] + 0.6 * n[2]) + 0.05 * sin(0.3u) * n[1] * n[2]) *
             SVector(n[1], 0.92 * n[2], 1.1 * n[3]) + SVector(0.1u, 0, 0))...)

struct WavySphere end
function (::WavySphere)(x)
    t, n = x[1], x[SVector(2, 3, 4)] / 5
    s, c = 0.05 * sin(0.3t), 0.05 * 0.3 * cos(0.3t)
    f = 1 + 0.1 * (n[1] * n[3] + 0.6 * n[2]) + s * n[1] * n[2]
    ∂f = SVector(0.1 * n[3] + s * n[2], 0.06 + s * n[1], 0.1 * n[1]) / 5
    a = SVector(1, 0.92, 1.1)
    v = a .* x[SVector(2, 3, 4)]
    o, z = one(f), zero(f)
    X = SVector(t + 0.2 * n[1] * n[2] + 0.1 * n[3], f * v[1] + 0.1t, f * v[2], f * v[3])
    L = SMatrix{4,4}(o, 0.1 + c * n[1] * n[2] * v[1], c * n[1] * n[2] * v[2],
                     c * n[1] * n[2] * v[3],
                     0.04 * n[2], ∂f[1] * v[1] + f * a[1], ∂f[1] * v[2], ∂f[1] * v[3],
                     0.04 * n[1], ∂f[2] * v[1], ∂f[2] * v[2] + f * a[2], ∂f[2] * v[3],
                     0.02 * o, ∂f[3] * v[1], ∂f[3] * v[2], ∂f[3] * v[3] + f * a[3])
    return X, L
end

"""
    wavy_flat_space()

Flat space in the coordinates in which [`wavy_surface`](@ref) is the sphere of radius 5
about the origin, so that a worldtube of the package can be on it.
"""
wavy_flat_space() = MappedMetric(Minkowski(), WavySphere())
