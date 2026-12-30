# The Bondi–Sachs data at a point of a worldtube from the null cone itself: the rays are
# followed off the worldtube, the metric is pulled back to the coordinates they carry,
# and every derivative is a central difference in BigFloat, second derivatives of the
# metric's included. It shares no formula with `src/bondi.jl`, and does not use the
# vacuum equations.

using LinearAlgebra: det, dot
using SpacetimeMetrics: metric, dmetric
using StaticArrays

const Big4x4 = SMatrix{4,4,BigFloat,16}
unit4(a) = SVector{4,BigFloat}(ntuple(==(a), 4))
central(f, x, a, h) = (f(x + h * unit4(a)) - f(x - h * unit4(a))) / 2h

# The affine null generator at the worldtube's point `x`, normalised by
# g(ℓ, ∂_t) = −1, and its geodesic's acceleration.
function null_ray(m, center, x)
    g, dg = dmetric(m, x)
    gu = inv(g)
    ndown = SVector(0, (x[SVector(2, 3, 4)] - center)...)
    ν = -gu[:, 1] / sqrt(-gu[1, 1])
    # The covector of the sphere within the slice, along the slice.
    s = gu * ndown
    s += ν * dot(ν, g * s)
    s /= sqrt(dot(s, g * s))
    ℓ = ν + s
    ℓ /= -(g * ℓ)[1]
    low = SVector{4}(sum((dg[μ, β, α] - dg[α, β, μ] / 2) * ℓ[α] * ℓ[β]
                         for α in 1:4, β in 1:4) for μ in 1:4)
    return ℓ, -(gu * low)
end

"""
    null_cone_bondi(m, center, R, t, θ, φ)

The fields of `BondiWorldtube` at one point of the worldtube of radius `R` about
`center`, by differencing.
"""
function null_cone_bondi(m, center, R, t, θ, φ)
    c = SVector{3,BigFloat}(center)
    radius = big(R)
    # The point at affine parameter `λ` on the ray from `(u, θ, φ)`, to second order in
    # `λ`, which is all that second derivatives at `λ = 0` see. `q = (u, λ, θ, φ)`.
    function ray(q)
        s, co = sincos(q[3])
        sφ, cφ = sincos(q[4])
        x = SVector(q[1], (c + radius * SVector(s * cφ, s * sφ, co))...)
        ℓ, a = null_ray(m, c, x)
        return x + q[2] * ℓ + q[2]^2 / 2 * a
    end
    function pullback(q)
        L = hcat(ntuple(a -> central(ray, q, a, big"1e-20"), Val(4))...)
        return Big4x4(L' * metric(m, ray(q)) * L)
    end
    angular(g) = g[SVector(3, 4), SVector(3, 4)]
    r(q) = (det(angular(pullback(q))) / sin(q[3])^2)^(big(1) / 4)
    up(q) = SVector(big(-1), Complex{BigFloat}(0, -1 / sin(q[3])))      # q^A
    down(q) = SVector(big(-1), Complex{BigFloat}(0, -sin(q[3])))        # q_A
    function fields(q)
        local J, dr         # a closure would share these with the lines below it
        gu = inv(pullback(q))
        dr = SVector(ntuple(a -> central(r, q, a, big"1e-14"), Val(4)))
        gur = sum(gu[1, :] .* dr)
        grr = dot(dr, gu * dr)
        grA = gu[SVector(3, 4), :] * dr
        J = sum(transpose(up(q)) * angular(pullback(q)) * up(q)) / 2r(q)^2
        return SVector{4,Complex{BigFloat}}(-log(-gur) / 2, sum(down(q) .* grA) / gur,
                                            (-grr / gur - 1) / r(q), J), dr
    end
    q = SVector{4,BigFloat}(t, 0, θ, φ)
    (β, U, W, J), dr = fields(q)
    first4(q) = fields(q)[1]
    d = central(first4, q, 2, big"1e-9") / dr[2]
    H = central(first4, q, 1, big"1e-9")[4]
    R0 = r(q)
    K = sqrt(1 + abs2(J))
    Q = R0^2 * exp(-2β) * (K * d[2] + J * conj(d[2]))
    ðR = sum(up(q) .* dr[SVector(3, 4)])
    data = (; R=R0, ∂uR=dr[1], ðR, β, Q, U, W, J, H, ∂rβ=d[1], ∂rU=d[2], ∂rJ=d[4],
            Hr=H - dr[1] * d[4])
    return map(ComplexF64, data)
end
