# What a provider returns, and the algebra a solver's adapter needs.
# `CODE.md`, "The provider", has the interface.

"""
    MetricJet1(g, ∂g, ∂tg)

The metric and its first derivatives at one point, the first kind of value a
provider returns: `g[a, b] = g_ab`, `∂g[a, b, i] = ∂_i g_ab` and
`∂tg[a, b] = ∂_t g_ab`, in Cartesian components with `a, b` over `(t, x, y, z)`
and `i` over `(x, y, z)`.

A provider is a callable, bound to one time, that takes an array of
`SVector{3,Float64}` and returns an array of the same shape of `MetricJet1` or
of [`MetricJet2`](@ref).
"""
struct MetricJet1
    g::SMatrix{4,4,Float64,16}
    ∂g::SArray{Tuple{4,4,3},Float64,3,48}
    ∂tg::SMatrix{4,4,Float64,16}
end

"""
    MetricJet2(g, ∂g, ∂tg, ∂∂g, ∂∂tg)

The second kind of value a provider returns: [`MetricJet1`](@ref)'s fields and
`∂∂g[a, b, i, j] = ∂_i ∂_j g_ab` and `∂∂tg[a, b, i] = ∂_i ∂_t g_ab`. `Ψ₄` at
finite radius needs it; the worldtube data do not.
"""
struct MetricJet2
    g::SMatrix{4,4,Float64,16}
    ∂g::SArray{Tuple{4,4,3},Float64,3,48}
    ∂tg::SMatrix{4,4,Float64,16}
    ∂∂g::SArray{Tuple{4,4,3,3},Float64,4,144}
    ∂∂tg::SArray{Tuple{4,4,3},Float64,3,48}
end

const MetricJet = Union{MetricJet1,MetricJet2}

"""
    analytic_provider(m::AbstractMetric, t; order = 1)

The provider of SpacetimeMetrics' metric `m` at time `t`, with the derivatives
by automatic differentiation: of [`MetricJet1`](@ref) for `order = 1` and of
[`MetricJet2`](@ref) for `order = 2`.

The method is in a package extension and exists once SpacetimeMetrics is
loaded.
"""
function analytic_provider end

# The spatial metric, its inverse, the shift β^i and the lapse of a 4-metric.
@inline function lapse_shift(g::SMatrix{4,4})
    γ = g[SVector(2, 3, 4), SVector(2, 3, 4)]
    γu = inv(γ)
    βl = g[SVector(2, 3, 4), 1]
    β = γu * βl
    α = sqrt(dot(β, βl) - g[1, 1])
    return α, β, γ, γu
end

"""
    metric_time_derivative(g, ∂g, Π) -> ∂tg

`∂_t g_ab = β^i ∂_i g_ab + (α/√γ) Π_ab` at one point, for a solver that evolves
`Π_ab = √γ n^μ ∂_μ g_ab`, as TreeGeneralizedHarmonic does. `g` and `Π` are 4×4
and `∂g[a, b, i] = ∂_i g_ab`; the lapse, the shift and `√γ` are those of `g`.
"""
@inline function metric_time_derivative(g::SMatrix{4,4}, ∂g::StaticArray{Tuple{4,4,3}},
                                        Π::SMatrix{4,4})
    α, β, γ, _ = lapse_shift(g)
    return along(∂g, β) + (α / sqrt(det(γ))) * Π
end

# `v^i ∂_i g_ab`.
@inline along(∂g::StaticArray{Tuple{4,4,3}}, v::SVector{3}) =
    SMatrix{4,4}(∂g[a, b, 1] * v[1] + ∂g[a, b, 2] * v[2] + ∂g[a, b, 3] * v[3]
                 for a in 1:4, b in 1:4)
