# The worldtube data at the points of a sphere. `CODE.md`, "The sampled
# quantities", has the formulas.

"""
    WorldtubeValues

The worldtube data at one point: the metric `g`, the lapse `α` and the shift
`β` (`β^i`, index up), each with its derivative along the sphere's radius
(`∂rg`, `∂rα`, `∂rβ`) and in time at fixed Cartesian coordinates (`∂tg`, `∂tα`,
`∂tβ`).
"""
struct WorldtubeValues
    g::SMatrix{4,4,Float64,16}
    ∂rg::SMatrix{4,4,Float64,16}
    ∂tg::SMatrix{4,4,Float64,16}
    α::Float64
    ∂rα::Float64
    ∂tα::Float64
    β::SVector{3,Float64}
    ∂rβ::SVector{3,Float64}
    ∂tβ::SVector{3,Float64}
end

# The derivatives of the lapse and the shift along whatever `dg` is the
# derivative of the metric along.
@inline function lapse_shift_derivative(dg::SMatrix{4,4}, α, β, γu)
    dgt = dg[SVector(2, 3, 4), 1]
    dγβ = dg[SVector(2, 3, 4), SVector(2, 3, 4)] * β
    dα = -(dg[1, 1] - 2 * dot(β, dgt) + dot(β, dγβ)) / (2α)
    dβ = γu * (dgt - dγβ)
    return dα, dβ
end

"""
    WorldtubeValues(jet, n)

The worldtube data from a provider's `jet` at the point where the sphere's
coordinate unit normal is `n`.
"""
function WorldtubeValues(jet::MetricJet, n::SVector{3})
    α, β, _, γu = lapse_shift(jet.g)
    ∂rg = along(jet.∂g, n)
    ∂rα, ∂rβ = lapse_shift_derivative(∂rg, α, β, γu)
    ∂tα, ∂tβ = lapse_shift_derivative(jet.∂tg, α, β, γu)
    return WorldtubeValues(jet.g, ∂rg, jet.∂tg, α, ∂rα, ∂tα, β, ∂rβ, ∂tβ)
end

"""
    WorldtubeSample

What [`sample`](@ref) returns: the time `t`, the `sphere`, the provider's
answer `jets` and the [`WorldtubeValues`](@ref) `values`, both matrices over the
sphere's points.
"""
struct WorldtubeSample{J<:MetricJet}
    t::Float64
    sphere::ExtractionSphere
    jets::Matrix{J}
    values::Matrix{WorldtubeValues}
end

"""
    sample(provider, sphere, t) -> WorldtubeSample

Ask `provider` for the metric at the points of `sphere`, in one call, and form
the worldtube data from the answer. `t` is the time the provider is bound to; it
is recorded and cannot be checked.
"""
function sample(provider, sphere::ExtractionSphere, t::Real)
    jets = provider(sphere.points)
    jets isa AbstractArray && size(jets) == size(sphere.points) || throw(ArgumentError(
        "a provider returns an array of the shape of its query, " *
        "$(size(sphere.points)), and this one returned a $(summary(jets))"))
    eltype(jets) <: MetricJet && isconcretetype(eltype(jets)) || throw(ArgumentError(
        "a provider returns an array of MetricJet1 or of MetricJet2, and this " *
        "one returned elements of type $(eltype(jets))"))
    return worldtube_sample(Matrix(jets), sphere, Float64(t))
end

worldtube_sample(jets::Matrix{J}, sphere, t) where {J<:MetricJet} =
    WorldtubeSample{J}(t, sphere, jets, WorldtubeValues.(jets, sphere.normals))
