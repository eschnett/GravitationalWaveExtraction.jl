# Evolutions whose exact J is known on any cone without a field equation, and worldtubes
# with something wrong with them, for `evolution_tests` and `scripts/check_evolution.jl`.

using Random: Xoshiro
using SpacetimeMetrics: KerrSchild, translate
using StaticArrays
using GravitationalWaveExtraction
using GravitationalWaveExtraction: BondiWorldtube, ConeGauge, WorldtubeSource

isdefined(@__MODULE__, :cone_volume) || include("cone_volume.jl")

"""
    Moving(metric, radius)

A worldtube of the coordinate `radius` about the origin in `metric`, an evolution from which
can be compared with [`exact_J`](@ref) at any time.
"""
struct Moving{M}
    metric::M
    radius::Float64
end
tube(c::Moving, lmax) = ExtractionSphere((0, 0, 0), c.radius, lmax)

const WAVY = Moving(wavy_flat_space(), 5.0)
const BOUNCING = Moving(bouncing(), 15.0)
const ROTATING = Moving(rotating(), 15.0)
# A hole that goes round on a circle of radius 1 with the angular velocity 0.1.
const ORBITING =
    Moving(rotating(translate(KerrSchild(1.0), SVector(0.0, 1.0, 0.0, 0.0))), 15.0)

"""
    exact_volume(case, u; lmax = 24)
    exact_J(volume, cone)
    exact_J(case, u, cone; lmax = 24)

`J` on the cone at `u` from the null rays, followed at the resolution `lmax`.
"""
exact_volume(c::Moving, u; lmax=24) =
    cone_volume(c.metric, coordinate_sphere(tube(c, lmax)), u, lmax)
exact_J(volume, cone) = at_y(volume, cone.radial.y, GravitationalWaveExtraction.lmax(cone)).J
exact_J(c::Moving, u, cone; lmax=24) = exact_J(exact_volume(c, u; lmax), cone)

# The worldtube of `metric` from `u0` to `u1` for Runge–Kutta steps of `h`.
function worldtube_source(metric, sphere, u0, u1, h)
    times = range(u0, u1; length=2 * round(Int, (u1 - u0) / h) + 1)
    return ProviderSource(t -> analytic_provider(metric, t), sphere, times)
end
worldtube_source(c::Moving, cone::NullCone, u0, u1, h) =
    worldtube_source(c.metric, tube(c, GravitationalWaveExtraction.lmax(cone)), u0, u1, h)

"""
    NoisySource(source, ε)

`source` with noise, a normal deviate times `ε`, in every field the hierarchy takes at every
point and sample, and `ε R` in `R`. The noise of a sample is the same each time.
"""
struct NoisySource{S<:WorldtubeSource} <: WorldtubeSource
    source::S
    ε::Float64
end
Base.length(s::NoisySource) = length(s.source)
function Base.getindex(s::NoisySource, n::Integer)
    b = s.source[n]
    rng = Xoshiro(n)
    noise(f) = f + s.ε * randn(rng, eltype(f), size(f))
    noisy = map(fieldnames(BondiWorldtube)) do name
        f = getfield(b, name)
        name in (:t, :sphere) ? f : name === :R ? f .* noise(one.(f)) : noise(f)
    end
    return BondiWorldtube(noisy...)
end

"""
    Unpinned()

The worldtube's gauge without the step that sets `J` at `y = −1` to the worldtube's.
"""
struct Unpinned <: ConeGauge end
GravitationalWaveExtraction.boundary_J(::Unpinned, cone, b, extra) = nothing
