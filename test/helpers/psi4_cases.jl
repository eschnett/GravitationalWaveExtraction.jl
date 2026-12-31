# The metrics and samples of `Ψ₄` at finite radius, for `psi4_tests` and `riemann_tests`.

using SpacetimeMetrics: KerrSchild, boost, rotate, translate
using StaticArrays: SVector
using GravitationalWaveExtraction

isdefined(@__MODULE__, :OpaqueMetric) || include("opaque.jl")
isdefined(@__MODULE__, :TeukolskyWave) || include("teukolsky.jl")

const WAVE_WIDTH = 1.0
wave(a) = OpaqueMetric(TeukolskyWave(; amplitude=a, width=WAVE_WIDTH))
second_kind(m, sphere, t) = sample(analytic_provider(m, t; order=2), sphere, t)

# A spinning, boosted hole off the origin.
const KERR = OpaqueMetric(
    translate(boost(rotate(KerrSchild(1.0, 0.8), 0.3, 0.7, 0.2), SVector(0.3, 0.1, -0.2)),
              SVector(0.0, 1.0, -2.0, 0.5)))
