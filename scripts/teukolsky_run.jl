# What the scripts of the Teukolsky run through SpECTRE share: the wave, the two
# worldtubes and the wave's strain at scri⁺. `CODE.md`, "The reference run", has the
# reasons for the numbers.

using SpacetimeMetrics
using StaticArrays
using GravitationalWaveExtraction

include("../test/helpers/teukolsky.jl")

const WAVE = TeukolskyWave(; amplitude=1e-3, width=4.0)
const RADII = (50, 100)
# The Cartesian components of the metric have ℓ ≤ 4 only, to first and every order.
const SPHERE_LMAX = 8
const SPECTRE_FILE_LMAX = 12
const CADENCE = 1 // 8
# The pulse passes the worldtube at `t = R`; eight widths before and after, it is
# below `10⁻²²` of its peak.
worldtube_times(R) = (R - 32):CADENCE:(R + 32)

"""
    analytic_strain_20(u)

The `(2, 0)` mode, spin `−2`, of `r (h₊ − i h×)` of `WAVE` at scri⁺ and retarded time
`u = t − r`: of `¾ sin²θ F⁗(u)`, with `₋₂Y₂₀ = √(15/32π) sin²θ`. Only the outgoing half
`F(t − r)` of the regular wave reaches scri⁺. All other modes are zero.
"""
analytic_strain_20(u) = 3 / 4 * sqrt(32π / 15) * teukolsky_derivatives(WAVE, float(u), Val(5))[5]
