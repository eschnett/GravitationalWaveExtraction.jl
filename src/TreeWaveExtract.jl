"""
    TreeWaveExtract

Gravitational-wave extraction for TreeGeneralizedHarmonic:
Cauchy-characteristic extraction from worldtube data, with `Ψ₄` at finite
radius as a cross-check. `CODE.md` is the design. So far there are the
worldtube data: [`ExtractionSphere`](@ref), [`sample`](@ref),
[`worldtube_modes`](@ref) and the files, [`open_worldtube`](@ref) and
[`read_worldtube`](@ref).
"""
module TreeWaveExtract

using AbstractSphericalHarmonics
# Loaded for its extension of AbstractSphericalHarmonics: the transforms on an
# `EquiangularGrid` exist only once this package is loaded.
import FastSphericalHarmonics
using FastTransforms: ft_set_num_threads
using HDF5
using LinearAlgebra
using StaticArrays

export ExtractionSphere
export MetricJet1, MetricJet2, metric_time_derivative, analytic_provider
export WorldtubeValues, WorldtubeSample, sample
export WORLDTUBE_QUANTITIES, WorldtubeModes, worldtube_modes
export WorldtubeFile, WorldtubeSeries, open_worldtube, read_worldtube

include("sphere.jl")
include("provider.jl")
include("sample.jl")
include("modes.jl")
include("file.jl")

end # module TreeWaveExtract
