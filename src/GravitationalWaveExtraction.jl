"""
    GravitationalWaveExtraction

Gravitational-wave extraction for TreeGeneralizedHarmonic:
Cauchy-characteristic extraction from worldtube data, with `Ψ₄` at finite
radius as a cross-check. `CODE.md` is the design. So far there are the
worldtube data: [`ExtractionSphere`](@ref), [`sample`](@ref),
[`worldtube_modes`](@ref) and the files, [`open_worldtube`](@ref) and
[`read_worldtube`](@ref); `Ψ₄` at finite radius: [`psi4_modes`](@ref),
[`adm_integrals`](@ref) and [`RadiatedIntegrals`](@ref); the worldtube files
SpECTRE's characteristic code reads: [`write_spectre`](@ref); the Bondi–Sachs data on
the worldtube: [`bondi_worldtube`](@ref); the hypersurface equations on a null cone:
[`solve_cone`](@ref); the evolution from cone to cone: [`CharacteristicEvolution`](@ref) and
[`evolve!`](@ref); and the waveform at future null infinity: [`extract_waveform`](@ref), from a
worldtube file to a waveform file, with [`PartiallyFlatGauge`](@ref) and
[`ScriObserver`](@ref) underneath.
"""
module GravitationalWaveExtraction

using AbstractSphericalHarmonics
# Loaded for its extension of AbstractSphericalHarmonics: the transforms on an
# `EquiangularGrid` exist only once this package is loaded.
import FastSphericalHarmonics
using FastTransforms: ft_fftw_plan_with_nthreads, ft_set_num_threads
using HDF5
using LinearAlgebra
using StaticArrays

export ExtractionSphere
export MetricJet1, MetricJet2, metric_time_derivative, analytic_provider
export WorldtubeValues, WorldtubeSample, sample
export WORLDTUBE_QUANTITIES, WorldtubeModes, worldtube_modes
export WorldtubeFile, WorldtubeSeries, open_worldtube, read_worldtube
export psi4, Psi4Modes, psi4_modes
export ADMIntegrals, adm_integrals
export RadiatedIntegrals, radiated_flux
export SpectreFile, open_spectre, write_spectre, spectre_points, spectre_filename
export BONDI_QUANTITIES, BondiWorldtube, bondi_worldtube, bondi_modes
export NullCone, ConeFilter, ConeFields, solve_cone, filter_cone
export WorldtubeSource, FileSource, ProviderSource
export ConeGauge, WorldtubeGauge, SolvedCone
export CharacteristicEvolution, evolve!, inverse_cubic
export save_checkpoint, load_checkpoint
export PartiallyFlatGauge, flatten_scri
export SCRI_QUANTITIES, ScriObserver, ScriWaveform, waveform, bianchi_residuals
export WaveformFile, open_waveform, read_waveform, StridedSource, extract_waveform

include("sphere.jl")
include("provider.jl")
include("sample.jl")
include("modes.jl")
include("file.jl")
include("weyl.jl")
include("adm.jl")
include("radiation.jl")
include("spectre.jl")
include("bondi.jl")
include("cone.jl")
include("hypersurface.jl")
include("evolution.jl")
include("interpolation.jl")
include("flat_gauge.jl")
include("scri.jl")
include("waveform.jl")

end # module GravitationalWaveExtraction
