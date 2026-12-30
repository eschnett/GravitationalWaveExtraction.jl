"""
    TreeWaveExtract

Gravitational-wave extraction for TreeGeneralizedHarmonic:
Cauchy-characteristic extraction from worldtube data, with `Ψ₄` at finite
radius as a cross-check. `CODE.md` is the design. So far the package only
loads its dependencies; it exports nothing.
"""
module TreeWaveExtract

using AbstractSphericalHarmonics
# Loaded for its extension of AbstractSphericalHarmonics: the transforms on an
# `EquiangularGrid` exist only once this package is loaded.
import FastSphericalHarmonics
using HDF5
using LinearAlgebra
using StaticArrays

end # module TreeWaveExtract
