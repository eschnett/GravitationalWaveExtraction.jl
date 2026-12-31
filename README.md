# GravitationalWaveExtraction.jl

[![CI](https://github.com/eschnett/GravitationalWaveExtraction.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/eschnett/GravitationalWaveExtraction.jl/actions/workflows/CI.yml)
[![codecov](https://codecov.io/gh/eschnett/GravitationalWaveExtraction.jl/graph/badge.svg)](https://codecov.io/gh/eschnett/GravitationalWaveExtraction.jl)

`GravitationalWaveExtraction` extracts gravitational waves from a numerical-relativity
simulation, written as a companion to
[TreeGeneralizedHarmonic](https://github.com/eschnett/TreeGeneralizedHarmonic.jl).
Its waveform comes from **Cauchy-characteristic extraction**: metric data on a
worldtube sphere in the Cauchy run are evolved along outgoing null cones to
future null infinity, where the strain, the news and the Weyl scalars
`Ψ₄ … Ψ₀` are read off. `Ψ₄` on the same spheres, at finite radius, is a
cross-check.

**Contents**

- [What it does](#what-it-does)
- [Extracting a waveform](#extracting-a-waveform)
- [Status](#status)
- [Documents](#documents)

## What it does

The package never sees a mesh. A solver hands it a *provider*, a function that
returns the metric and its first derivatives at a batch of points, and the
package does the rest in three layers, each usable without the next:

1. **Worldtube data:** spheres, sampling, spin-weighted modes and HDF5 files
   that a restarted run appends to.
2. **`Ψ₄` at finite radius,** the ADM surface integrals and the radiated
   energy and momenta.
3. **Cauchy-characteristic extraction:** the Bondi–Sachs data on the
   worldtube, the hypersurface equations on each null cone, the evolution in
   retarded time, and the waveform at future null infinity in a Bondi frame.

It can also write its worldtube data in the format of
[SpECTRE](https://spectre-code.org)'s standalone CCE.

## Extracting a waveform

From a worldtube file to the modes of the strain, the news and `Ψ₄ … Ψ₀`:

```julia
using GravitationalWaveExtraction
extract_waveform("WorldtubeR0100.h5", "WaveformR0100.h5")
w = read_waveform("WaveformR0100.h5")
w.t, w[:strain, 2, 2]
```

Run again, it continues from its checkpoint with what the worldtube file has
gained since, so it can follow a simulation that is still running.

## Status

The package is new and has not been used on a binary. On analytic worldtubes
it reproduces the linearised Bondi–Sachs solution and the Teukolsky wave,
gives no news for pure-gauge motion, and agrees with SpECTRE's CCE on the
same worldtube data for the strain, the news and `Ψ₄ … Ψ₂`. `Ψ₀` needs
`reset = :linear`, which is not the default, or much shorter steps. It runs in `Float64` on one CPU thread.

## Documents

- [`CODE.md`](CODE.md) is the design: the conventions, every formula with
  its source, the measured numbers, and where the papers disagree.
- [`PLAN.md`](PLAN.md) is the work breakdown and what each step found.
- [`HISTORY.md`](HISTORY.md) records what was decided, when and why.
- [`CLAUDE.md`](CLAUDE.md) has the commands and the sharp edges.
