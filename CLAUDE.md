# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

**Contents**

- [Read first, and where things go](#read-first-and-where-things-go)
- [What this is](#what-this-is)
- [Commands](#commands)
- [Rules and sharp edges](#rules-and-sharp-edges)
- [Repository facts](#repository-facts)

## Read first, and where things go

Read `CODE.md` before changing anything non-trivial, its "Conventions" before
writing any formula. `CODE.md` is the current design in the present tense,
`PLAN.md` the work breakdown, `HISTORY.md` who decided what and when. Every
fact lives in one file. Keep the tables of contents current. The style is the
sibling Tree* packages': 4-space indent, about 90 columns, prose-first
docstrings, `ArgumentError`s that say why, testsets named as claims, each
opening with a comment naming the failure it guards.

## What this is

Gravitational-wave extraction for TreeGeneralizedHarmonic, by
Cauchy-characteristic extraction, with `Ψ₄` at finite radius as a cross-check.
The solver depends on this package, never the other way round.

## Commands

The tests run in tiers, each within a budget, by the rules of TreeAMR's
[`TESTING.md`](https://github.com/eschnett/TreeAMR.jl/blob/main/TESTING.md), which hold for
every Tree* repository; `CODE.md`, "Tests", says what is in which tier here. The tier variable
is `GRAVITATIONALWAVEEXTRACTION_TEST_TIER` (`quick` unless set; `gate`; `full` is the same set as `gate`). A
run sizes itself by its core budget (`TREE_TEST_CORES`, three unless set), never by the machine,
and takes the machine-wide test lock, waiting for it while another run holds it. The layout over
processes, the tiers and the lock are TreeAMR's shared test code, `test/shared/TreeTests.jl`,
which `test/runtests.jl` includes from the TreeAMR in the test environment. **No test starts
subprocesses**, so there is no MPI run and nothing beside the test processes counts against the
budget.

**Before opening a pull request, the local run**: the quick tier (two minutes in three
processes; the budget is five):

```bash
JULIA_NUM_PRECOMPILE_TASKS=3 julia --project=. -e 'using Pkg; Pkg.test()'
```

One file or several, in one process (once per checkout, first
`julia --project=test -e 'using Pkg; Pkg.instantiate()'`), in the quick tier or with its gate
testsets too. The gate tier is not run as a suite on the laptop:

```bash
julia --project=test test/runtests.jl conventions_tests
```

```bash
GRAVITATIONALWAVEEXTRACTION_TEST_TIER=gate julia --project=test test/runtests.jl scri_tests
```

A new test file is `test/<name>_tests.jl` and one line in `TEST_FILES` in
`test/test_groups.jl`; the suite fails on one that is not listed. It includes no helper: every
test process has the files of `TEST_HELPERS` already, and what a second test file uses goes into
one of them.

**Before a merge, the gate**: the gate tier on a cluster, on the pull request's head commit, as
`jobs/gate.toml` (one CPU node: bounds-checked at one thread, and on four threads). There is no
`jobs/gate-gpu.toml`, since the package has no device code. `ci/gate.sh` runs TreeAMR's script on
this repository, from the test environment, which must be instantiated: it snapshots the commit,
submits and reports; with `--post` it sets the commit status `gate`, which a session may do on
the head commit of a pull request it opened and nowhere else. `TESTING.md` is the standing answer
for these jobs:

```bash
ci/gate.sh submit --site symmetry --post
```

```bash
ci/gate.sh collect --site symmetry --post
```

**The full run** is the gate's, since no test is longer: there is no `jobs/full.toml`.

**On GitHub** (`.github/workflows/CI.yml`) the quick run is every pull request's and every push's
to `main`, and the scheduled run is the gate tier, daily if `main` changed and every Monday.
Either by hand, which is Erik's to allow as a push is:

```bash
gh workflow run CI.yml -f run=quick
```

```bash
gh workflow run CI.yml -f run=scheduled
```

The Teukolsky wave through SpECTRE's CCE (`CODE.md`, "The reference run"), in this order;
the second needs SpECTRE's release executables and Linux, the others the tests' project:

```bash
julia --project=test scripts/write_teukolsky_worldtube.jl DATA
sbatch --export=ALL,SPECTRE=/path/to/CceExecutables,DATA=DATA scripts/spectre/run_spectre_cce.sh
julia --project=test scripts/check_spectre_points.jl DATA/R0100/points_R0100.txt 100 12
julia --project=test scripts/compare_strain.jl DATA/R0100/CharacteristicExtractReduction.h5 100
```

And SpECTRE's Bondi–Sachs data on the worldtube against this package's:

```bash
julia --project=test scripts/compare_bondi.jl WORLDTUBE.h5 DATA/R0100/BondiCceR0100.h5
```

The hypersurface equations against exact solutions, at more resolutions than the suite has,
and their cost:

```bash
julia --project=test --threads=6 scripts/check_cone.jl accuracy
```

```bash
julia --project=test scripts/check_cone.jl cost
```

The evolution in retarded time: accuracy, the long runs, noise, the step limit and the cost, each
a part that can be named alone (`long`, `noise` and `steplimit` take up to 20 minutes each):

```bash
julia --project=test --threads=6 scripts/check_evolution.jl
```

A waveform from a worldtube file, which goes on from its checkpoint when it is run again (`CODE.md`,
"How to extract a waveform"):

```bash
julia --project=. scripts/extract_waveform.jl WORLDTUBE.h5 WAVEFORM.h5
```

And against SpECTRE's for the same worldtube:

```bash
julia --project=test scripts/compare_spectre.jl CharacteristicExtractReduction.h5 WAVEFORM.h5 100
```

The gauge and the waveform at more resolutions than the suite has, in parts that can be named alone
(`news`, `transient` and `long` take 5 to 10 minutes each):

```bash
julia --project=test --threads=6 scripts/check_scri.jl
```

## Rules and sharp edges

- **Work on a branch** `claude/step-N-<slug>`. No merge into `main`, no push,
  unless Erik asks. No AI attribution in commits or files.
- **A step** implements, measures, records: measured numbers go into the
  commit body and `CODE.md`. A decision `PLAN.md` leaves open is marked
  **(proposed)** in `CODE.md` and recorded in `HISTORY.md`.
- **Never loosen an assertion** to get green; report the failure.
- **Every formula from a paper** goes into `CODE.md` with its equation number
  before it is coded. The papers have misprints: `CODE.md`, "Where the papers
  disagree".
- **Spectral tests assert convergence** at three resolutions or more, down to
  a stated floor.
- **The spin weight is not stored** with a field; every transform and every
  `ð` takes it as an argument, and a wrong one is not an error.
- **AbstractSphericalHarmonics' `tensor_gradient` and `SpinTensor` have the
  opposite dyad** (`CODE.md`, "`ð` and `ð̄`").
- **`EquiangularGrid`'s quadrature is exact to `ℓ_max` only,** not for a
  product of two band-limited fields.
- **Transform only through `transform` and `evaluate`** (`src/modes.jl`).
  `ash_transform` and `ash_evaluate` called from several tasks return wrong
  numbers without an error, even under a lock, and are ten times slower (`CODE.md`, "Known
  limitations").
- **A provider's derivative index is last,** `∂g[a, b, i] = ∂_i g_ab`, and
  TreeGeneralizedHarmonic's pointwise algebra has it first.
- **`Ψ₄ = −∂_t² (h₊ − i h×)`,** and it uses the vacuum equations: on a metric that
  solves them only approximately it is off by half the Ricci tensor.
- **`radial_triad`'s default `e_r` is not the sphere's unit normal;** with
  `tetrad = :normal` it is (`CODE.md`, "The tetrad and `Ψ₄`").
- **`H` is `∂_u J` at fixed `y`;** `Hr` is the one at fixed Bondi radius, which the papers
  and the linearised solution's closed form mean.
- **`∂_r β = +(r/8)(…)`:** Moxon et al. (2020), Eqs. (52), (53) and (72b), have the wrong
  sign (`CODE.md`, "Where the papers disagree").
- **Take the `H` equation from `CODE.md`,** "The hierarchy": Moxon et al. (2020), Eqs. (66c) and
  (67), have three misprints in it. A change to any hypersurface equation has to pass
  `hypersurface_tests`' flat-space case; the bouncing hole does not see every term.
- **`J` at `y = −1` is set to the worldtube's after each step,** with the correction spread along the
  ray, `reset = :linear`. Never change `J` at one radial point alone: the kink is multiplied by `R³`
  and a third derivative in `Ψ₀` (`CODE.md`, "The reset and `Ψ₀`"). An old checkpoint goes on with
  `:point`, which does that. A gauge that changes
  `J` there has to define `boundary_J` along with `inner_boundary` and `outer_boundary!`
  (`CODE.md`, "What a gauge can change").
- **`a` and `b` of the partially flat gauge are not spin-weighted fields:** never transform them, only
  products in which the dyad at the other point cancels.
- **Do not filter the map `directions`.** Its generator is filtered, as a field of spin 1 (`CODE.md`,
  "The filter and the map").
- **`Ψ₀` and the gauge transformation are misprinted in both papers;** take them from `CODE.md`.
- **The linearised solution's `u` is `t − r`,** and the evolution's is the worldtube's `t`.
- **`ð` in the hypersurface equations is at fixed `r`,** the grid's at fixed `y`:
  `angular_at_r` and `angular_derivatives` in `src/cone.jl`.
- **Take the linearised solution from `test/helpers/bondi_solutions.jl`,** not from the
  paper or SpECTRE, whose `W₃` is misprinted.
- **SpacetimeMetrics' `boost(m, v)` moves the hole at `−v`.**
- **Wrap a metric in `OpaqueMetric`** (`test/helpers/opaque.jl`) before asking for
  its second derivatives or its Riemann tensor in a test: 80 s of compiling
  otherwise, for each type of metric. What needs the Riemann or the Ricci tensor goes into
  `riemann_tests`, which is the gate's: a process takes 5 GB to compile it.
- **SpECTRE's nodal files have `φ` fastest,** although its tutorial says `θ`
  (`CODE.md`, "SpECTRE's worldtube file"). Its strings have to be ASCII, which HDF5.jl's
  are not by default.
- **FastSphericalHarmonics looks unused** in `src/`; loading it is what makes
  the transforms exist.

## Repository facts

- The remote is `git@github.com:eschnett/GravitationalWaveExtraction.jl.git` (public; made
  2026-12-30 as `TreeWaveExtract.jl`, the package's name until 2026-12-31). A push is
  Erik's to allow, each time. `main` requires the `gate` status
  (branch protection since 2026-12-31, as in the siblings: not strict, and an
  administrator may merge past it, which is the waiver).
- **Coverage** is the scheduled run's: one Linux cell without bounds checks, uploaded to
  Codecov with the repository secret `CODECOV_TOKEN`, which is Erik's to set. Without it the
  upload fails and the run stays green. `codecov.yml` turns off Codecov's comments on pull
  requests, as in the siblings.
- **The package was `TreeWaveExtract`.** It depends on no Tree* package; only its tests
  take TreeAMR, for the shared runner. The UUID is unchanged. Two paths on Symmetry keep
  the old name (`scripts/spectre/symmetry_job.sh`).
- `Manifest.toml` files are gitignored. `test/Project.toml` takes the package
  by path and SpacetimeMetrics from its GitHub `main`, through `[sources]`, and
  TreeAMR from General, for the shared test code alone.
  The sibling checkouts under `~/src/jl` are not what the tests see; do not
  edit them from here. The package itself has SpacetimeMetrics as a weak
  dependency, for the analytic providers in `ext/`.
- AbstractSphericalHarmonics comes from General, `"1.2"`. HDF5 stays at
  `"0.17"` with TreeAMR and TreeGeneralizedHarmonic.
- Julia 1.13, the floor of every Tree* package.
