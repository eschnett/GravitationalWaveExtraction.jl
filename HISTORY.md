# TreeWaveExtract — History

**Contents**

- [Origin](#origin)
- [Step 0 — Scaffolding and conventions](#step-0--scaffolding-and-conventions)
- [Step 1 — Spheres and worldtube data](#step-1--spheres-and-worldtube-data)
- [Step 2 — Finite-radius `Ψ₄`](#step-2--finite-radius-ψ₄)

## Origin

Planned on 2026-12-30 as a companion to TreeGeneralizedHarmonic, whose step B6
(`Ψ₄` and the sphere extraction) moves here. Erik accepted the plan's open
items the same day; `PLAN.md`, "What Erik decided", lists them.

## Step 0 — Scaffolding and conventions

**2026-12-30.** The skeleton's `hello` and `domath` went. The package got its
dependencies, a test suite that selects files by name, a CI file, `CLAUDE.md`,
this file, and `CODE.md`, which takes over the design from `PLAN.md`.

**The conventions were checked, not copied.** `test/conventions_tests.jl`
verifies the harmonics, `ð`, the dyad and the grid numerically. The dyad is
SpECTRE's, `q^A = (−1, −i/sin θ)`, because AbstractSphericalHarmonics' `ð` is
the derivative along that one, and its harmonics are SpECTRE's too, so that no
sign has to be converted between the two codes.

**What the sources turned out to say:**

- The plan's citations were right in volume and page. Corrected: the fifth
  author of the SpECTRE paper is N. Vu in the journal (N. Fischer on arXiv).
  Added: the arXiv numbers, the correction to Moxon et al. (2020), the misprint
  in the journal's title of Ruiz et al., and Goldberg et al. (1967).
- SpECTRE's list of analytic solutions was right and lacked
  `RobinsonTrautman`.
- The plan's `Ψ₄ = ∂_t² h̄` has the wrong spin weight on the right for
  `h = h₊ − i h×`; `CODE.md` has `∂_t² h`, up to the sign that step 2 fixes.
- Moxon et al. (2020) contradict themselves in `K` and in `H̆`; `CODE.md`,
  "Where the papers disagree", says which form is followed.

**Proposed by step 0:**

- `H` without a mark is `∂_u J` at fixed `y`, the quantity that is stepped.
- The test runner is plain: no tiers, no machine-wide lock and no use of
  TreeAMR's shared test code, which would make the tests depend on TreeAMR.
- `[compat] HDF5 = "0.17"`, the siblings' bound, although 0.18 is released.
- The CI file keeps the siblings' two runs, a quick one and a scheduled one,
  without their tiers, in the slot after TreeMultiPatch's.
- The conventions are tested in a file of their own beside the scaffolding's.

## Step 1 — Spheres and worldtube data

**2026-12-30.** The spheres, the provider interface with its two kinds and the
analytic providers, the sampled quantities, their modes and the worldtube file.
The formulas and the measured numbers are in `CODE.md`, "The worldtube data".

**What it found:**

- **The transforms are not safe under threads at all.** `CODE.md` had, from
  reading the source, that only the first transform of a pair `(s, ℓ_max)` is
  not. The test of several tasks at once failed with a lock in place, which
  led to the measurements now under "Known limitations": the backend's OpenMP
  step fails when it is entered from tasks on several threads, under a lock
  too. A lock and one OpenMP thread are right, and no slower.
- **SpacetimeMetrics has no derivatives of the lapse and the shift.** `PLAN.md`
  asks for a comparison with them; the tests difference its `adm_decompose` in
  `BigFloat` instead.
- **SpacetimeMetrics' second derivatives take 10 to 25 s to compile** for each
  type of metric, so the second kind is tested on one hole, the most general.

**Proposed by step 1:**

- The provider's layout: arrays of the structs `MetricJet1` and `MetricJet2`,
  the derivative's index last, `Float64`, and `∂_t² g` in neither.
- The provider is not asked for its time; `sample` is told it.
- The analytic providers are a package extension on SpacetimeMetrics as a weak
  dependency.
- FastTransforms is a direct dependency, for `ft_set_num_threads`.
- All 42 quantities are transformed and stored, the lapse and the shift among
  them although the metric determines them.
- The file's layout, and that `t` is in every dataset's rows.
- A restart compares times exactly. A file never overwrites another, and a last
  row that only some datasets have is left out with a warning.

## Step 2 — Finite-radius `Ψ₄`

**2026-12-30.** `Ψ₄` pointwise and in modes, the ADM integrals, and the radiated
energy and momenta. The design came from TreeGeneralizedHarmonic's `CODE.md`,
"The waveform". The formulas and the numbers are in `CODE.md`, "`Ψ₄` at finite
radius".

**The convention is fixed:** `Ψ₄ = −∂_t² (h₊ − i h×)`, measured on the Teukolsky
wave. It is the sign step 0 inferred from Moxon et al. (2020), whose tetrad turned
out to be this one at leading order.

**What it found:**

- **WeylScal4's Gram–Schmidt starts from `e_φ`,** not from `r̂`, by its source. The
  design's "Gram–Schmidt from `r̂`, as WeylScal4 builds it" says both; WeylScal4 was
  followed.
- **The Teukolsky wave's other modes are not all at roundoff,** as `PLAN.md` asks.
  The wave solves the equations to first order only, so its `m = 0`, even modes
  are there at second order in the amplitude. The tests assert that scaling, and
  roundoff for the rest. The same holds pointwise against the Riemann tensor.
- **The linearised ADM integrals have no `1/R` error on Kerr-Schild holes.**
  `PLAN.md` asks for the `1/R` approach; the integrals with the physical metric
  have one, and both forms are there.
- **SpacetimeMetrics' `boost(m, v)` moves the hole at `−v`.** A momentum of the wrong
  sign in the first run of the tests was the test's.
- **The Riemann tensor takes 55 s to compile** for each type of metric, on top of the
  second derivatives' 25. The tests hide the type, `test/helpers/opaque.jl`, which
  makes it once for the suite; step 1's tests of the second kind do so too.

**Proposed by step 2:**

- The modes are transformed at the sphere's own `ℓ_max` and cut to `ℓ ≤ 8`.
- The ADM integrals have two forms, `:linear` the default, are taken from the
  `(0, 0)` mode, and are about the sphere's centre, not the coordinates' origin.
- The radiated quantities are integrated by the trapezoidal rule, and
  `RadiatedIntegrals` is a mutable struct advanced by `push!`.
- Nothing of this layer is written to a file yet.
