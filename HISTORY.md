# GravitationalWaveExtraction — History

**Contents**

- [Origin](#origin)
- [Step 0 — Scaffolding and conventions](#step-0--scaffolding-and-conventions)
- [Step 1 — Spheres and worldtube data](#step-1--spheres-and-worldtube-data)
- [Step 2 — Finite-radius `Ψ₄`](#step-2--finite-radius-ψ₄)
- [Step 3 — Worldtube files for SpECTRE's CCE](#step-3--worldtube-files-for-spectres-cce)
- [Step 4 — Bondi–Sachs data on the worldtube](#step-4--bondisachs-data-on-the-worldtube)
- [Step 5 — The null cone: grid and hypersurface solves](#step-5--the-null-cone-grid-and-hypersurface-solves)
- [Step 6 — Evolution in retarded time](#step-6--evolution-in-retarded-time)
- [The normal-based tetrad for `Ψ₄`](#the-normal-based-tetrad-for-ψ₄)
- [Step 7 — Scri⁺: gauge, news, strain, Weyl scalars](#step-7--scri-gauge-news-strain-weyl-scalars)
- [SpECTRE's reference run](#spectres-reference-run)
- [Test tiers and CI](#test-tiers-and-ci)
- [The rename to GravitationalWaveExtraction](#the-rename-to-gravitationalwaveextraction)
- [What spoils `Ψ₀`](#what-spoils-ψ₀)
- [The upstream reports](#the-upstream-reports)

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

## Step 3 — Worldtube files for SpECTRE's CCE

**2026-12-30.** The writer of SpECTRE's "metric nodal" worldtube files, the evaluation of
modes at arbitrary points, and the scripts that take the Teukolsky wave through SpECTRE and
compare the strain. The format and the numbers are in `CODE.md`, "SpECTRE's CCE as a
reference".

**SpECTRE itself was not run.** Its executables are for Linux and fetching them is Erik's
step, so the comparison of the points with `WriteCceWorldtubeCoordsToFile` and the strain's
error are open. The scripts for both are there and were run on stand-ins.

**What it found,** by reading SpECTRE's source at `c05896b`:

- **`φ` varies fastest in a row, not `θ`.** `PLAN.md` has `θ`, from SpECTRE's tutorial. The
  collocation, the reader and the program that writes the points all have `φ`; the source was
  followed.
- **The rest of the tutorial's description holds:** the datasets, the points, the number of
  columns, the ASCII legend, the file's name.
- **A nodal file is not dealiased,** whatever `LMaxFactor` says, so the file's `ℓ_max` can be
  chosen larger than the sphere's.
- **`PreprocessCceWorldtube` reads its `LMaxFactor` from `BufferDepth`,** a slip in SpECTRE that
  does not touch nodal files. It has not been reported to SpECTRE.
- **SpECTRE corrects a coefficient of Moxon et al. (2020), Eq. (94b),** for step 7.

**Proposed by step 3:**

- The file's `lmax` is the sphere's unless given, from 4 to 32.
- No restart for these files; they are made again from the package's own.
- A file name from which SpECTRE would read another radius is refused.
- The legend names the columns in their true order, unlike the tutorial's example.
- The Teukolsky helper stays in `test/helpers`, and the scripts load it from there and use the
  tests' project.
- The run's wave, amplitude `10⁻³` and width 4, its times, and `R = 50` and `100`.
- The comparison leaves out the first `8` of retarded time and prints the error with and
  without a constant offset.

## Step 4 — Bondi–Sachs data on the worldtube

**2026-12-30.** The transformation of the metric on a sphere to the Bondi–Sachs variables,
from the modes in a worldtube file or from a provider; the linearised Bondi–Sachs solution,
the bouncing and the rotating hole and the gauge wave as test metrics; and a script that
compares with SpECTRE's `BondiCceRXXXX.h5`. The formulas and the numbers are in `CODE.md`,
"The Bondi–Sachs data on the worldtube" and "The analytic worldtubes".

**It was checked against a reference that shares no formula with it:** the null rays followed
off the worldtube and everything differenced in `BigFloat`, without the field equations.

**What it found:**

- **Moxon et al. (2020) have the wrong sign in the β equation,** Eqs. (52), (53) and (72b), and in
  Eq. (21); Barkett et al. (2020) and SpECTRE's code have the right one. Step 5 has to take it
  from `CODE.md`. Several boundary formulas of their Sec. II B are misprinted besides.
- **The linearised solution's `W₃` is misprinted** in Barkett et al. (2020), Eq. (140), in three
  coefficients, and SpECTRE's `LinearizedBondiSachs` has two of them. It was derived again from
  the linearised W equation and checked by the Ricci tensor. SpECTRE has not been told.
- **The sign of a term in the linearised news,** Barkett et al. (2020), Eq. (138), is wrong too,
  and their news is half of this package's.
- **`J` and `H` of the linearised metric are off at third order in the amplitude,** not second as
  `PLAN.md` asks of `J`. The second-order term vanishes identically.
- **The linearised metric in exact Bondi–Sachs form returns its variables to rounding,** so the
  order in the amplitude is tested on the metric that is itself linear in it.
- **On and inside a horizon the affine data look regular,** `∂_λ R > 0`, although the rays do not
  leave the worldtube outwards. `N = α − β_i s^i` tells, and is checked.

**Proposed by step 4:**

- The result is one struct of values on the sphere, `BondiWorldtube`, with radial derivatives
  `∂_r` and not `∂_y`; its modes are made on request.
- The lapse and the shift in a worldtube file are not used.
- The result is on the modes' own `ℓ_max` unless a larger `lmax` is asked for.
- The analytic worldtubes stay in `test/helpers/`.
- The rotating hole and the gauge wave are built on the Kerr-Schild hole, not on the paper's
  Eddington–Finkelstein coordinates, and the gauge wave's default mass is zero.

## Step 5 — The null cone: grid and hypersurface solves

**2026-12-30.** The grid on an outgoing null cone, the three radial solvers, the angular
derivatives at fixed `r`, the filter, and the hierarchy that gives `β, Q, U, W, H` from `J` and
the worldtube's data. The equations and the numbers are in `CODE.md`, "The null cone".

**It was checked against exact nonlinear solutions without the field equations:** the null rays
followed from a worldtube out to scri⁺, in flat space from a wavy, moving surface and on two
holes. All five equations hold there to `10⁻⁹` or better, converging geometrically.

**What it found:**

- **Moxon et al. (2020) have three more misprints,** all in the `H` equation in the numerical
  coordinates, Eqs. (66c) and (67), and others in its form in `r`, Eqs. (63) and (64). Their `Q`,
  `U` and `W` equations are right, but for `Λ_W + Λ_W` in Eq. (60). SpECTRE's code has the right
  ones, and so has Appendix B of Barkett et al. (2020), which was checked too. Nobody has been told.
- **Flat space is the strictest test.** `J` on the cones of a wavy surface is as large as one
  likes, `0.3` here; on the bouncing hole it is `0.005`, and two of the misprints do not show.
- **The filter is not in Moxon et al. (2023),** where the plan and the brief have it from, but in
  Barkett et al. (2020), Sec. IV D, and in SpECTRE's code. The two filter different things.
- **`H`'s equation needs a real system of the size of the radial grid** at each angle, not twice
  that.
- **The transforms are 70 % of the cost,** the systems for `H` 2 %.

**Proposed by step 5:**

- Legendre–Gauss–Lobatto points, as SpECTRE, and collocation for all three solvers.
- `solve_cone` takes the boundary values as matrices, and forms `ðR` from `R` itself. It is in two
  stages, between which step 7 can change `U`.
- `H` alone is filtered, after its solve, with SpECTRE's defaults: `ℓ_max − 2`, `α = 35` and a
  half-power of 64.
- Products are not dealiased.
- The reference in the volume is a new helper, `test/helpers/cone_volume.jl`, in `Float64` on the
  whole cone. `null_cone.jl` was not extended.
- `scripts/check_cone.jl` has the larger comparison and the cost.

## Step 6 — Evolution in retarded time

**2026-12-30.** `J` stepped from cone to cone, from a worldtube file or an analytic provider, with
the cubic data on the first cone, a checkpoint, an observer, and the functions through which a gauge
enters. The equations and the numbers are in `CODE.md`, "The evolution in retarded time".

**It was checked against exact nonlinear solutions at a later time without the field equations:**
flat space from a wavy, moving surface, with `|J|` up to `0.28`, the bouncing hole and a hole that
goes round. The plan's stepper, two worldtube samples a step, works as planned.

**What it found:**

- **FFTW ran the transforms on several threads,** and waited for them nearly the whole time. Planned
  for one thread they are 10 to 50 times faster, and a solve of the cone 8 to 15 times. Step 5's
  cost and its estimate of three hours for `5000 M` were of that; it is half an hour.
- **The step is limited by `R`, not by `M`:** a tenth of the worldtube's radius at the highest
  resolution. The cadence of `M/8` is for the error alone.
- **`J` at the worldtube drifts** if nothing holds it, linearly by the filter and as `√u` by noise. It
  is the neutral mode of the equations. SpECTRE leaves it.
- **Without the filter the bouncing hole's error grows;** with it, none did in `1000 M`.
- **`cone_volume` started the rays inwards** for a metric in rotating coordinates that have turned by
  more than a right angle. Outwards is now away from the surface's middle. Step 5 had no such case.

**Proposed by step 6:**

- `J` at `y = −1` is set to the worldtube's own, filtered, after each step and not at the stages.
- The first cone's `J` loses the angular modes that the filter drops.
- A gauge is a type with four functions, each with a default; what it evolves is a `NamedTuple` of
  arrays, which the filter does not touch. The functions are not exported.
- An observer gets each cone once, the first one included, as a `SolvedCone`.
- `evolve!` stops at the end of the source and returns the number of steps; it does not wait.
- A step whose three samples are not at equal distances, and a `J` that is not finite, are errors.
- A checkpoint is one file that is replaced as a whole. It has the gauge's name, not the gauge.
- The third long run, of an orbiting hole, beside the plan's two, since the rotating hole has `J = 0`.

## The normal-based tetrad for `Ψ₄`

**2026-12-30.** Erik asked whether the tetrad of WeylScal4 is a good choice and what SpECTRE does,
and then for the normal-based tetrad as an option. It is `tetrad = :normal`; the default is
WeylScal4's as before, to the last bit. The formulas and the numbers are in `CODE.md`, "The
tetrad and `Ψ₄`".

**What it found:**

- **SpECTRE's `Ψ₄` has neither tetrad.** It starts from the normalised coordinate vector `x^i`, not
  the sphere's normal, and its transverse frame is from the Cartesian axes, left-handed for
  `z < 0`; its sign is the opposite one.
- **On holes the choice is worth one or two powers of the radius** less than `Ψ₄` itself, and on the
  Teukolsky wave it is of second order in the amplitude.
- **A branch on the tetrad in the default's code changed its last bits,** by the compiler alone, so
  the choice is a type inside the package.

**Proposed:** `e_φ` along the coordinate `φ` direction in both tetrads, and `Psi4Modes` without a
record of its tetrad.

## Step 7 — Scri⁺: gauge, news, strain, Weyl scalars

**2026-12-30.** The partially flat gauge, the inertial time, the strain, the news and `Ψ₄ … Ψ₀`
at scri⁺, their file, `extract_waveform` from a worldtube file to a waveform file, and the
scripts. The formulas and the numbers are in `CODE.md`, from "The partially flat gauge" on. With
it milestone W4 is met on analytic worldtubes.

**The gauge transformation was derived and then checked against null rays** from the same
worldtube with its points called by other, moving angles: all eight quantities agree to the rays'
accuracy, and did so the first time. Moving coordinates make no news: `3·10⁻⁷` in flat space on
the wavy surface, `2·10⁻⁸` on the moving holes.

**What it found:**

- **More misprints.** `Ψ₀` in the partially flat gauge has `⅛` for the printed `¼`: flat space
  has `Ψ₀ = 1.9` with the latter and `3·10⁻⁸` with the former. The `3/2` that SpECTRE has against
  both papers is right. M(B3) and M23's list of the transformation have several. SpECTRE's code
  has none of them.
- **The transformation is one of the sphere alone at fixed `y`,** so that `Ĥ` needs no radial
  derivative.
- **The map's Cartesian components must not be filtered:** the last vector harmonics are cut in
  half, and the evolution is unstable. The generator of the map is filtered instead, as a field
  of spin 1.
- **The filter has to leave `H` alone at scri⁺,** or `J` drifts there.
- **Runge–Kutta's error in a rotation depended on the latitude,** and made the news of holes in
  rotating coordinates grow, until the map's equation was made linear in the evolved vector.
- **The three Bianchi identities for `Ψ₂, Ψ₁, Ψ₀` test the worldtube too:** a solution to first
  order only violates them at second. A pulse on a flat worldtube is an exact nonlinear solution
  for a while, and is what they are tested on.
- **The cubic ansatz' transient** decays by `e` in `1.2 R` in this gauge as well.

**Proposed by step 7:**

- `∂_rJ` and `∂_rβ` in the transformation are the worldtube's, not the cone's.
- `V` is filtered as a field of spin 1; `H` keeps its values at both ends of the cone in this
  gauge, by a new function `keeps_ends` of a gauge.
- `flatten_scri` for a first cone with `J ≠ 0` at scri⁺, by Newton's method; a `J` above `10⁻³`
  there is refused.
- The inertial time starts as the worldtube's `t`, and the angles as its angles; nothing is fixed
  of the BMS frame.
- Rows at uniform inertial time from the first cone's on, by polynomials of degree 5 through six
  cones; a row waits for three cones after it.
- The names and the layout of the waveform file, seven datasets with the columns of the worldtube
  file.
- `extract_waveform` and its defaults: the file's `ℓ_max`, 12 radial points, output to `ℓ = 8`,
  steps of two samples, a row a step, a checkpoint every 200 steps beside the output. It
  continues by itself if it finds one.
- `save_checkpoint` has a keyword `also`, for what an observer keeps.
- `bianchi_residuals` with seven identities, products on a finer grid, and the size of the terms.
- `scripts/compare_spectre.jl` is new, beside `compare_strain.jl`, which is about the Teukolsky
  wave alone.
- `ðů`, which SpECTRE writes too, is not written.

## SpECTRE's reference run

**2026-12-30.** Erik asked for SpECTRE to be run on Symmetry and compared. Its release
`v2026.11.17` executables were fetched there (the tarball's SHA-256 is the release's), and one
job ran both radii of the Teukolsky wave (`scripts/spectre/symmetry_job.sh`, job 659767).

- SpECTRE read this package's files; the points' order, which rested on reading its source
  against its tutorial, is right.
- Its Bondi–Sachs data on the worldtube are this package's to rounding.
- The strain, the news and `Ψ₄ … Ψ₂` agree; this package's strain is ten times nearer the
  analytic one than SpECTRE's at its example's settings.
- `Ψ₀` at this package's defaults is wrong for a worldtube at `50 M` or beyond, and converges
  to SpECTRE's at fourth order in the step. Nothing was changed for it.
- `scripts/compare_spectre.jl` failed from the command line without `SKIP`, and was fixed.

The numbers are `CODE.md`, "What SpECTRE returned". The suite was not run again: the change
to code is in a script's command-line block, which no test runs.

## Test tiers and CI

**2026-12-30.** Erik asked for the CI to be set up by TreeAMR's `TESTING.md`, which holds for
every Tree* repository. The tests run on TreeAMR's shared test code, in a quick and a gate tier;
`.github/workflows/CI.yml` was rewritten; `jobs/gate.toml` and `ci/gate.sh` are new. The tiers,
the times and the estimate for GitHub are in `CODE.md`, "Tests".

**Superseded: step 0's plain runner,** and its CI file. Step 0 had proposed no tiers, no lock and
no use of the shared code, to keep TreeAMR out of the tests' dependencies. `TESTING.md` asks for
all three, and the tests depend on TreeAMR now; the package does not. The file's cron, 8:00 UTC,
"the slot after TreeMultiPatch's", was no longer one: the repositories run from 17:00 to 20:00,
TreeBSSN the last, and this one took 20:20.

**No macOS job.** `TESTING.md` had one macOS cell in the scheduled run until that day, when Erik
took macOS out of every repository's (TreeAMR's `HISTORY.md`, "No macOS on GitHub").

**What moved.** The comparisons with the Riemann and the Ricci tensor went from `psi4_tests`,
`bondi_tests` and `scri_tests` into `riemann_tests`, and `Ψ₄` at finite radius against that at scri⁺
from `scri_tests` to `psi4_tests`, so that each long compilation is paid for once. The Teukolsky
wave's two radii and the two moving holes became testsets of their own, for the tiers. No assertion
was dropped or changed: the five files have the same 334 as before, in six. The test files no
longer include their helpers.

**Proposed:**

- Two tiers; `full` is the gate's set, and there is no `jobs/full.toml`.
- `riemann_tests` is the gate's as a whole. It fits the quick tier's time, 145 s with it in three
  processes, and not its memory: 10.5 GB against 8.
- One quick job on GitHub, not shards.
- The gate on 12 and 40 cores of a node, nine processes each.
- No TagBot and no Dependabot: the package is not registered, and `TESTING.md` asks for neither.

**Weighed and dropped:** compiling the quick tier at `-O1` or `-O0`, as TreeGRRMHD does, which
took `riemann_tests` from 162 to 117 and 106 s and `scri_tests` from 89 to 78 s, and is not
needed; and a hint for the heap's size, which did not make the Riemann tensor's compilation small.

## The rename to GravitationalWaveExtraction

**2026-12-31.** Erik renamed the package from TreeWaveExtract: it depends on no Tree* package,
and the prefix said it did. The name says what the package does and not how, since
characteristic extraction is one of its three layers; it was free in the General registry.

- The module, its extension on SpacetimeMetrics, the tier variable
  (`GRAVITATIONALWAVEEXTRACTION_TEST_TIER`) and the format strings of the three kinds of file
  changed with it. A file written under the old name is refused by its reader; there are none
  but the reference run's.
- The UUID is the same.
- Every document has the new name, also where it tells what an earlier step did.
- The tests still take TreeAMR, for the shared runner of its `TESTING.md`.

## What spoils `Ψ₀`

**2026-12-31.** Erik asked how `Ψ₀` could be made better, which from a distant worldtube was off by
2 to 8 times its size. The belief was that its third radial derivative amplifies the step's error.
It does, but only because step 6's reset of `J` at the worldtube puts that error on a single point:
the kink is `h⁴/2880 ∂_u⁴J`, and its size, with no free number, is that of the error at every step,
radius and number of points measured.

- **SpECTRE takes the same derivative** at the same point, `Dy<Dy<Dy<BondiJ>>>` in
  `Cce/ScriPlusValues.cpp` at `c05896b`, and does not reset `J`.
- **Neither the filter nor the stages** are at fault, and no other way to form `Ψ₀` is needed.

**Proposed** by the investigation: `reset = :linear`, which spreads the correction along the ray, as
an option of `CharacteristicEvolution` and `extract_waveform`, and in the checkpoint, with `:point`
as the default still.

**Erik decided on 2026-12-31 that `:linear` is the default,** after the investigation. The reason is
the largest difference of `Ψ₀` from SpECTRE's on the Teukolsky wave: `6.6·10⁻⁴` for `2.1` at `R = 50`
and `4.2·10⁻³` for `7.8` at `R = 100`, the same with 8, 12 and 16 radial points, at no cost. He took
two numbers that are slightly worse with it, both the news of the orbiting hole, which should be
zero: `8.2·10⁻⁷` for `5.2·10⁻⁷` in the first `100 M` of the long run, where later it is
`8.2·10⁻⁷` for `2.0·10⁻⁶`, and `2.3·10⁻⁸` for `2.2·10⁻⁸` in `9 M` with steps of `M/4`. The tables made again for the default have a few more of the
kind, none by more than a factor of 2.2; `CODE.md`, "The reset and `Ψ₀`", lists them.

- **`:point` stays available,** and a checkpoint from before there was a choice goes on with it, so
  that a run does not change its method in the middle.
- **Two assertions are of `:point` now,** unchanged: the falling of the type-D error and of the
  Teukolsky strain's between two steps. With the default both errors are at a floor.

`CODE.md`, "The reset and `Ψ₀`", has the measurements and what was tried.

## The upstream reports

**2026-12-31.** Erik had what the steps found in other projects reported, after each claim was
checked again against the projects' current sources.

- **AbstractSphericalHarmonics:** the transforms' failure under threads
  (eschnett/AbstractSphericalHarmonics.jl#4), their slowness on several threads (#5) and the
  in-place functions' allocations (#6). The check found why a lock is not enough on macOS:
  LLVM's OpenMP runtime tells threads apart by their stacks, and Julia's tasks have their own.
- **SpECTRE:** `LMaxFactor` read from `BufferDepth` (sxs-collaboration/spectre#7740), the
  `(3, ±3)` mode of `LinearizedBondiSachs` (#7741), the tutorial's order of nodal worldtube data
  (#7742) and five slips in the Cce documentation (#7743). SpECTRE was not built for any of
  them; the reports say what each rests on.
- **Not sent:** the misprints in Barkett et al. (2020) and Moxon et al. (2020, 2023), which
  `CODE.md`, "Where the papers disagree", lists.
