# GravitationalWaveExtraction implementation plan

GravitationalWaveExtraction extracts gravitational waves from a run of
TreeGeneralizedHarmonic. Its production waveform comes from
**Cauchy-characteristic extraction (CCE)**: metric data on a worldtube sphere
in the Cauchy run are evolved along outgoing null cones to future null
infinity, where the strain, the news and the Weyl scalars are read off. `Ψ₄`
on the same spheres, at finite radius, is the first milestone and stays as a
cross-check.

**The package was called TreeWaveExtract until 2026-12-31** (Erik): it
depends on no Tree* package. Where this file says what a step did, the name
is the new one throughout.

**Steps 0 to 8 are done** (2026-12-30), SpECTRE's rows of steps 3, 4 and 7 included,
and with them milestones W1 to W5; step 8 is in TreeGeneralizedHarmonic,
merged there on 2026-12-31: the scaffolding and `CODE.md`
with the conventions and the checked literature; the spheres, the provider,
the worldtube samples, their modes and the files; `Ψ₄` at finite radius with the ADM integrals and the radiated quantities;
the writer and the scripts for SpECTRE's CCE, which has read our files
and agrees; the Bondi–Sachs data on the worldtube with the analytic
worldtubes; the null cone's grid with the hierarchy of hypersurface
equations; the evolution from cone to cone; and the partially flat gauge
with the waveform at scri⁺. Step 9 is next and is not started. The design lives in
`CODE.md` from here on. **Erik accepted the plan's open items on 2026-12-30** ([what Erik
decided](#what-erik-decided), at the end); every other choice below is
**(proposed)**.

**Contents**

- [Why CCE](#why-cce)
- [The design in brief](#the-design-in-brief)
- [Milestones](#milestones)
- [Ground rules](#ground-rules)
- [Step 0 — Scaffolding and conventions](#step-0--scaffolding-and-conventions)
- [Step 1 — Spheres and worldtube data](#step-1--spheres-and-worldtube-data)
- [Step 2 — Finite-radius `Ψ₄`](#step-2--finite-radius-ψ₄)
- [Step 3 — Worldtube files for SpECTRE's CCE](#step-3--worldtube-files-for-spectres-cce)
- [Step 4 — Bondi–Sachs data on the worldtube](#step-4--bondisachs-data-on-the-worldtube)
- [Step 5 — The null cone: grid and hypersurface solves](#step-5--the-null-cone-grid-and-hypersurface-solves)
- [Step 6 — Evolution in retarded time](#step-6--evolution-in-retarded-time)
- [Step 7 — Scri⁺: gauge, news, strain, Weyl scalars](#step-7--scri-gauge-news-strain-weyl-scalars)
- [Step 8 — With the solver](#step-8--with-the-solver)
- [Step 9 — Post-processing](#step-9--post-processing)
- [What this asks of TreeGeneralizedHarmonic](#what-this-asks-of-treegeneralizedharmonic)
- [What Erik decided](#what-erik-decided)
- [Literature](#literature)

## Why CCE

- **It needs first derivatives only.** The worldtube data are `g_ab`,
  `∂_i g_ab` and `∂_t g_ab` on a sphere. TreeGeneralizedHarmonic evolves
  `(g_ab, Π_ab)` and its `gh_interpolate_grad` returns both with their
  gradients; `∂_t g_ab = β^i ∂_i g_ab + (α/√γ) Π_ab` is algebra. `Ψ₄` needs
  `∂∂g` and `∂Π`, an interpolation request the solver does not have, and
  second derivatives are the least smooth quantity across the shells' glues.
- **It removes the Cauchy gauge.** The binary runs on a tracked Kerr-Schild
  gauge source. A coordinate radial tetrad at `R = 50–100 M` then carries
  an `O(M/R)` error that extrapolation in `1/R` removes only in part.
- **It gives the strain without fixed-frequency integration,** the `m = 0`
  modes and the memory included.
- **It is separate from the solver.** It reads worldtube time series, runs
  afterwards on one core, and is tested without a Cauchy code.

What it costs: far more code than `Ψ₄`, an initial transient from the data
on the first null cone, and waveforms in an arbitrary BMS frame.

Regge–Wheeler–Zerilli extraction is not planned. It also needs first
derivatives only, but it assumes a Schwarzschild background in
near-standard coordinates, and it stays at finite radius.

## The design in brief

**Three layers**, each usable without the next:

1. **Worldtube data:** spheres, sampling, modes, files.
2. **Finite-radius `Ψ₄`** from the same spheres.
3. **CCE:** the worldtube transformation, the characteristic evolution and
   the extraction at scri⁺.

**The solver is behind a provider.** The package never sees a mesh. It asks
a callable for fields at a batch of points, as ApparentHorizonFinder asks
TreeGeneralizedHarmonic's `GHADMProvider`:

- `provider(xs)` returns `g_ab`, `∂_i g_ab` and `∂_t g_ab` at the points
  `xs`, in Cartesian components;
- a second kind adds `∂_i∂_j g_ab` and `∂_i∂_t g_ab`, for `Ψ₄` only.

So TreeGeneralizedHarmonic depends on this package, not the other way
round. The tests here use analytic providers from SpacetimeMetrics. It has
no Teukolsky wave: that is TreeGeneralizedHarmonic's `src/teukolsky.jl`, on
which this package cannot depend, so the tests carry a copy until the wave
moves to SpacetimeMetrics.

**The algorithm** is SpECTRE's (Moxon, Scheel and Teukolsky 2020, 2023):

- Bondi–Sachs variables `J, β, Q, U, W, H` with `H = ∂_u J`;
- the radial coordinate `y = 1 − 2R/r ∈ [−1, 1]`, where `R(u, θ, φ)` is the
  Bondi radius of the worldtube and scri⁺ is `y = 1`;
- Gauss–Lobatto collocation in `y`, spin-weighted spherical harmonics in
  angle through AbstractSphericalHarmonics, `ð` in mode space and products
  in node space;
- on each null cone, radial ODEs solved in the order `β → Q → U → W → H`,
  each linear in its unknown;
- `∂_u J = H` stepped explicitly;
- at scri⁺, a transformation to asymptotically inertial coordinates, then
  the modes of the strain, the news and `Ψ₄ … Ψ₀`.

**The sizes:** `ℓ_max = 16–24`, 12–20 radial points, a step of `M/10` to
`M/4`. SpECTRE's tutorial uses `LMax = 20` with a filter at 18, a step of
`0.1`, and reports about six hours for a `5000 M` run.

**`Float64` on the CPU only.** AbstractSphericalHarmonics' transforms
return `ComplexF64`. The sphere sampling inside the solver's run is the
solver's and runs where the solver runs.

## Milestones

- **W1 — Worldtube data.** Steps 0 and 1. *Accept:* analytic metrics
  sampled and stored to roundoff; a restart appends without duplicates.
- **W2 — Finite-radius `Ψ₄`.** Step 2. *Accept:* `Ψ₄` pointwise against
  SpacetimeMetrics' Riemann tensor; the Teukolsky wave's `(2, 0)` mode in
  sign and normalisation.
- **W3 — A reference waveform.** Step 3. *Accept:* SpECTRE's standalone
  CCE reads the package's worldtube file and returns the Teukolsky wave's
  strain. *(Done 2026-12-30.)*
- **W4 — CCE on analytic worldtubes.** Steps 4 to 7. *Accept:* the
  linearised Bondi–Sachs solution's news converges spectrally; the pure
  gauge solutions give zero news at truncation. *(Done 2026-12-30.)*
- **W5 — CCE on an evolved wave.** Step 8. *Accept:* the Teukolsky wave
  evolved on the ball gives its analytic strain at scri⁺, at the solver's
  order, from two worldtube radii. *(Done 2026-12-30, on the solver's branch.)*
- **W6 — A binary's waveform.** After TreeGeneralizedHarmonic's G7 and G8.

## Ground rules

TreeGeneralizedHarmonic's `PLAN.md`, "Ground rules" and "Running a step as
an agent", apply as written there, with these differences:

- **The design lives in `CODE.md`,** which step 0 creates from "The design
  in brief". From then on this file is only the work breakdown.
- **Every formula taken from a paper is written into `CODE.md`** with the
  paper's equation number, before it is coded. The papers disagree in
  signs and factors of two; `CODE.md` says which one is followed.
- **No step needs the solver** except step 8. Tests use analytic
  providers.
- **Spectral tests assert convergence,** not a single error: at least
  three resolutions, the error falling geometrically to a stated floor.
- **Branches** are `claude/step-N-<slug>`. No merge, no push.

## Step 0 — Scaffolding and conventions

**Changes:**

- `git init`; `Project.toml` with AbstractSphericalHarmonics,
  FastSphericalHarmonics, HDF5, StaticArrays and LinearAlgebra;
  SpacetimeMetrics in the tests.
- `CLAUDE.md`, `CODE.md`, `HISTORY.md`, a `test/runtests.jl` that selects
  files by name, CI as the sibling packages have it.
- The skeleton's `hello` and `domath` go.
- **`CODE.md`, "Conventions":**
  - signature `(−+++)`, `G = c = 1`;
  - the spin-weighted harmonics are AbstractSphericalHarmonics', with its
    mode layout and its `ð`;
  - the dyad `q^A` and the spin weight of each Bondi–Sachs variable;
  - `h = h₊ − i h×` and `Ψ₄ = ∂_t² h` or its negative, to be fixed in
    step 2 against the Teukolsky wave. Both have spin weight `−2`.

**Accept:** the suite runs and is empty of physics; `CODE.md` has the
conventions with their sources.

**(Done 2026-12-30:** 536 assertions in six seconds at one and at four
threads. The harmonics, `ð` and the dyad are SpECTRE's, checked numerically.
The record is `HISTORY.md`, "Step 0".**)**

## Step 1 — Spheres and worldtube data

**Changes:**

- **`ExtractionSphere`:** a centre, a coordinate radius `R` and an
  `EquiangularGrid(ℓ_max)`; its points as `SVector{3}`s.
- **The provider interface** and two analytic providers: any
  SpacetimeMetrics `AbstractMetric`, and the same with automatic second
  derivatives for step 2.
- **`sample`:** the provider's values on a sphere, then `∂_r g_ab = n^i ∂_i
  g_ab`, the lapse, the shift and their `∂_r` and `∂_t`, all algebraic.
- **The modes:** spin-0 transforms of every Cartesian component.
- **The file:** one HDF5 file per sphere, one extensible dataset per
  quantity, rows of `(t, modes)`, with the radius, `ℓ_max`, the centre and
  the conventions as attributes. Opening for append truncates rows at or
  after the restart time.

**Accept:**

- **Minkowski** gives `g = η` and zero derivatives to rounding.
- **Kerr-Schild holes,** static, spinning and boosted: the sampled
  quantities are the analytic ones to roundoff, and the mode spectrum
  decays to roundoff by the `ℓ_max` chosen.
- **The lapse and shift derivatives** agree with SpacetimeMetrics'
  `adm_decompose`, differenced; it has no derivatives of its own.
- **The file round-trips** to the bit, and a restart from an earlier time
  leaves no duplicate and no gap.

**(Done 2026-12-30:** 1247 assertions at one and at four threads. Kerr-Schild
holes, static, spinning, boosted and off-centre, are sampled to `5·10⁻¹⁶`.
The numbers are `CODE.md`, "The worldtube data".**)** What it found:

- **AbstractSphericalHarmonics' transforms are not thread-safe,** even under
  a lock, as measured on macOS. Every transform here goes through the
  package's `transform` and `evaluate`, which take turns and set the
  backend to one OpenMP thread. That setting is the calling thread's and
  stays set. The cause is upstream and not found.
- **A file is large:** `300 kB` a row at `ℓ_max = 20`, so `12 GB` a sphere
  for `5000 M` at `M/8`. Storing only `m ≥ 0` of these real fields would
  halve it, and dropping the lapse and the shift would save `29 %`. Neither
  is done.

## Step 2 — Finite-radius `Ψ₄`

This is TreeGeneralizedHarmonic's step B6, moved here; its design is that
package's `CODE.md`, "The waveform".

**Changes:**

- **`src/weyl.jl`:** `γ`, `K`, `∂K`, the spatial Ricci tensor, `E_ij` and
  `B_ij`, the coordinate radial tetrad by Gram–Schmidt, and `Ψ₄`, pointwise
  from the second provider kind.
- **The modes:** the spin `−2` transform of `R Ψ₄`, `ℓ ≤ 8`.
- **The ADM surface integrals** of mass, momentum and angular momentum,
  from first derivatives.
- **The radiated energy, momentum and angular momentum** from the modes,
  as running integrals that a checkpoint can carry.

**Accept:**

- **`Ψ₄` pointwise** against SpacetimeMetrics' `RiemannTensor` contracted
  with the same tetrad: on boosted Kerr to roundoff of the scale, and on the
  Teukolsky wave to second order in its amplitude, since the wave is a
  linearised solution and `E_ij` uses the vacuum equations.
- **The convention:** the sign and normalisation from the Teukolsky
  wave's analytic strain, written into `CODE.md`.
- **The Teukolsky wave's `(2, 0)` mode** is the analytic one to second
  order in the amplitude. The modes with `m ≠ 0` or odd `ℓ` are at
  roundoff; `(4, 0)`, `(6, 0)` and `(8, 0)` are of second order.
- **The ADM mass** of a static and a boosted Kerr-Schild hole at radius
  `R`, with its `1/R` approach recorded.

**(Done 2026-12-30:** 1613 assertions at one and at four threads, two
minutes, most of it compiling second derivatives. The numbers are `CODE.md`,
"`Ψ₄` at finite radius".**)** What it found:

- **The convention is `Ψ₄ = −∂_t² h`,** `h = h₊ − i h×`, with Ruiz et al.'s
  and WeylScal4's tetrad. On the Teukolsky wave `R Ψ₄ + ∂_t² (R h)` falls as
  `R⁻⁴`. Moxon et al. (2020) have the same sign, so nothing is converted at
  scri⁺.
- **Boosted Kerr:** `2·10⁻¹⁸` against the Riemann contraction.
- **The ADM integrals have two forms.** The linearised one is exact on
  Kerr-Schild holes at every radius, to `7·10⁻¹⁶`. The one on the physical
  metric approaches as `1/R`: the static hole's mass is `1.2 %` low at
  `80 M`.
- **The radiated integrals are trapezoidal,** `0.8 %` low in energy at a
  step of `1/4` on a test pulse, `0.2 %` at `1/8`.
- **TreeGeneralizedHarmonic's design says "Gram–Schmidt from `r̂`, as
  WeylScal4",** but WeylScal4 starts from `e_φ`. WeylScal4 is followed.
- **`Ψ₄` cannot be formed from a worldtube file,** which has no `∂_r² g`.
  It is computed where the provider is.

**A normal-based tetrad is an option** (Erik, 2026-12-30): `tetrad =
:normal` on `psi4` and `psi4_modes` takes `e_r` to be the sphere's unit
normal, the one the worldtube's null generators use; `:coordinate`,
WeylScal4's, stays the default, bit-identical. SpECTRE's own volume `Ψ₄`
uses neither: its radial vector is the coordinate one and its transverse
frame is Cartesian. The numbers are `CODE.md`, "The tetrad and `Ψ₄`".

## Step 3 — Worldtube files for SpECTRE's CCE

A reference waveform before the characteristic code exists, and afterwards
an independent check of it.

**Changes:**

- **A writer for SpECTRE's "metric nodal" input.** Nodal avoids matching
  SpECTRE's harmonic convention: the package evaluates its own modes at
  SpECTRE's points.
  - The points are Gauss–Legendre in `cos θ` and equally spaced in `φ`.
  - The datasets are `gxx.dat … gzz.dat`, `Drgxx.dat …`, `Dtgxx.dat …`,
    `Shiftx.dat …`, `DrShiftx.dat …`, `DtShiftx.dat …`, `Lapse.dat`,
    `DrLapse.dat`, `DtLapse.dat`.
  - Each row is the time and then `(ℓ_max + 1)(2ℓ_max + 1)` values, **`φ`
    varying fastest**, with a `Legend` attribute of ASCII strings of
    variable length. SpECTRE's tutorial says `θ` varies fastest; its
    source has `φ`.
  - The file name ends in `CceRXXXX.h5`, the radius zero-padded.
- **The run** through SpECTRE's `PreprocessCceWorldtube` and
  `CharacteristicExtract`, as a script and a batch job.

The layout above is from SpECTRE's CCE tutorial (documentation of
2026-11-17). The step checks it against the release it uses, the point
ordering first, with SpECTRE's `WriteCceWorldtubeCoordsToFile`.

**Accept:**

- **The points** agree with `WriteCceWorldtubeCoordsToFile`'s, in order.
- **The Teukolsky wave's worldtube,** written from the analytic provider,
  gives SpECTRE's strain equal to the analytic one after the initial
  transient, at two radii. The number is recorded.
- **Blocked without SpECTRE's binaries:** then the writer and the scripts
  are the step, and the rows wait for a machine that has them.

**(Done 2026-12-30, the two rows above blocked:** 2063 assertions at one and
at four threads. The format is from SpECTRE's source at `c05896b`, not the
tutorial; `CODE.md`, "SpECTRE's CCE as a reference".**)**

- **The writer's values** at SpECTRE's points are the analytic ones to
  `5·10⁻¹⁵` at `ℓ_max = 24`, on a boosted, spinning, displaced hole.
- **The `θ` nodes** agree with the table in SpECTRE's own tests to
  `9·10⁻¹⁶`. The order of the points rests on reading the source.
- **SpECTRE does not dealias nodal input,** so the file's `ℓ_max` is the
  writer's to choose, from 4 to 32.
- **To unblock,** on a Linux machine with SpECTRE's release `v2026.11.17`
  unpacked:
  1. `scripts/write_teukolsky_worldtube.jl DATA`, which makes `140 MB`;
  2. `scripts/spectre/run_spectre_cce.sh` with `SPECTRE` and `DATA` set;
  3. `scripts/check_spectre_points.jl`, before any strain is trusted;
  4. `scripts/compare_strain.jl`, whose "largest error of the (2, 0) mode
     over the peak" is the number to record.
- **Unblocked on 2026-12-30** (Erik: "run spectre on symmetry and
  compare"; job 659767). SpECTRE read the files. The points agree in
  order to `10⁻¹³`. Its strain's `(2, 0)` mode is the analytic one to
  `3.9·10⁻⁵` of the peak from `R = 50` and `5.6·10⁻⁵` from `100`. That is
  milestone W3. `CODE.md`, "What SpECTRE returned".

  `CLAUDE.md` has the commands in full.
- **The run leaves `BondiCceRXXXX.h5` behind,** with SpECTRE's Bondi–Sachs
  data on the worldtube. Step 4 can be compared with it quantity by
  quantity, before any evolution.

## Step 4 — Bondi–Sachs data on the worldtube

**Changes:**

- **The null generators:** `ℓ^μ ∝ n^μ + s^μ`, from the unit normal and the
  sphere's outward normal, and the affine null-radius coordinates built on
  them.
- **The Bondi radius** `R` of the worldtube from the determinant of the
  angular metric, with `∂_u R` and its angular derivatives.
- **`J, β, Q, U, W, H`** on the worldtube, and the radial derivatives the
  hierarchy's boundary conditions need.
- **The analytic worldtubes** used from here on, each as a provider or
  directly as Bondi–Sachs data:
  - the linearised Bondi–Sachs solution (Bishop 2005), `ℓ = 2` and `3`;
  - the Teukolsky wave;
  - Schwarzschild in Kerr-Schild coordinates, at rest, translated
    periodically ("bouncing") and in rotating coordinates;
  - a gauge wave on Minkowski.

**Accept:**

- **Schwarzschild at rest:** `J = 0`, `β = 0`, `U = 0`, `R` the coordinate
  radius and `W = −2M/R²`, to roundoff.
- **The linearised solution:** the worldtube values of `J, β, U, W` are
  the analytic ones, with an error that is second order in the amplitude,
  and third order in `J` and `H`, whose second-order term vanishes.
- **Spin weights:** each quantity transforms with its stated weight under
  a rotation of the dyad.
- **A rotated sphere grid** gives the same modes after rotating back.

**(Done 2026-12-30:** 2482 assertions at one and at four threads. The
formulas, their sources and the numbers are `CODE.md`, "The Bondi–Sachs
data on the worldtube".**)** What it found:

- **An independent reference agrees to `4·10⁻¹⁶`:** `test/helpers/
  null_cone.jl` follows the null rays off the worldtube and differences in
  `BigFloat`, with no formula of `src/bondi.jl` and no field equation.
- **The papers have misprints,** listed in `CODE.md`, "Where the papers
  disagree". The one that matters next: Moxon et al. (2020) have the wrong
  sign in the `β` equation, Eqs. (52), (53) and (72b). It is `∂_r β =
  +(r/8)(|∂_r J|² − (∂_r K)²)`, as Barkett et al. (2020) have it.
- **The linearised solution's `W` for `ℓ = 3` is misprinted** in Barkett
  et al. (2020), Eq. (140), and by the agent's reading two of the three
  errors are in SpECTRE's `LinearizedBondiSachs` too. The corrected form
  has a Ricci tensor of second order in the amplitude; the printed one, of
  first. Nobody has been told.
- **`Q` is two digits worse than the other fields** and needs `ℓ_max ≥ 20`
  for a strongly displaced hole at a small radius.
- **No radial derivative is a boundary value of the hierarchy:** step 5
  takes `β, Q, U, W, H` and the coefficients `R`, `ðR/R`, `∂_u R/R`.
- **The comparison with SpECTRE's `BondiCceRXXXX.h5`** ran on 2026-12-30:
  all nine quantities agree to rounding at every one of 513 times, at
  both radii.

## Step 5 — The null cone: grid and hypersurface solves

**Changes:**

- **The radial grid:** Gauss–Lobatto points in `y`, the differentiation
  matrix, and the three radial solvers:
  - an indefinite integral, for `β` and `U`;
  - an equation with a regular singular point at scri⁺, for `Q` and `W`;
  - a real-linear system coupling `H` and `H̄`, one small dense solve per
    angular point.
- **The angular operations:** `ð` and `ð̄` on a radial stack of spheres,
  through the package's `transform` and `evaluate` only (step 1 found the
  backend not thread-safe), and a filter that drops the top modes. The
  hierarchy's threading, if any, is over radial points between transforms.
- **The hierarchy's right-hand sides** in the regularity-preserving form
  of Moxon, Scheel and Teukolsky (2020), with the `β` equation's sign from
  `CODE.md`. Step 4 checked only the `β` and `U` equations against its
  reference; the others may have misprints too.
- **An exponential radial filter,** as Barkett et al. (2020), Sec. IV D,
  and SpECTRE's code have it.

**Accept:**

- **Each radial solver** on manufactured data: exact for polynomials it
  can represent, geometric convergence otherwise.
- **The hierarchy on the linearised solution:** given the analytic `J` on
  a cone, `β, Q, U, W, H` agree with the analytic ones through the volume,
  converging in the radial points and in `ℓ_max`.
- **Schwarzschild** gives `H = 0` to roundoff.
- **The cost** of one hierarchy solve at `ℓ_max = 16, 20, 24`.

**(Done 2026-12-30:** 3102 assertions at one and at four threads; the suite
now takes three and a half minutes. The equations, their sources and the
numbers are `CODE.md`, "The hierarchy".**)** What it found:

- **Every equation is confirmed on exact nonlinear solutions.**
  `test/helpers/cone_volume.jl` follows the null rays from any closed
  worldtube to scri⁺ with no field equation. On flat space seen from a wavy
  moving surface (`|J| = 0.30`), a spinning, boosted, displaced hole and
  the bouncing hole, `β, Q, U, W, H` agree with it to `2·10⁻⁹` or better at
  `ℓ_max = 32`, which is the reference's own accuracy.
- **Every term matters to the test:** each of 74 single-term changes left
  an error of `5·10⁻⁷` or more, measured once and not in the suite.
- **Moxon et al. (2020) have four more misprints,** all in the `H`
  equation and its `W` source, Eqs. (60), (63), (64b), (66c) and (67), beside
  the `β` sign. `CODE.md`, "Where the papers disagree", has each with the
  error it causes. SpECTRE's code agrees with what is coded here.
- **One solve took `0.1–0.2 s`** at `ℓ_max = 16–24` with 12–20 radial
  points, 70 % of it in the transforms, which take turns. Step 6 made the
  transforms ten times faster: `10–20 ms` a solve.
- **Only `H` is filtered,** after its solve. That moves `H` at the worldtube
  by `2·10⁻¹⁰`, so the evolved `J` there drifts from the worldtube's.
- **In the worldtube's own gauge the first cone's data leave a small
  logarithm:** on the spinning hole `H`'s last Legendre coefficient falls
  only from `3·10⁻⁹` at 12 radial points to `3·10⁻¹⁰` at 32. The partially
  flat gauge of step 7 is what removes it.

## Step 6 — Evolution in retarded time

**Changes:**

- **`∂_u J = H`** at fixed `y`, where `H` is the derivative at fixed `y`
  that the hierarchy returns (`CODE.md`, "The compactified radius and
  `H`"). Nothing is added for the moving grid.
- **The stepper:** classical Runge–Kutta with a step of two worldtube
  samples, so that every stage falls on a sample and nothing is
  interpolated in time.
- **The data on the first cone:** `J = A(1 − y) + B(1 − y)³`, matched to
  the worldtube's `J` and `∂_y J`. Better data wait for step 9.
- **A checkpoint** of the characteristic state, so that the extraction
  follows a Cauchy run that is still going.

**Accept:**

- **The linearised solution** stays the analytic one for many periods,
  converging in space and at fourth order in the step.
- **Schwarzschild** at rest stays stationary; bouncing and rotating, the
  evolution is stable to `1000 M`.
- **Noise on the worldtube** at roundoff level does not grow.
- **The step limit** is recorded against `ℓ_max` and the radial points.

**(Done 2026-12-30:** 3419 assertions at one and at four threads, with the
tetrad option merged beside it; the suite takes five minutes. The numbers
are `CODE.md`, "The evolution".**)** What it found:

- **The planned stepper works unchanged:** fourth order, measured as 4.07
  and 4.03 on the linearised solution.
- **Exact nonlinear evolutions agree with the null cones followed at the
  later time:** to `6·10⁻⁸` on flat space seen from a wavy moving surface
  and `2·10⁻¹⁰` on the bouncing hole, at `ℓ_max = 20`, converging in
  `ℓ_max` and in the step.
- **Stable to `1000 M`** on the bouncing, the rotating and an orbiting
  hole, with errors that are periodic and do not grow. Roundoff noise on
  the worldtube grows to at most 15 times itself.
- **`J` at the worldtube is reset** to the worldtube's own after each step.
  Left alone it drifts linearly, from the filter; without the filter the
  error on the cone grows. SpECTRE leaves it.
- **The first cone's cubic ansatz** leaves a transient that falls by `e`
  in about `18 M` at `R = 15 M`, measured in the worldtube's gauge.
- **The step limit** is `h/R = 0.1–0.25` at `ℓ_max = 16–24`, so a step of
  `M/4` is far inside it at any radius planned.
- **FFTW planned these small transforms for several threads** and spent
  nearly all its time waiting. Planning for one thread makes a step
  `30–100 ms`, and `5000 M` at `M/4` about half an hour. The setting is the
  whole process's: FFTW.jl plans made afterwards are for one thread too.
- **The extension points for step 7** are a gauge type with a boundary
  hook between the two stages of the hierarchy, extra evolved components
  and an observer of each solved cone.

## Step 7 — Scri⁺: gauge, news, strain, Weyl scalars

**Changes:**

- **The partially flat gauge:** angular coordinates evolved so that the
  asymptotic `U` vanishes, applied to the worldtube data, with the
  spin-weighted interpolation on the sphere it needs. `R, β, Q, U` are
  transformed before the hierarchy; `∂_u R, W, H` only once `U` is solved,
  between its two stages.
- **The inertial retarded time** at scri⁺, and interpolation of the
  outputs to uniform inertial time.
- **The outputs:** the modes of the strain, the news and `Ψ₄ … Ψ₀`, in
  HDF5, with the conventions as attributes.
- **The diagnostics:** the Bianchi identities among the outputs at scri⁺.

**Accept:**

- **The linearised solution's news** is the analytic one, converging
  spectrally. The news is `N = ∂_u (h₊ − i h×)`, of spin weight `−2`, which
  is twice Barkett et al.'s and the conjugate in weight.
- **The Teukolsky wave's strain** is the analytic one, from two worldtube
  radii.
- **The gauge solutions** — the bouncing and the rotating hole, the gauge
  wave — give zero news at truncation.
- **The Bianchi violations** converge.
- **SpECTRE's output** on step 3's files agrees, to the two codes'
  truncation, once its rows exist.

**SpECTRE's row, 2026-12-30:** the strain, the news and `Ψ₄ … Ψ₂` agree
with SpECTRE's to between `2·10⁻⁶` and `6·10⁻⁵` of their size, the strain's
difference being SpECTRE's own distance from the analytic one; `Ψ₁` to
`10⁻³`. **`Ψ₀` at the defaults did not agree:** it was off by 2 to 8 times
its size, converging to SpECTRE's at fourth order in the step. `CODE.md`,
"What SpECTRE returned".

**`Ψ₀`, fixed on 2026-12-31** (pull request 5). The cause was the reset of
`J` at the worldtube after each step, which step 6 introduced: changing that
one Gauss–Lobatto point adds a multiple of its Lagrange polynomial along the
ray, and `Ψ₀` takes `2R³` times its third derivative at scri⁺. A formula
with no free parameter reproduces the measured errors. The correction is now
spread linearly along the ray, `reset = :linear`, the default by Erik's
decision; `:point` remains, and an old checkpoint goes on with it.

- **`Ψ₀` against SpECTRE at the defaults:** `6.6·10⁻⁴` at `R = 50` and
  `4.2·10⁻³` at `100`, whatever the number of radial points; `Ψ₁`
  `4·10⁻⁴` and `1.3·10⁻³`. The strain and `Ψ₄` are unchanged.
- **The strain's drift over `1000 M`** at `R = 15` is 3 to 6 times smaller.
- **Slightly worse,** by at most a factor of 2.2: the news of the orbiting
  and the rotating hole in their first hundreds of `M`, and the strain of
  the regular linearised solution by about a fifth.
- **Not separated:** how much of the `4·10⁻³` at `R = 100` is SpECTRE's
  own, whose `Ψ₀` drifts after the pulse there.
- **The first gate on a cluster** (Symmetry, x86-64) found one bound in
  `riemann_tests` that held on arm64 only by rounding; it is relative now.

`CODE.md`, "The reset and `Ψ₀`".

**(Done 2026-12-30, SpECTRE's row blocked then:** 3572 assertions at one and at
four threads; the suite takes six minutes. The formulas, their sources and
the numbers are `CODE.md`, "The waveform at scri⁺".**)** What it found:

- **The user's path works end to end.** `scripts/extract_waveform.jl` on
  the Teukolsky wave's worldtube files gives the analytic strain's
  `(2, 0)` mode to `3·10⁻⁶` of its peak from `R = 50 M` and `1·10⁻⁶` from
  `100 M`, every other mode below `2·10⁻⁶`, in half a minute a radius.
  The reviewer ran this, apart from the agent's own tests.
- **The linearised solution's news** is the analytic one to `0.06 a²`,
  fourth order in the step and spectral in the radial points and `ℓ_max`.
- **Pure gauge gives zero news:** `2.6·10⁻⁷` on flat space seen from a
  wavy moving surface at `ℓ_max = 24`, `3·10⁻⁹` on the bouncing and
  `2·10⁻⁹` on the orbiting hole at a step of `M/8`, below `10⁻¹³` on the
  gauge wave; over `1000 M` it stays below `2·10⁻⁶`.
- **The gauge transformation agrees with null cones followed on a
  re-parametrised, moving surface** to `5·10⁻⁹` at `ℓ_max = 24`.
- **Each Weyl scalar is checked against the Riemann tensor,** linearly in
  the curvature; the nonlinear terms rest on the Bianchi identities of a
  strong pulse, which converge. **`Ψ₀` is the weakest output:** `0.16` of
  46 on a moving hole. No exact nonlinear radiating solution was used;
  Robinson–Trautman would be one.
- **`Ψ₄` at scri⁺ and step 2's at finite radius** differ by `3.0`, `1.5`
  and `0.75 %` at `R = 20, 40, 80`: the `1/R` of finite radius.
- **The first cone's cubic ansatz** leaves a transient in the news that
  falls by `e` in `1.2 R`, and a constant in the strain.
- **Seven more misprints** in Moxon et al. (2020) and (2023), in the
  gauge transformation and in `Ψ₀` and `Ψ₁`; SpECTRE's code has none of
  them. `CODE.md`, "Where the papers disagree".
- **Three tables of `scripts/check_scri.jl`** (boundary, linearised,
  Teukolsky, step limit) were made before the last fix to the angular
  map's equation and not made again.
- **The output is in the Bondi frame of the first cone;** a
  supertranslation, a boost and a rotation remain free, for step 9.
- **A step is `70–90 ms`** at `ℓ_max = 20` with 12 radial points: about
  half an hour for `5000 M` at `M/4`.

## Step 8 — With the solver

In TreeGeneralizedHarmonic, on the cube and the shells, with no hole.

**Changes there:** [what this asks of
TreeGeneralizedHarmonic](#what-this-asks-of-treegeneralizedharmonic).

**Accept:**

- **The evolved Teukolsky wave's strain at scri⁺** is the analytic one,
  converging at the solver's order `q` at three resolutions, from two
  worldtube radii.
- **Finite-radius `Ψ₄`** extrapolated in `1/R` agrees with CCE's `Ψ₄`.
- **The worldtube's cost** against a right-hand side, and the file's size
  per `M`.
- **MPI:** the same file at one and three ranks.

**(Done 2026-12-30, and merged into TreeGeneralizedHarmonic on 2026-12-31
as its pull request 66, after its gate passed on Symmetry.** It is that package's step B6, as an adapter: `src/extraction.jl`,
`evolve!(; extract)`, `test/extraction_tests.jl`, `test/extraction_runs.jl`.
The numbers are that package's `CODE.md`, "The waveform". This package
needed no change.**)**

- **The strain converges at the solver's order.** The Teukolsky wave of
  width 2 on the ball's octant, worldtubes at `R = 10` and `14`, samples
  every `1/16`, to `t = 22`; the `(2, 0)` mode's largest error over its peak:

  | `N` | from `R = 10` | from `R = 14` |
  |---|---|---|
  | 8 | 5.1e-3 | 7.7e-3 |
  | 12 | 9.1e-4 (order 4.24) | 1.4e-3 (4.27) |
  | 16 | 2.8e-4 (4.15) | 4.1e-4 (4.19) |

  The reviewer ran the `N = 8` row again from the published package and got
  the same digits.
- **Finite-radius `Ψ₄`** is off CCE's by `12 %` at `R = 10` and `8.5 %` at
  `14`; extrapolated in `1/R` from the two, by `7·10⁻³`, which the exact
  wave's own extrapolation also has: the `1/R²` term.
- **Samples every `1/8` are too few for `Ψ₄`:** its order falls to 3 at
  `N = 16`, from the characteristic step's own error. The strain keeps its
  order.
- **Two spheres every `M/8` cost `1–3 %`** of the run's right-hand sides,
  nearly all of it the ghost fill. A file grows by `0.5 MB` a unit of time
  at `ℓ_max = 8`.
- **MPI:** the files are bit for bit the serial run's at 1, 2 and 3
  ranks, through a stop and a restart.
- **Nothing was missing upstream.** TreeAMR's `interpolate` has second
  derivatives through the atlas, so both kinds of provider work on the
  brick and on the ball.
- **An extraction may shorten the time step:** a chunk's steps are a
  multiple of its samples.
- **The solver takes this package from GitHub,** `main` of
  `eschnett/GravitationalWaveExtraction.jl`, through `[sources]`, under
  the new name.
- **The `N = 12` and `16` rows are from before the merge with the solver's
  `main`,** which made the ball's right-hand side faster; the `N = 8` row,
  run again after it, has the same digits. The whole ball, a hole, a moving
  hole and a binary were not run with an extraction.

## Step 9 — Post-processing

Not needed for W5; ordered by what a binary's waveform needs first.

- **Cutting the transient** of the first cone, and better data there
  (SpECTRE's "conformal factor" and "Cauchy second order" choices).
- **Finite-radius `Ψ₄`:** extrapolation in `1/R`, and the strain by
  fixed-frequency integration (Reisswig and Pollney 2011).
- **The BMS frame:** fixing the supertranslation and the centre of mass.
  Whether this is built here or left to the `scri` package is open.

## What this asks of TreeGeneralizedHarmonic

- **Step B6 shrinks to the adapter.** `src/weyl.jl` and
  `src/extraction.jl` are this package's steps 1 and 2.
- **A provider** over `gh_interpolate_grad` that returns `g_ab`, `∂_i g_ab`
  and `∂_t g_ab`, on the ball through the atlas.
- **A second interpolation request** with second derivatives, for `Ψ₄`
  only. CCE does not need it.
- **`evolve!(; extract)`:** the sampling at the boundaries of a chunk's
  pieces, after a ghost fill, on rank 0 through `interpolate_state`.
- **The cadence:** every `M/8`, half the characteristic step, so that
  each Runge–Kutta stage has a sample. That is for accuracy: stability
  allows a far coarser one, and the files shrink with it.
- **The worldtube radii on radial nodes** of the shells.
- **The checkpoint** records the time up to which each file is valid. A
  restart passes exactly a time that was written: a gap, or a time that
  differs by rounding, is not detected.

## What Erik decided

**Decided by Erik on 2026-12-30,** by accepting the plan's open items as
they were proposed:

1. **Step B6 moves here.** `Ψ₄` and the sphere extraction are this
   package's steps 1 and 2, and B6 in TreeGeneralizedHarmonic shrinks to
   the adapter. That package's `PLAN.md` and `CODE.md` do not say so yet.
2. **The solver depends on this package through a provider,** as with
   ApparentHorizonFinder. No extension here on the solver.
3. **The scheme is Moxon, Scheel and Teukolsky's regularity-preserving
   form from the start.** The simpler form of Barkett et al. (2020), whose
   pure-gauge logarithms limit spectral convergence, is not built first.
4. **SpECTRE is the reference** (step 3). Fetching its release binaries
   onto a Linux machine is Erik's step.
5. **The angular grid is `EquiangularGrid`** with FastSphericalHarmonics,
   as the solver's horizon code uses.
6. **The characteristic code is `Float64` on the CPU only.**

**Still (proposed): the worldtube radii.** The open item named a tension
and no choice: SpECTRE's tutorial advises against less than `100 M`, and
the solver's design proposes extraction at `50–100 M`. The proposal is the
solver's four radii, `R = 50, 60, 75, 100 M`, as worldtubes, with `100 M`
the production one. That leaves the boundary's `L > T + R_ext` where the
solver's design has it. Step 8 measures the waveform's dependence on the
radius, and a larger radius is decided from that.

## Literature

- N. T. Bishop, R. Gómez, L. Lehner, J. Winicour, "Cauchy-characteristic
  extraction in numerical relativity", Phys. Rev. D 54, 6153 (1996).
- N. T. Bishop, R. Gómez, L. Lehner, M. Maharaj, J. Winicour,
  "High-powered gravitational news", Phys. Rev. D 56, 6298 (1997).
- N. T. Bishop, "Linearized solutions of the Einstein equations within a
  Bondi–Sachs framework, and implications for boundary conditions in
  numerical simulations", Class. Quantum Grav. 22, 2393 (2005).
- C. Reisswig, N. T. Bishop, D. Pollney, B. Szilágyi, "Characteristic
  extraction in numerical relativity: binary black hole merger waveforms
  at null infinity", Class. Quantum Grav. 27, 075014 (2010).
- C. J. Handmer, B. Szilágyi, "Spectral characteristic evolution: a new
  algorithm for gravitational wave propagation", Class. Quantum Grav. 32,
  025008 (2015).
- K. Barkett, J. Moxon, M. A. Scheel, B. Szilágyi, "Spectral
  Cauchy-characteristic extraction of the gravitational wave news
  function", Phys. Rev. D 102, 024004 (2020),
  [arXiv:1910.09677](https://arxiv.org/abs/1910.09677).
- J. Moxon, M. A. Scheel, S. A. Teukolsky, "Improved Cauchy-characteristic
  evolution system for high-precision numerical relativity waveforms",
  Phys. Rev. D 102, 044052 (2020),
  [arXiv:2007.01339](https://arxiv.org/abs/2007.01339).
- J. Moxon, M. A. Scheel, S. A. Teukolsky, N. Deppe, N. Fischer,
  F. Hébert, L. E. Kidder, W. Throwe, "SpECTRE Cauchy-characteristic
  evolution system for rapid, precise waveform extraction", Phys. Rev. D
  107, 064013 (2023), [arXiv:2110.08635](https://arxiv.org/abs/2110.08635).
- S. A. Teukolsky, "Linearized quadrupole waves in general relativity and
  the motion of test particles", Phys. Rev. D 26, 745 (1982).
- M. Ruiz, M. Alcubierre, D. Núñez, R. Takahashi, "Multipole expansions
  for energy and momenta carried by gravitational waves", Gen. Relativ.
  Gravit. 40, 1705 (2008).
- C. Reisswig, D. Pollney, "Notes on the integration of numerical
  relativity waveforms", Class. Quantum Grav. 28, 195015 (2011).
- SpECTRE's CCE tutorial, <https://spectre-code.org/tutorial_cce.html>.

Step 0 checked this list and SpECTRE's analytic test solutions against
their sources. The corrected list, with arXiv numbers and the papers'
misprints, is `CODE.md`, "Literature" and "Where the papers disagree".
