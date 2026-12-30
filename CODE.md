# TreeWaveExtract — Design

**Status.** Steps 0 and 1 of `PLAN.md`: the conventions, and [the worldtube
data](#the-worldtube-data), the first of the three layers under [The
design](#the-design). The other two are planned, not built; `PLAN.md` says
which step builds what, and `HISTORY.md` who decided it and when.

**Contents**

- [Why CCE](#why-cce)
- [The design](#the-design)
- [Conventions](#conventions)
  - [Spacetime and units](#spacetime-and-units)
  - [The spin-weighted harmonics](#the-spin-weighted-harmonics)
  - [The modes](#the-modes)
  - [The grid and its values](#the-grid-and-its-values)
  - [`ð` and `ð̄`](#ð-and-ð̄)
  - [The dyad and the Bondi–Sachs variables](#the-dyad-and-the-bondisachs-variables)
  - [The compactified radius and `H`](#the-compactified-radius-and-h)
  - [Strain, news and `Ψ₄`](#strain-news-and-ψ₄)
- [The worldtube data](#the-worldtube-data)
  - [Spheres](#spheres)
  - [The provider](#the-provider)
  - [The analytic providers](#the-analytic-providers)
  - [The sampled quantities](#the-sampled-quantities)
  - [The modes of the worldtube data](#the-modes-of-the-worldtube-data)
  - [The worldtube file](#the-worldtube-file)
- [Where the papers disagree](#where-the-papers-disagree)
- [SpECTRE's analytic test solutions](#spectres-analytic-test-solutions)
- [Tests](#tests)
- [Known limitations and open questions](#known-limitations-and-open-questions)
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
derivatives only, but it assumes a Schwarzschild background in near-standard
coordinates, and it stays at finite radius.

## The design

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

The exact interface is [below](#the-provider).

So TreeGeneralizedHarmonic depends on this package, not the other way round.
The tests here use analytic providers.

**The algorithm** is SpECTRE's (Moxon, Scheel and Teukolsky 2020; Moxon et
al. 2023):

- Bondi–Sachs variables `J, β, Q, U, W, H`;
- the radial coordinate `y = 1 − 2R/r ∈ [−1, 1]`, where `R(u, θ, φ)` is the
  Bondi radius of the worldtube and scri⁺ is `y = 1`;
- Gauss–Lobatto collocation in `y`, spin-weighted spherical harmonics in
  angle through AbstractSphericalHarmonics, `ð` in mode space and products
  in node space;
- on each null cone, radial ODEs solved in the order `β → Q → U → W → H`,
  each linear in its unknown;
- `J` stepped explicitly in `u` from `H`;
- at scri⁺, a transformation to asymptotically inertial coordinates, then
  the modes of the strain, the news and `Ψ₄ … Ψ₀`.

The form of the equations is the regularity-preserving one of Moxon et al.
(2020) from the start.

**The sizes:** `ℓ_max = 16–24`, 12–20 radial points, a step of `M/10` to
`M/4`. SpECTRE's tutorial (v2026.11.17) uses `LMax = 20` with a filter at 18,
recommends a constant step of `0.1` for production, finds no gain in precision
above `LMax = 24`, and reports about six hours for a `5000 M` run.

**The worldtube radii** are the solver's four, `R = 50, 60, 75, 100 M`, with
`100 M` the production one **(proposed)**. The same tutorial does not
recommend less than `100 M`. Step 8 measures the dependence.

**`Float64` on the CPU only.** AbstractSphericalHarmonics' transforms return
`ComplexF64`. The sampling inside the solver's run is the solver's and runs
where the solver runs.

## Conventions

Equation numbers of Moxon et al. (2020) are those of arXiv:2007.01339v2, and
of Moxon et al. (2023) those of arXiv:2110.08635v1; the journals' may differ.
**(checked)** marks a statement `test/conventions_tests.jl` verifies
numerically.

### Spacetime and units

The signature is `(−+++)` and `G = c = 1`. The coordinates of a provider are
Cartesian, `x^a = (t, x, y, z)`, and a sphere's angles are the usual ones,
`x − x_c = R (sin θ cos φ, sin θ sin φ, cos θ)`.

### The spin-weighted harmonics

They are AbstractSphericalHarmonics' `sYlm(s, l, m, θ, φ)`:

    ₛYₗₘ(θ, φ) = (−1)^s √((2l+1)/4π) d^l_{m,−s}(θ) e^{imφ}

with Wigner's `d` in the convention of Wikipedia and Varshalovich.

- **For `s = 0`** they are the standard `Yₗₘ` with the Condon–Shortley phase:
  `₀Y₁₁ = −√(3/8π) sin θ e^{iφ}` **(checked)**.
- **For `s = −2`,** which waveforms use,
  `₋₂Y₂₂ = √(5/64π) (1 + cos θ)² e^{2iφ}` and
  `₋₂Y₂₀ = √(15/32π) sin²θ` **(checked)**.
- **They are SpECTRE's,** as Moxon et al. (2023), Eqs. (C1)–(C3), define
  them: `ₛYₗₘ = (−1)^m √((2l+1)/4π) e^{imφ} d^l_{−m,s}(θ)`. The two agree for
  all `|s| ≤ 2`, `l ≤ 6` to `6·10⁻⁷⁷` in `BigFloat` **(checked)**.
- **Conjugation:** `conj(ₛYₗₘ) = (−1)^{s+m} ₋ₛYₗ,₋ₘ` **(checked)**. A field
  `f` of spin `s` with modes `f_{lm}` has a conjugate of spin `−s` with modes
  `(−1)^{s+m} conj(f_{l,−m})`.
- **Goldberg et al. (1967)** is the reference AbstractSphericalHarmonics'
  docstring names, "which includes the Condon–Shortley phase". Wikipedia,
  whose formula the package implements, says that paper has an older choice of
  that phase and differs by it. The formula above is what holds; the paper
  itself was not consulted (unverified).

### The modes

A field of spin `s` has the coefficients `f_{lm}` of `f = Σ f_{lm} ₛYₗₘ`,
stored as a `Vector{ComplexF64}` of length `(ℓ_max + 1)²`, whatever `s`. Mode
`(l, m)` is at the 1-based index `l² + l + m + 1`, so `m` runs fastest from
`−l` to `l` **(checked)**. The entries with `l < |s|` exist and are zero
**(checked)**. A real field stores all its modes; the redundancy is not used.

### The grid and its values

The grid is `EquiangularGrid(ℓ_max)`, whose transforms come from
FastSphericalHarmonics. The package loads that itself.

- **The points** are `θ_i = π (i − 1/2)/(ℓ_max + 1)`, `i = 1 … ℓ_max + 1`, and
  `φ_j = 2π (j − 1)/(2ℓ_max + 1)`, `j = 1 … 2ℓ_max + 1` **(checked)**. No
  point is at a pole. The points in `θ` are equally spaced, not Gauss–Legendre
  as SpECTRE's are.
- **The values** of a field of spin `s` are a `Matrix{ComplexF64}` of size
  `(ℓ_max + 1, 2ℓ_max + 1)`, `θ` first and so fastest in memory. The spin
  weight is not stored with them: it is an argument of every transform, and
  the caller has to know it.
- **`ash_transform` and `ash_evaluate`** are inverse to each other on
  band-limited fields, to `1.8·10⁻¹⁵` at `ℓ_max = 16` for `s = −2 … 2` with
  every mode of order one **(checked)**.
- **The quadrature weights,** `∮ f dΩ ≈ Σ f sin θ dθ dφ` with
  `(dθ, dφ) = ash_point_delta(grid, ij)`, are Fejér's first rule. They are
  exact for harmonics up to `l = ℓ_max` only: at `ℓ_max = 7` the integral of
  `₀Y₈₀` comes out as `0.091` instead of zero **(checked)**. The integral of a
  product of two band-limited fields is to be taken from their modes, or on a
  grid of twice the `ℓ_max`.

### `ð` and `ð̄`

On a field `f` of spin `s`:

    ð f = −(sin θ)^s    (∂_θ + (i/sin θ) ∂_φ) [(sin θ)^{−s} f],   of spin s + 1
    ð̄ f = −(sin θ)^{−s} (∂_θ − (i/sin θ) ∂_φ) [(sin θ)^{s} f],    of spin s − 1

and on the harmonics:

    ð ₛYₗₘ = +√((l − s)(l + s + 1)) ₛ₊₁Yₗₘ
    ð̄ ₛYₗₘ = −√((l + s)(l − s + 1)) ₛ₋₁Yₗₘ

The first is Moxon et al. (2020), Eq. (12), and the second Moxon et al.
(2023), Eq. (6). `ash_eth(grid, flm, s)` and `ash_ethbar(grid, flm, s)` apply
the factors in mode space.

- The two forms agree for `|s| ≤ 2`, `l ≤ 5` to `1.4·10⁻³⁸`, the coordinate
  form by finite differences in `BigFloat` **(checked)**.
- The mode-space chain, transform, `ash_eth` or `ash_ethbar`, evaluate, is
  the coordinate form at the points of the grid to `5.3·10⁻¹⁵` at
  `ℓ_max = 5`, for `s = −2 … 2` **(checked)**.
- `ð̄ð f = Δf` for a scalar, with eigenvalues `−l(l + 1)`, and
  `ð²f = (f_{;θ̂θ̂} − f_{;φ̂φ̂}) + 2i f_{;θ̂φ̂}` **(checked)**.

**AbstractSphericalHarmonics' `tensor_gradient` has another dyad,**
`m^a = e_θ^a + i e_φ^a = −q^a`, and so returns `−ð`. The dyad below is the one
of this package. A `SpinTensor`'s components of odd spin have the opposite
sign.

### The dyad and the Bondi–Sachs variables

The dyad is that of Moxon et al. (2020), Eq. (7), and of SpECTRE:

    q^A = (−1, −i/sin θ),     q_A = (−1, −i sin θ),
    q^A q̄_A = 2,  q^A q_A = 0,     q_AB = ½ (q_A q̄_B + q̄_A q_B)

With it `ð` is the derivative along `q`: `ð f = q^A ∂_A f`, and
`ð v = q^{A₁} ⋯ q^B D_B v_{A₁⋯}`, Eq. (11), `D` the unit sphere's
**(checked** for a scalar and its gradient**)**. A quantity has spin weight
`s` if it becomes `e^{isψ}` times itself under `q^A → e^{iψ} q^A`.

The metric is Moxon et al. (2020), Eq. (4):

    ds² = −(e^{2β} V/r − r² h_AB U^A U^B) du² − 2 e^{2β} du dr
          − 2 r² h_AB U^B du dx^A + r² h_AB dx^A dx^B,    det h_AB = det q_AB

and the variables are their Eqs. (10a)–(10e) and `H`:

| variable | definition | spin weight |
|---|---|---|
| `β` | from the metric; real | 0 |
| `U` | `U^A q_A` | 1 |
| `Q` | `r² e^{−2β} q^A h_AB ∂_r U^B` | 1 |
| `W` | `(V − r)/r²`; real | 0 |
| `J` | `½ q^A q^B h_AB` | 2 |
| `K` | `½ q^A q̄^B h_AB = √(1 + JJ̄)`; real, not evolved | 0 |
| `H` | `∂_u J` | 2 |

The weights of `J`, `K` and `U`, and `K² = 1 + JJ̄`, are **(checked)**. In
Schwarzschild `V = r − 2M`, so `W = −2M/r²`.

### The compactified radius and `H`

`y = 1 − 2R(u, θ, φ)/r`, so the worldtube is `y = −1` and scri⁺ `y = 1`
(Moxon et al. 2020, Sec. IV). At fixed `y` and at fixed `r` the derivatives
differ, Eq. (46):

    ∂_r        = ((1 − y)²/2R) ∂_y
    ∂_u|_r     = ∂_u|_y − (1 − y) (∂_u R/R) ∂_y
    ð|_r       = ð|_y − (1 − y) (ðR/R) ∂_y

**`H` without a mark is `∂_u J` at fixed `y`,** the numerical `H̆` of Moxon et
al. **(proposed)**. It is what is stepped, `∂_u J = H`, with no further term.
The derivative at fixed Bondi radius is

    H_r = H − (1 − y) (∂_u R/R) ∂_y J = H − (r ∂_u R/R) ∂_r J

**(checked** as an identity**)**. A step that needs `H_r` names it so.

### Strain, news and `Ψ₄`

**To be fixed in step 2 against the Teukolsky wave.** The convention aimed at:

- **`h = h₊ − i h×`, of spin weight `−2`,** with `h₊ = ½ (h_θ̂θ̂ − h_φ̂φ̂)` and
  `h× = h_θ̂φ̂` the transverse-traceless perturbation in the orthonormal frame
  `(e_θ, e_φ)`, times `r`. With the dyad above `J̄ = h₊ − i h×` at first order
  **(checked** as algebra**)**, so `h` is `J̄`'s `1/r` coefficient, as in
  SpECTRE.
- **`Ψ₄ = −∂_t² h` or its negative,** to be fixed in step 2. Moxon et al.
  (2020) have `r Ψ₄ → −∂_u H̄⁽¹⁾`, Eq. (94), and the news `N = H̄⁽¹⁾` in a
  Bondi–Sachs frame, Eq. (42) at `β⁽⁰⁾ = 0`, which would be `Ψ₄ = −∂_u² h`, with their
  tetrad, Eq. (81). It is `h` and not `h̄` on the right: `Ψ₄` has spin weight
  `−2`, as `h₊ − i h×` has, and `h̄` has `+2`.

## The worldtube data

### Spheres

An `ExtractionSphere(center, R, ℓ_max)` is a coordinate sphere, fixed in the
Cartesian coordinates, with an `EquiangularGrid(ℓ_max)`. At its points

    x = x_c + R n,    n = (sin θ cos φ, sin θ sin φ, cos θ),

with the points' order and the angles of [the grid](#the-grid-and-its-values).

### The provider

A provider is any callable `provider(xs)`, bound to one time `t`. `xs` is an
`AbstractArray{SVector{3,Float64}}` of any shape, Cartesian points `(x, y, z)`.
It returns an array of the same shape whose element type is one of two
`isbits` structs of static arrays, `Float64` throughout:

| kind | field | type | meaning |
|---|---|---|---|
| `MetricJet1` | `g` | `SMatrix{4,4}` | `g[a, b] = g_ab` |
| | `∂g` | `SArray{Tuple{4,4,3}}` | `∂g[a, b, i] = ∂_i g_ab` |
| | `∂tg` | `SMatrix{4,4}` | `∂tg[a, b] = ∂_t g_ab` |
| `MetricJet2` | `g`, `∂g`, `∂tg` | | as above |
| | `∂∂g` | `SArray{Tuple{4,4,3,3}}` | `∂∂g[a, b, i, j] = ∂_i ∂_j g_ab` |
| | `∂∂tg` | `SArray{Tuple{4,4,3}}` | `∂∂tg[a, b, i] = ∂_i ∂_t g_ab` |

**(proposed)**

- **The indices** `a, b = 1 … 4` are `(t, x, y, z)` and `i, j = 1 … 3` are
  `(x, y, z)`. The derivative's index is last, as in SpacetimeMetrics. The
  pointwise algebra of TreeGeneralizedHarmonic has it first.
- **All components are stored,** and both halves of a symmetric pair have to
  be filled.
- **`∂_t` is at fixed Cartesian coordinates.** `∂_t² g_ab` is in neither kind:
  `Ψ₄` does not need it in vacuum.
- **The time is not passed.** Whoever calls `sample` states it, and a time that
  is not the provider's is not an error.
- **The constructors convert,** so a solver that runs in `Float32` converts at
  the provider's exit.

**`∂_t g` is the provider's business.** For a solver that has `(g, ∂_i g, Π)`
with `Π_ab = √γ n^μ ∂_μ g_ab`, `n^μ = (1, −β^i)/α`, the pointwise
`metric_time_derivative(g, ∂g, Π)` is

    ∂_t g_ab = β^i ∂_i g_ab + (α/√γ) Π_ab

(TreeGeneralizedHarmonic, `notes/formulation.md`), the lapse and the shift from
`g` as below and `γ = det γ_ij`.

### The analytic providers

`analytic_provider(m, t; order = 1)` is the provider of any SpacetimeMetrics
`AbstractMetric` at time `t`, of the first kind or, with `order = 2`, of the
second, with that package's automatic derivatives (`dmetric`, `ddmetric`). It
is in a package extension, `ext/TreeWaveExtractSpacetimeMetricsExt.jl`, so that
tests and scripts have it by loading SpacetimeMetrics, which stays a weak
dependency **(proposed)**.

- **Against central differences of the metric in `BigFloat`,** for Kerr-Schild
  holes static, spinning with a tilted axis, boosted, and all of it with an
  offset, on a sphere of radius `20 M` off the hole: `g` to `5.1·10⁻¹⁶`,
  `∂_i g` to `2.0·10⁻¹⁷` and `∂_t g` to `5.0·10⁻¹⁸`; for the last hole
  `∂_i ∂_j g` to `4.6·10⁻¹⁸` and `∂_i ∂_t g` to `1.2·10⁻¹⁸`.
- **The cost** is 0.1 µs a point for the first kind and 0.8 µs for the second.
  Compiling the second takes 10 to 25 s for each type of metric, nearly all of
  it in `ddmetric`.

### The sampled quantities

With `γ_ij = g_ij`, `β_i = g_ti` and `γ^ij` the inverse of `γ_ij`:

    β^i = γ^ij β_j,        α = √(β^i β_i − g_tt)
    ∂_r g_ab = n^i ∂_i g_ab

and, for `∂` either of `∂_r` and `∂_t`, by differentiating these:

    ∂α   = −(∂g_tt − 2 β^i ∂g_ti + β^i β^j ∂g_ij)/(2α)
    ∂β^i = γ^ij (∂g_tj − β^k ∂g_jk)

`∂_r` is the derivative along the coordinate radius from the sphere's centre.
No further derivative is taken, on the sphere or in time.

`sample(provider, sphere, t)` calls the provider once with all the points and
returns a `WorldtubeSample`: `values`, a `WorldtubeValues` at each point with
the fields `g, ∂rg, ∂tg, α, ∂rα, ∂tα, β, ∂rβ, ∂tβ`, and `jets`, the provider's
answer, in which a second kind's derivatives are kept.

- **Minkowski** gives `η`, a lapse of one and zeros exactly.
- **On the four holes above** `∂_r g` agrees with the differenced metric to
  `2.0·10⁻¹⁷`. SpacetimeMetrics has the lapse and the shift, `adm_decompose`,
  but not their derivatives; against central differences of it in `BigFloat`
  the lapse agrees to `2.1·10⁻¹⁶`, the shift to `1.2·10⁻¹⁶`, the lapse's
  derivatives to `6.9·10⁻¹⁸` and the shift's to `1.3·10⁻¹⁷`.
- **`metric_time_derivative`** returns `∂_t g` from `Π` to `1.3·10⁻¹⁸`.

### The modes of the worldtube data

`worldtube_modes(sample)` is the spin-0 transform of 42 real quantities, in the
order and by the names of `WORLDTUBE_QUANTITIES`:

- `g_tt, g_tx, g_ty, g_tz, g_xx, g_xy, g_xz, g_yy, g_yz, g_zz`, then the same
  with `dr_` and with `dt_` in front;
- `lapse, dr_lapse, dt_lapse`;
- `shift_x, shift_y, shift_z`, then with `dr_` and `dt_`: `β^i`, index up.

The lapse and the shift are functions of the metric and are stored all the same
**(proposed)**: SpECTRE's input has them, and the transform of a function of
fields is not that function of their transforms.

**The modes decay geometrically,** at the rate of the nearest singularity of
the field in complex `cos θ`. On a sphere of radius `R` a hole at a distance
`d` from the centre gives a factor `R/d` a degree, and a centred hole boosted
by `v` a factor `(1 + 1/γ)/v`. Measured from `l = 4` to `10` at `ℓ_max = 32`,
as `√((2l + 1) Σ_m |f_lm|²)`:

| hole | predicted | `g_tt` | `lapse` | `dr_g_xy` | `dr_shift_x` | `dt_g_tx` |
|---|---|---|---|---|---|---|
| `d = R/8` | 8 | 8.0000 | 8.18 | 5.71 | 6.51 | zero |
| `v = 0.4` | 4.79 | 3.96 | 4.22 | 4.16 | 4.08 | 3.84 |

Only the displaced hole's `g_tt` is free of powers of `l`. The modes from
`l = 26` on are below `1.4·10⁻¹⁶`.

**The modes are the field between the points too.** The largest error of
`g_tt`, `dr_g_xy`, `dt_g_tx`, `dr_lapse` and `shift_x` on a grid of
`ℓ_max = 48`, at `R = 20 M`:

| `ℓ_max` | spin 0.8, centred | `d = R/8` | `v = 0.4` |
|---|---|---|---|
| 4 | 1.2e-7 | 6.0e-5 | 5.6e-4 |
| 8 | 2.8e-13 | 5.9e-8 | 2.1e-6 |
| 12 | 1.1e-15 | 3.1e-11 | 6.6e-9 |
| 16 | 1.0e-15 | 1.3e-14 | 2.1e-11 |
| 20 | 8.9e-16 | 1.1e-15 | 6.3e-14 |
| 24 | 1.2e-15 | 1.3e-15 | 1.4e-15 |

**Every transform goes through `transform` and `evaluate`** in `src/modes.jl`,
which make it safe to call from several tasks ([known
limitations](#known-limitations-and-open-questions)). They take turns, so
threads do not make the transforms faster.

### The worldtube file

One HDF5 file per sphere, written by `open_worldtube` and `push!` and read by
`read_worldtube`. It has one dataset per quantity, with the names above.

- **A row** is `t`, then `Re f_{lm}, Im f_{lm}` with `m` fastest: mode `(l, m)`
  at the 0-based columns `1 + 2(l² + l + m)` and the next. All in `Float64`,
  `1 + 2(ℓ_max + 1)²` columns. The rows are the first dimension in C's order
  and the last in Julia's, and are extensible.
- **The attributes** of the root: `format`, `version` (1), `radius`, `lmax`,
  `center`, `quantities`, and as text `signature`, `coordinates`,
  `derivatives`, `shift`, `harmonics` and `row`.
- **The times increase strictly;** `push!` refuses anything else, and flushes
  after each row.
- **`open_worldtube(path, sphere)` makes a new file** and refuses an existing
  one. **With `restart = t`** it continues an existing one of the same sphere,
  deletes the rows at or after `t`, by exact comparison, and refuses if the
  datasets then differ in their rows.
- **A row that a crash left in some datasets only** is not read, with a
  warning, and a restart from no later than its time removes it.

**(proposed)** throughout. The round trip is exact to the bit, signed zeros,
subnormals and a NaN included, and a file restarted from its first, a middle,
its last and no row is bit for bit that of an uninterrupted run.

| `ℓ_max` | `sample` | `worldtube_modes` | `push!` | a row |
|---|---|---|---|---|
| 16 | 0.12 ms | 9.0 ms | 1.1 ms | 198 kB |
| 20 | 0.21 ms | 9.9 ms | 1.0 ms | 298 kB |
| 24 | 0.28 ms | 9.4 ms | 1.1 ms | 424 kB |

(An M-series laptop, one thread, the analytic provider of a boosted spinning
hole.) A run of `5000 M` sampled every `M/8` at `ℓ_max = 20` makes 12 GB a
sphere. The lapse and the shift are 29 % of it, and the modes of negative `m`,
which the fields' reality makes redundant, nearly half.

## Where the papers disagree

What is followed where a source is inconsistent with itself or another. A
step that transcribes a formula adds its findings here.

- **`K`.** Moxon et al. (2020) print `K = √(1 − JJ̄)` in Eq. (10e) and
  `√(1 + JJ̄)` in Eq. (19e). The determinant condition gives the plus sign
  **(checked)**.
- **`H̆`.** Their Eq. (47) is `H̆ = H + ∂_u R ∂_r J`. Their Eq. (46b) gives
  `H̆ = H + (r/R) ∂_u R ∂_r J`, which agrees at the worldtube, `r = R`, and
  nowhere else. The second is followed **(checked)**.
- **The news.** Eq. (25) has `N = ½ q̄^A q̄^B N_AB = lim r ∂_u J`, whose right
  side lacks the bar on `J`, and Eq. (41) has a factor `1/(2r)` where Eqs. (24)
  and (25) give `r/2`. Eq. (42), with `H̄⁽¹⁾`, agrees with (24) and is followed.
- **The W equation.** Their Eq. (60) has `½ e^{2β} (Λ_W + Λ_W)`, where the
  right-hand side has to be real and Eq. (62) has `Λ_W + Λ̄_W`. The second is
  the likely one (unverified until step 5 derives it).
- **The published version was corrected** on 2021-08-04: Eqs. (33b), (33d),
  (34b), (51), (78), the inline equation after (78), (79) and (91a), by the
  journal's notice. arXiv v2 is dated 2021-08-20, after it. Use v2 or the
  corrected journal version, not arXiv v1; whether v2 has every correction was
  not compared.
- **The Teukolsky wave** in Moxon et al. (2023), Sec. V, is misprinted: `A`
  lacks a factor of three, and the last terms of `A` and of `B` have `∂_u F`
  where the dimensions need `F`. TreeGeneralizedHarmonic's `src/teukolsky.jl`
  has `A = (3/r³)(F″ + 3F′/r + 3F/r²)`, as SpECTRE's code has. Take the wave
  from there or from Teukolsky (1982).

## SpECTRE's analytic test solutions

In `src/Evolution/Systems/Cce/AnalyticSolutions` of
`sxs-collaboration/spectre`, `develop` at `c05896b` (2026-12-18):
`BouncingBlackHole`, `GaugeWave`, `LinearizedBondiSachs`,
`RobinsonTrautman`, `RotatingSchwarzschild` and `TeukolskyWave`. All but
`RobinsonTrautman` are the five tests of Barkett et al. (2020);
`RobinsonTrautman` came with Moxon et al. (2023). `LinearizedBondiSachs`
has the `(2, ±2)` and `(3, ±3)` modes. `TeukolskyWave` is strictly outgoing,
with a Gaussian `F(u) = a e^{−u²/k²}`; TreeGeneralizedHarmonic's wave of the
same name is regular at the origin and has another profile.

## Tests

`test/runtests.jl` runs every file of its list, or the files named as
arguments; it has no tiers and does not use TreeAMR's shared test code
**(proposed)**. The suite takes 45 seconds.

- **`package_tests`:** the public names, the package loads the transforms'
  backend itself, the round trip, the signature of the tests' metrics.
- **`conventions_tests`:** everything marked (checked) above.
- **`sample_tests`:** the spheres, the providers and the sampled quantities,
  against `BigFloat` differences. Of its 30 s, 23 compile SpacetimeMetrics'
  second derivatives, for one type of metric.
- **`modes_tests`:** the names, the closed form of a static hole, the decay and
  the convergence, the transforms from several tasks. The last says something
  only on several threads.
- **`file_tests`:** the round trip, the layout, restarts, crashes, refusals.

SpacetimeMetrics is a dependency of the tests, and a weak one of the package.

## Known limitations and open questions

- **The backend's transforms are not safe under threads,** not only the first
  of a pair `(s, ℓ_max)`. Measured at `ℓ_max = 16` on four threads (macOS, 12
  cores, FastTransforms 0.17):
  - In a threaded loop over 400 fields a quarter of the results are wrong, by up
    to `0.9` for data of order one, without an error; some runs crash. The
    plans have work arrays, and the plan cache is a plain `Dict`.
  - **A lock around each call is not enough:** with it, eight tasks at a time
    had up to nine results in ten wrong, by up to `5.9`. The failing
    part is the connection step, which runs in OpenMP; the analysis step under
    the lock is right. The cause is not known: a likely one is that the OpenMP
    library mistakes one of Julia's threads for another (unverified).
  - A lock and one OpenMP thread, `ft_set_num_threads(1)` before every call,
    gave no wrong result in some 10⁴, and are no slower: 162 µs against 189 at
    `ℓ_max = 16`, 148 against 167 at 24, 324 against 323 at 48.

  `transform` and `evaluate` in `src/modes.jl` do the last, and all of this
  package's transforms have to go through them. **They do not protect** against
  a caller that uses AbstractSphericalHarmonics directly in another task at the
  same time, such as a horizon finder: the plans are shared.
- **`ash_transform!` and `ash_evaluate!` allocate** a matrix of coefficients
  per call, although they are in place in their arguments. The 42 transforms of
  `worldtube_modes` allocate 1.8 MB at `ℓ_max = 20`.
- **A gap in a worldtube file's times is not detected.** A restart from later
  than the last row is accepted, since the file does not know the cadence. A
  restart time that differs from a row's by rounding leaves two rows next to
  each other: a solver has to pass the time it wrote.
- **SpacetimeMetrics has no Teukolsky wave.** It is `src/teukolsky.jl` in
  TreeGeneralizedHarmonic, on which this package cannot depend. Step 2 needs a
  copy in the tests, or the wave moved to SpacetimeMetrics.
- **HDF5 is bounded at 0.17,** as in TreeAMR and TreeGeneralizedHarmonic, with
  which the package has to resolve; 0.18 is released.

## Literature

Checked on 2026-12-30 against Crossref and arXiv, titles, authors, volumes and
pages, unless marked.

- J. N. Goldberg, A. J. Macfarlane, E. T. Newman, F. Rohrlich,
  E. C. G. Sudarshan, "Spin-s spherical harmonics and ð", J. Math. Phys. 8,
  2155 (1967).
- N. T. Bishop, R. Gómez, L. Lehner, J. Winicour, "Cauchy-characteristic
  extraction in numerical relativity", Phys. Rev. D 54, 6153 (1996),
  [arXiv:gr-qc/9705033](https://arxiv.org/abs/gr-qc/9705033).
- N. T. Bishop, R. Gómez, L. Lehner, M. Maharaj, J. Winicour, "High-powered
  gravitational news", Phys. Rev. D 56, 6298 (1997),
  [arXiv:gr-qc/9708065](https://arxiv.org/abs/gr-qc/9708065).
- N. T. Bishop, "Linearized solutions of the Einstein equations within a
  Bondi–Sachs framework, and implications for boundary conditions in numerical
  simulations", Class. Quantum Grav. 22, 2393 (2005),
  [arXiv:gr-qc/0412006](https://arxiv.org/abs/gr-qc/0412006).
- C. Reisswig, N. T. Bishop, D. Pollney, B. Szilágyi, "Characteristic
  extraction in numerical relativity: binary black hole merger waveforms at
  null infinity", Class. Quantum Grav. 27, 075014 (2010),
  [arXiv:0912.1285](https://arxiv.org/abs/0912.1285).
- C. J. Handmer, B. Szilágyi, "Spectral characteristic evolution: a new
  algorithm for gravitational wave propagation", Class. Quantum Grav. 32,
  025008 (2015), [arXiv:1406.7029](https://arxiv.org/abs/1406.7029).
- K. Barkett, J. Moxon, M. A. Scheel, B. Szilágyi, "Spectral
  Cauchy-characteristic extraction of the gravitational wave news function",
  Phys. Rev. D 102, 024004 (2020),
  [arXiv:1910.09677](https://arxiv.org/abs/1910.09677).
- J. Moxon, M. A. Scheel, S. A. Teukolsky, "Improved Cauchy-characteristic
  evolution system for high-precision numerical relativity waveforms", Phys.
  Rev. D 102, 044052 (2020), corrected 2021-08-04,
  [arXiv:2007.01339](https://arxiv.org/abs/2007.01339).
- J. Moxon, M. A. Scheel, S. A. Teukolsky, N. Deppe, N. Vu, F. Hébert,
  L. E. Kidder, W. Throwe, "SpECTRE Cauchy-characteristic evolution system for
  rapid, precise waveform extraction", Phys. Rev. D 107, 064013 (2023),
  [arXiv:2110.08635](https://arxiv.org/abs/2110.08635). The arXiv listing has
  the fifth author as N. Fischer.
- S. A. Teukolsky, "Linearized quadrupole waves in general relativity and the
  motion of test particles", Phys. Rev. D 26, 745 (1982).
- M. Ruiz, M. Alcubierre, D. Núñez, R. Takahashi, "Multipole expansions for
  energy and momenta carried by gravitational waves", Gen. Relativ. Gravit.
  40, 1705 (2008), [arXiv:0707.4654](https://arxiv.org/abs/0707.4654). The
  journal printed "Multiple expansions" in the title; a one-page item at 40,
  2467 (2008) has it as here, and its content was not seen.
- C. Reisswig, D. Pollney, "Notes on the integration of numerical relativity
  waveforms", Class. Quantum Grav. 28, 195015 (2011),
  [arXiv:1006.1632](https://arxiv.org/abs/1006.1632).
- SpECTRE's CCE tutorial, <https://spectre-code.org/tutorial_cce.html>, read
  at v2026.11.17.
