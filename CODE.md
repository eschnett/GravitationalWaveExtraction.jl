# GravitationalWaveExtraction — Design

**Status.** Steps 0 to 7 of `PLAN.md`: the conventions, [the worldtube
data](#the-worldtube-data) and [`Ψ₄` at finite radius](#ψ₄-at-finite-radius),
the first two of the three layers under [The design](#the-design); [the worldtube
files for SpECTRE](#spectres-cce-as-a-reference), which SpECTRE has read and whose results agree;
and the third layer: [the Bondi–Sachs data on the
worldtube](#the-bondisachs-data-on-the-worldtube), [the hypersurface equations on a
null cone](#the-null-cone), [the evolution from cone to
cone](#the-evolution-in-retarded-time), [the partially flat
gauge](#the-partially-flat-gauge) and [the waveform at scri⁺](#the-waveform-at-scri). It has not
seen a worldtube of the solver's yet. [How to extract a waveform](#how-to-extract-a-waveform) is for a
user. `PLAN.md` says which step builds what, and `HISTORY.md` who decided it and when.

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
- [`Ψ₄` at finite radius](#ψ₄-at-finite-radius)
  - [The slice's curvature](#the-slices-curvature)
  - [The tetrad and `Ψ₄`](#the-tetrad-and-ψ₄)
  - [The modes of `R Ψ₄`](#the-modes-of-r-ψ₄)
  - [The ADM integrals](#the-adm-integrals)
  - [The radiated energy and momenta](#the-radiated-energy-and-momenta)
- [The Bondi–Sachs data on the worldtube](#the-bondisachs-data-on-the-worldtube)
  - [The interface](#the-interface)
  - [The derivatives of the metric](#the-derivatives-of-the-metric)
  - [The null generators](#the-null-generators)
  - [The metric in affine null coordinates](#the-metric-in-affine-null-coordinates)
  - [The Bondi–Sachs quantities](#the-bondisachs-quantities)
  - [What the hierarchy needs](#what-the-hierarchy-needs)
  - [What was measured](#what-was-measured)
- [The null cone](#the-null-cone)
  - [The null cone's grid](#the-null-cones-grid)
  - [The radial solvers](#the-radial-solvers)
  - [The angular derivatives](#the-angular-derivatives)
  - [The filter](#the-filter)
  - [The hierarchy](#the-hierarchy)
  - [At scri⁺](#at-scri)
  - [The reference on the null cone](#the-reference-on-the-null-cone)
  - [What was measured of the hierarchy](#what-was-measured-of-the-hierarchy)
- [The evolution in retarded time](#the-evolution-in-retarded-time)
  - [The step](#the-step)
  - [The data on the first cone](#the-data-on-the-first-cone)
  - [`J` at the worldtube](#j-at-the-worldtube)
  - [The reset and `Ψ₀`](#the-reset-and-ψ₀)
  - [The sources](#the-sources)
  - [What a gauge can change](#what-a-gauge-can-change)
  - [The checkpoint](#the-checkpoint)
  - [What was measured of the evolution](#what-was-measured-of-the-evolution)
- [The partially flat gauge](#the-partially-flat-gauge)
  - [The map of the sphere](#the-map-of-the-sphere)
  - [The interpolation on the sphere](#the-interpolation-on-the-sphere)
  - [The worldtube's data in the new angles](#the-worldtubes-data-in-the-new-angles)
  - [The filter and the map](#the-filter-and-the-map)
  - [The first cone](#the-first-cone)
- [The waveform at scri⁺](#the-waveform-at-scri)
  - [The inertial time and the frame](#the-inertial-time-and-the-frame)
  - [The strain and the news](#the-strain-and-the-news)
  - [The Weyl scalars](#the-weyl-scalars)
  - [Uniform inertial time](#uniform-inertial-time)
  - [The identities among the outputs](#the-identities-among-the-outputs)
  - [The waveform file](#the-waveform-file)
  - [What was measured of the waveform](#what-was-measured-of-the-waveform)
- [How to extract a waveform](#how-to-extract-a-waveform)
- [The analytic worldtubes](#the-analytic-worldtubes)
- [SpECTRE's CCE as a reference](#spectres-cce-as-a-reference)
  - [SpECTRE's worldtube file](#spectres-worldtube-file)
  - [The writer](#the-writer)
  - [The reference run](#the-reference-run)
  - [How SpECTRE forms the Bondi–Sachs data](#how-spectre-forms-the-bondisachs-data)
  - [SpECTRE's waveform](#spectres-waveform)
  - [What SpECTRE returned](#what-spectre-returned)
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

- **`h = h₊ − i h×`, of spin weight `−2`,** with `h₊ = ½ (h_θ̂θ̂ − h_φ̂φ̂)` and
  `h× = h_θ̂φ̂` the transverse-traceless perturbation in the orthonormal frame
  `(e_θ, e_φ)`, times `r`. With the dyad above `J̄ = h₊ − i h×` at first order
  **(checked** as algebra**)**, so `h` is `J̄`'s `1/r` coefficient, as in
  SpECTRE.
- **`Ψ₄ = C_abcd k^a m̄^b k^c m̄^d`** with `k = (ν − e_r)/√2`, `m = (e_θ + i e_φ)/√2`,
  `ν` the slice's future unit normal and `(e_r, e_θ, e_φ)` right-handed and
  orthonormal. The Riemann tensor has the sign of `[∇_c, ∇_d] V^a = R^a_bcd V^b`.
  This is Ruiz et al. (2008), Eqs. (3.1) and (3.2), and the Einstein Toolkit's
  WeylScal4.
- **`Ψ₄ = −∂_t² h` for an outgoing wave far out,** and so
  `r Ψ₄ → −∂_u² h`, where `h` has its factor `r`. It is Ruiz et al., Eq. (3.3).

**How the sign was established.** By measurement, on the Teukolsky wave
(`psi4_tests`), and it agrees with the algebra: in the transverse-traceless
gauge `E_ij = −½ ∂_t² h_ij`, `m̄^i m̄^j h_ij = h₊ − i h×`, and for an outgoing wave
the magnetic part contributes as much again.

- `R Ψ₄ + ∂_t² (R h)`, `h` read off the metric at the same radius and differenced
  in time, is `3.5·10⁻⁴, 2.2·10⁻⁵, 1.4·10⁻⁶, 7.6·10⁻⁸` of the amplitude at
  `R = 5, 10, 20, 40`: it falls as `R⁻⁴`. `R h` itself is off its limit,
  `¾ sin²θ F⁗(t − R)`, by `O(1/R)`.
- The `(2, 0)` mode agrees with the wave's analytic one at finite radius
  ([below](#the-modes-of-r-ψ₄)).

**Moxon et al. (2020) have the same sign,** `r Ψ₄ → −∂_u H̄⁽¹⁾`, Eq. (94), with
the news `N = H̄⁽¹⁾` of Eq. (42) at `β⁽⁰⁾ = 0`. Their tetrad, Eq. (81), is in flat
space

    n = √2 (∂_u − ½ ∂_r) = (∂_t − ∂_r)/√2,     m = −q/(√2 r) = (e_θ + i e_φ)/√2

(`∂_r` at fixed `u` is `∂_t + ∂_r` at fixed `t`). So their `n` and `m` are `k` and
`m` here at leading order, and no factor or phase has to be converted at scri⁺.
At finite radius the tetrads differ, theirs being along the null cones and this
one along the slice and the coordinate radius.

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
is in a package extension, `ext/GravitationalWaveExtractionSpacetimeMetricsExt.jl`, so that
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
| 16 | 0.12 ms | 0.6 ms | 0.9 ms | 198 kB |
| 20 | 0.18 ms | 1.3 ms | 0.9 ms | 298 kB |
| 24 | 0.26 ms | 1.3 ms | 0.8 ms | 424 kB |

(An M-series laptop, one thread, the analytic provider of a boosted spinning
hole.) A run of `5000 M` sampled every `M/8` at `ℓ_max = 20` makes 12 GB a
sphere. The lapse and the shift are 29 % of it, and the modes of negative `m`,
which the fields' reality makes redundant, nearly half.

## `Ψ₄` at finite radius

From the second kind of provider, on the spheres of the worldtube data. Below,
`D` is the covariant derivative of `γ_ij`, `Γ` its connection, and indices are
moved with `γ_ij`.

### The slice's curvature

`curvature(jet)` returns `γ_ij, γ^ij, K_ij, ∂_k K_ij, R_ij, E_ij, B_ij` at a point.

- **The extrinsic curvature** has the sign of numerical relativity, as
  SpacetimeMetrics' and TreeGeneralizedHarmonic's:

      S_ij = ∂_t γ_ij − ∂_i β_j − ∂_j β_i + β^k (∂_i γ_jk + ∂_j γ_ik − ∂_k γ_ij)
      K_ij = −S_ij/(2α),     ∂_m K_ij = −∂_m S_ij/(2α) − K_ij ∂_m α/α

  with `β_i = g_ti`, `∂_m α` and `∂_m β^k` as [for the sampled
  quantities](#the-sampled-quantities), and `∂_m S_ij` by the product rule from
  `∂_m ∂_t γ_ij`, `∂_m ∂_i β_j` and `∂_m ∂_k γ_ij`.
- **The spatial Ricci tensor** is Baumgarte and Shapiro's form (*Numerical
  Relativity*, 2010; the equation's number was not looked up):

      R_ij = ½ γ^kl (∂_i ∂_l γ_kj + ∂_k ∂_j γ_il − ∂_i ∂_j γ_kl − ∂_k ∂_l γ_ij)
             + γ^kl (Γ^m_il Γ_mkj − Γ^m_ij Γ_mkl)

- **The electric and the magnetic part** of the Weyl tensor, `C_iajb ν^a ν^b` and
  its dual's, by the equations of Gauss and Codazzi:

      E_ij = R_ij + K K_ij − K_ik K^k_j
      B_ij = ε_(i^kl D_k K_l)j,     ε_xyz = √γ

**`E_ij` uses the vacuum equations.** Without them it has `− R_ab` of the
spacetime, whose `∂_t² g` no provider has. `B_ij` does not need them where it is
contracted with `m̄^i m̄^j`.

### The tetrad and `Ψ₄`

There are two tetrads, chosen by the keyword `tetrad` of `radial_triad`, `psi4` and
`psi4_modes`: `:coordinate`, the default, and `:normal`.

**The coordinate tetrad.** `radial_triad(γ, n)` orthonormalises, by Gram–Schmidt with
`γ_ij` and in this order, the contravariant vectors

    v₁ = (−n_y, n_x, 0) → e_φ,     v₂ = n → e_r,
    v₃^a = √γ γ^ad [dbc] e_φ^b e_r^c → e_θ

with `n` the coordinate direction from the sphere's centre. It is WeylScal4's
tetrad (`WeylScal4.m`, `va`, `vb`, `vc`), that of Baker, Campanelli and Lousto.
**It starts from `e_φ`,** not from `r̂` as TreeGeneralizedHarmonic's `CODE.md` can
be read. So `e_φ` is along the circles of constant `θ`, `e_r` is not the
sphere's normal, and at the poles there is no triad; the grid has no point there.

**The normal-based tetrad,** `tetrad = :normal`, has the unit normal of the coordinate
sphere, the `s^i` of [the null generators](#the-null-generators), for `e_r`:

    e_r^i = γ^ij n_j/√(γ^kl n_k n_l),     e_φ ∝ (−n_y, n_x, 0),     e_θ = e_φ × e_r

So `k` and `ℓ = (ν + e_r)/√2` are the sphere's null normals, and `e_θ`, `e_φ` and `m` are
tangent to it. The definition needs the sphere alone; only the phase needs the coordinates.

- **The phase is fixed by `e_φ`,** along the circles of constant `θ` **(proposed)**. They
  lie in the sphere, so `e_φ` is the same vector in both tetrads, and the two differ by a
  rotation about it alone. It is also the phase that the harmonics of spin weight `−2`
  need.
- **The default is unchanged to the last bit.** The choice is a type inside the package:
  with a branch in the default's code the compiler changed its last bits, by `3·10⁻¹⁹`.
- **`Psi4Modes` does not record its tetrad (proposed).** The name would have to go through
  `RadiatedIntegrals`, which a restart rebuilds from its fields, and change both
  constructors. So `push!` cannot tell when a caller mixes the two.

With either of them

    k = (ν − e_r)/√2,     m = (e_θ + i e_φ)/√2,     ν^a = (1, −β^i)/α
    Ψ₄ = C_abcd k^a m̄^b k^c m̄^d = (E_ij − i B_ij) m̄^i m̄^j

The second form follows from `C(e_r, m̄, e_r, m̄) = E(m̄, m̄)`, which is the
trace-freeness of `C`, and `C(ν, m̄, e_r, m̄) = i B(m̄, m̄)`, which is Codazzi's
equation with `e_r × m̄ = i m̄`. `psi4(jet, n)` is `Ψ₄` at a point and `psi4(sample)`
on a sphere.

- **On a boosted, spinning and displaced Kerr hole,** at `10 M`, it agrees with
  SpacetimeMetrics' Riemann tensor contracted with the same `k` and `m̄` to
  `2.0·10⁻¹⁸`, where `Ψ₄` is up to `4.8·10⁻⁴` and the Riemann tensor `5.0·10⁻³`.
  The Weyl and the Riemann tensor have the same contraction with these null
  vectors, in vacuum or not.
- **On a metric that is not vacuum** it is off by `½ R_ab m̄^a m̄^b`, by Gauss's
  equation. On the Teukolsky wave, a solution to first order in its amplitude
  `a`, the difference is that to `10⁻¹⁵` of `Ψ₄`, and of second order:

  | `a` | largest `Ψ₄` | against the Riemann tensor | less `½ R_ab m̄^a m̄^b` |
  |---|---|---|---|
  | 1e-1 | 1.57e-1 | 2.821e-5 | 1.1e-16 |
  | 1e-2 | 1.57e-2 | 2.825e-7 | 1.1e-17 |
  | 1e-3 | 1.57e-3 | 2.826e-9 | 9.2e-19 |

**What the choice is worth.** With `sin ψ = γ(e_θ, s)` the angle between the two `e_r`,

    Ψ₄(:normal) − Ψ₄(:coordinate) = −√2 ψ (E_ij − i B_ij) e_r^i m̄^j + O(ψ²)

They are equal where `γ_rθ = γ_rφ = 0`: on Minkowski and on a Kerr-Schild hole without
spin at the centre the triads agree to `2·10⁻¹⁶`. The largest values over a sphere about
the origin, for holes of `M = 1` in Kerr-Schild coordinates:

| hole | `Ψ₄`, `R = 40` | difference | relative, `R = 40` | at `R = 320` | the difference falls as | `Ψ₄` as |
|---|---|---|---|---|---|---|
| spin `0.8` | 9.9e-9 | 6.6e-12 | 6.7e-4 | 1.1e-5 | `R⁻⁷` | `R⁻⁵` |
| `2.3` off the centre | 8.2e-8 | 7.4e-9 | 9.0e-2 | 1.2e-2 | `R⁻⁶` | `R⁻⁵` |
| boosted, `v = 0.37` | 3.9e-6 | 4.3e-7 | 1.1e-1 | 1.5e-2 | `R⁻⁴` | `R⁻³` |

- **None of these is a wave.** They are stationary holes, whose `Ψ₄` is itself an effect of
  the tetrad, so the relative numbers are not the error of a waveform. For the boosted,
  spinning and displaced hole above, at `10 M`, the difference is up to `1.7·10⁻⁴` where
  `Ψ₄` is up to `4.8·10⁻⁴` with one tetrad and `5.2·10⁻⁴` with the other.
- **On the Teukolsky wave** both factors are of first order in the amplitude `a`, and so the
  difference is of second: `2.3·10⁻⁴ a²` in the `(2, 0)` mode at `R = 4`, where the mode is
  `16 a`. The convention `Ψ₄ = −∂_t² h` and its approach as `R⁻⁴` are the same for both.
- **The normal-based `Ψ₄` is the Riemann tensor's** with its own `k` and `m̄`, to `2.6·10⁻¹⁸`,
  on the hole and the sphere above.

**What WeylScal4 does.** Its Gram–Schmidt takes `e_φ` first (step 2 read its source), and
that is the coordinate tetrad.

**What SpECTRE does,** read at `c05896b` (2026-12-18), in
`src/PointwiseFunctions/GeneralRelativity/`. `gr::psi_4` in `Psi4.cpp` forms a complex `Ψ₄`,
of which `Psi4Real.cpp` and `Psi4Imag.cpp` take the parts as volume fields;
`support/Pipelines/Bbh/Inspiral.yaml` observes `Psi4Real`, "for visualization".

- **Its radial vector is neither of the two here.** It is the coordinate vector `x^i` from
  the origin, divided by its length in `γ_ij`: not the sphere's normal, and not made
  orthogonal to `e_φ`, as WeylScal4's is.
- **Its transverse frame is from the Cartesian axes:** `x̂` by Gram–Schmidt of `∂_x` against
  `r̂`, then `ŷ` of `∂_y` against both, `m̄ = x̂ − i ŷ` without `1/√2`. It is not along `θ` and
  `φ`, so the result is not a field of spin weight `−2` on a sphere as it stands. It is
  right-handed for `z > 0` and left-handed for `z < 0`, and degenerate at `z = 0`, where `r̂`,
  `∂_x` and `∂_y` are in one plane.
- **`Ψ₄ = −½ U⁸⁺_ij m̄^i m̄^j`,** with `U⁸⁺` the transverse and trace-free part of
  `E_ij − r^k (D_k K_ij − D_(i K_j)k)` (`WeylPropagating.cpp`, `ProjectionOperators.cpp`). A
  transcription of it, which is not in the tests, is `−(E_ij − i B_ij) m̄^i m̄^j` for `z > 0`,
  with `m̄` normalised and `e_r = r̂`, and for `z < 0` the complex conjugate of what the
  right-handed frame `(r̂, x̂, −ŷ)` gives, to `5·10⁻¹⁸` on the holes above. So its sign is the
  opposite of the one here.
- **`tetrad = :normal` is therefore not SpECTRE's tetrad.** What SpECTRE shares with it is the
  order, `e_r` first and the transverse frame after it. The sphere's normal is what its CCE
  uses on the worldtube, B(20) [below](#the-null-generators).

### The modes of `R Ψ₄`

`psi4_modes(sample; lmax = 8)` is the spin `−2` transform of `R Ψ₄`, `R` the
sphere's coordinate radius, up to `ℓ = 8`.

**The transform is at the sphere's own `ℓ_max`, and its result is cut**
**(proposed)**. The transform interpolates, so what lies above the sphere's
`ℓ_max` is aliased into every mode, the low ones too: the sphere has to resolve
the field and not only the modes reported. A worldtube's `16` to `24` does; `8`
does not. The error of the modes `ℓ ≤ 8` for the hole above, `2.3 M` off the
centre of a sphere of `10 M`, largest mode `4.7·10⁻³`:

| `ℓ_max` | 8 | 12 | 16 | 20 | 24 | 28 |
|---|---|---|---|---|---|---|
| error | 3.9e-6 | 2.0e-9 | 1.8e-12 | 1.2e-14 | 8.8e-17 | 3.1e-18 |

**The Teukolsky wave** has `Ψ₄ = −½ ḧ₊ + ½ (∂_r + 1/r) ḣ₊ − (3 sin²θ/4r) Ḃ`
exactly to first order in `a` at any radius, with `h₊ = 3 sin²θ (C − A/2)` and
Teukolsky's radial functions `A, B, C`. That is a `(2, 0)` mode alone. At
`R = 4` and `ℓ_max = 12`, errors over `a`:

| `a` | `(2, 0)` against the analytic | `(4, 0), (6, 0), (8, 0)` | all others |
|---|---|---|---|
| 1e-3 | 3.05e-5 | 3.02e-6 | 2.6e-15 |
| 1e-4 | 3.03e-6 | 3.01e-7 | 2.9e-15 |
| 1e-5 | 3.03e-7 | 3.01e-8 | 4.7e-15 |

The first two columns are the wave's second order, not the package's error.
Tilted by `rotate`, the wave has the rotated modes `m = −2 … 2`, to `8.6·10⁻⁶` of
`a` at `a = 10⁻⁵`, where the mode is `16`.

### The ADM integrals

`adm_integrals(sample; form)` takes a sample of either kind and returns the
energy, the momentum and the angular momentum, about the sphere's centre
**(proposed)**. The energy is the ADM mass in the sense of `γM`.

    E   = (1/16π) ∮ e R² dΩ,     P_i = (1/8π) ∮ p_i R² dΩ,
    J_i = (1/8π) ∮ [ijk] R n_j p_k R² dΩ

- **`form = :linear`,** the default **(proposed)**, has the integrands of the
  theory linearised in `h_ab = g_ab − η_ab`, indices moved with `δ_ij`:

      e = n_i (∂_j h_ij − ∂_i h_jj)
      p_i = (κ_ij − δ_ij κ_kk) n_j,     κ_ij = −½ (∂_t h_ij − ∂_i h_tj − ∂_j h_ti)

- **`form = :physical`** has the metric and the extrinsic curvature themselves:

      e = √γ γ^ij γ^kl (∂_j γ_ik − ∂_k γ_ij) n_l,     p_i = √γ (K_i^j − δ_i^j K) n_j

They are the textbook ADM expressions; the check of the factors and signs is the
holes below.

**The integral is `√(4π)` times the integrand's `(0, 0)` mode,** at the sphere's
`ℓ_max`. The integrand is formed at the points, so what counts is its own part
above `ℓ_max`. For a hole boosted by `v = 0.37` and `2.3 M` off the centre of a
sphere of `10 M` the energy's error is, in the linear form:

| `ℓ_max` | 4 | 8 | 12 | 16 | 20 |
|---|---|---|---|---|---|
| error | 1.4e-5 | 2.0e-8 | 2.4e-11 | 2.2e-14 | 2.2e-16 |

**The linear form is exact on Kerr-Schild holes, at every radius.** A Kerr-Schild
metric solves the linearised vacuum equations, for which these are conserved.
Static, spinning with a tilted axis, and boosted and displaced, from `10 M` to
`80 M`, `E = γM`, `P = γMv`, `J = aM` along the axis and `J = d × P` come out to
`7·10⁻¹⁶`, `J` relative to `R`. In other coordinates it has a `1/R` error too.

**The physical form approaches them as `1/R`.** The static hole gives
`M (1 + 2M/R)^(−1/2)`. The errors, in units of `M` and `M²`, of a static hole and
of the boosted, displaced one, for `P` and `J` the length of the error:

| `R/M` | static `E` | boosted `E` | boosted `P` | boosted `J` |
|---|---|---|---|---|
| 10 | −0.0871 | −0.1181 | 0.0522 | 0.00595 |
| 20 | −0.0465 | −0.0633 | 0.0275 | 0.00383 |
| 40 | −0.0241 | −0.0331 | 0.0143 | 0.00214 |
| 80 | −0.0123 | −0.0169 | 0.00735 | 0.00113 |
| 160 | −0.0062 | −0.0086 | 0.00373 | 0.00058 |

The angular momentum of a stationary hole about its axis is exact in this form
too. That `J` converges for the boosted hole is measured, not general: in
coordinates without the parity conditions of Regge and Teitelboim it need not.

### The radiated energy and momenta

`radiated_flux(lmax, I1, I2)` has the rates, from the modes `A_lm` of `R Ψ₄` and
their time integrals `I1 = ∫ A dt` and `I2 = ∫ I1 dt`, after Ruiz et al. (2008):

    dE/dt   = (1/16π) Σ |I1_lm|²                                            (3.8)
    dP₊/dt  = (1/8π) Σ I1_lm (a_lm Ī1_l,m+1 + b_l,−m Ī1_l−1,m+1
                              − b_l+1,m+1 Ī1_l+1,m+1),   P₊ = P_x + i P_y   (3.14)
    dP_z/dt = (1/16π) Σ I1_lm (c_lm Ī1_lm + d_lm Ī1_l−1,m + d_l+1,m Ī1_l+1,m) (3.15)
    dJ_x/dt = (1/32π) Σ Im[I2_lm (f_lm Ī1_l,m+1 + f_l,−m Ī1_l,m−1)]          (3.22)
    dJ_y/dt = −(1/32π) Σ Re[I2_lm (f_lm Ī1_l,m+1 − f_l,−m Ī1_l,m−1)]         (3.23)
    dJ_z/dt = (1/16π) Σ m Im[I2_lm Ī1_lm]                                    (3.24)

    a_lm = √((l−m)(l+m+1))/(l(l+1)),     c_lm = 2m/(l(l+1))           (3.16), (3.18)
    b_lm = (1/2l) √((l−2)(l+2)(l+m)(l+m−1)/((2l−1)(2l+1)))                  (3.17)
    d_lm = (1/l) √((l−2)(l+2)(l−m)(l+m)/((2l−1)(2l+1)))                     (3.19)
    f_lm = √((l−m)(l+m+1))                                                  (3.25)

`Im` is the real number here; the paper writes `Im(a + ib) = ib`, which is where
its factors of `i` and signs in (3.22) and (3.24) come from. The sum stops at the
modes' `ℓ_max`, terms with a mode above it included. `I1 = −∂_t h` and `I2 = −h`,
and the common sign drops out.

- **The sums are the integrals over the sphere** to `10⁻¹³`, on random modes up to
  `ℓ = 5`: `E`, `P` and `J_z` against integrals on a grid fine enough for the
  products, and `J_x`, `J_y` by rotating the wave.

**`RadiatedIntegrals` runs them in time,** by the trapezoidal rule throughout
**(proposed)**; `push!(r, modes)` advances by one sample. Its fields are its whole
state, plain numbers and vectors, 4 kB at `ℓ_max = 8`, and its constructor takes
them back: a run continued from them is the uninterrupted one to the bit.

- **The step:** the rule takes a frequency `ω` down by `(ωδ)²/12` an integration,
  so `E` and `P` are low by `(ωδ)²/6` and `J` by `(ωδ)²/4`. A Gaussian pulse of
  `ω = 0.8`, whose integrals are closed forms, has its energy low by
  `3.3 %, 0.83 %, 0.21 %, 0.05 %` at `δ = 1/2, 1/4, 1/8, 1/16`, and `J` by `1.1 %`
  at `1/4`. The worldtube's cadence of `M/8` is the one to use, not `M/4`.
- **The waves have to be absent at the start.** A constant missed in `I1` makes `I2`
  and so `J` drift, and what a binary's initial data radiate is in the sums.
- **The Teukolsky wave's energy** is `(3/40) (a/48)² λ √(π/2) 10395 = 0.4241 a² λ`,
  from its strain. From `Ψ₄` at `R = 10, 20, 40`, with a step of `1/64`, it is low
  by `2.3·10⁻³`, `9.8·10⁻⁴` and `6.4·10⁻⁴`: `0.18 (λ/R)²`, and `5·10⁻⁴` of the step.

**The cost** a sphere, on an M-series laptop at one thread, without the provider:

| `ℓ_max` | `psi4` | `psi4_modes` | `adm_integrals` |
|---|---|---|---|
| 8 | 0.33 ms | 0.34 ms | 0.02 ms |
| 16 | 1.2 ms | 1.2 ms | 0.09 ms |
| 24 | 2.6 ms | 2.6 ms | 0.18 ms |

A `push!` takes 2 µs. Nothing here is written to a file; that waits for the
solver's step.

## The Bondi–Sachs data on the worldtube

What the characteristic code takes from the Cauchy run: the metric on the sphere, turned
into the variables of [the Bondi–Sachs
metric](#the-dyad-and-the-bondisachs-variables) there. The method is Bishop et al.'s
(1998) in the form of Barkett et al. (2020), Sec. IV, in which the boundary is the
worldtube itself and not a sphere of constant Bondi radius. Equation numbers "B" below are
those of arXiv:1910.09677v2, and "M" those of Moxon et al. (2020), arXiv:2007.01339v2.
The code is `src/bondi.jl`.

### The interface

    bondi_worldtube(modes::WorldtubeModes; lmax)   the production path, from a file:
                                                   read_worldtube(path)[n]
    bondi_worldtube(sample::WorldtubeSample)       with a provider's derivatives
    bondi_modes(b, name)                           the modes of one field
    BONDI_QUANTITIES                               the fields' names and spin weights

Both return a `BondiWorldtube`: the time, the sphere, and a matrix over the sphere's points
for each of the fields

| field | meaning | weight | held fixed | equation |
|---|---|---|---|---|
| `R` | the worldtube's Bondi radius | 0 | | B(33), B(42) |
| `∂uR` | `∂_u R(u, x^A)` | 0 | `λ` and `y`: along the worldtube | B(35), B(44) |
| `ðR` | `ð R(u, x^A)` | 1 | `u`, `λ` and `y` | spectral |
| `β` | | 0 | | B(51) |
| `Q` | | 1 | | B(57) |
| `U` | | 1 | | B(54) |
| `W` | | 0 | | B(55) |
| `J` | | 2 | | B(45) |
| `H` | `∂_u J` | 2 | **`y`**, so along the worldtube | B(48) |
| `∂rβ`, `∂rU`, `∂rJ` | `∂_r` | 0, 1, 2 | `u` and the angles | B(53), B(56), B(47) over `∂_λ R` |
| `Hr` | `∂_u J` | 2 | **the Bondi radius `r`** | B(49), B(50) |

- **The coordinates** `u` and `x^A` are the Cauchy time `t` and the sphere's angles on the
  worldtube, and constant along the outgoing null rays from it.
- **At the worldtube, `y = −1`, `∂_y = (R/2) ∂_r`** by M(46a). The fields have `∂_r`
  **(proposed)**.
- **The names** `∂uR, ðR, ∂rJ …` and that the fields are matrices of values, real where the
  quantity is, are **(proposed)**; the modes are made on request.
- **`lmax`** puts the result on a finer grid than the modes', so that the products below alias
  less **(proposed)**. It is the modes' own by default.
- **Refused** with an `ArgumentError`: a worldtube from which the rays do not leave outwards,
  `N ≤ 0` below, as on or inside a horizon; and a cone that does not expand, `∂_λ R ≤ 0`,
  where `β` does not exist.

### The derivatives of the metric

A provider has `∂_i g_ab`. A worldtube file has the modes of `g_ab`, `∂_r g_ab` and
`∂_t g_ab`, and with `ð f = q^A ∂_A f` on the spin-0 Cartesian components and

    m^i = q^A ∂_A n^i = −(e_θ + i e_φ)^i,     m^i m_i = 0,   m^i m̄_i = 2

the gradient is

    ∂_i g_ab = n_i ∂_r g_ab + (1/r̆) Re(ð g_ab  m̄_i),     r̆ the coordinate radius.

The lapse and the shift in the file are not used; they are formed again from `g_ab`
**(proposed)**, so that both ways are the same algebra from there on.

### The null generators

    s^i = γ^ij n_j/σ,  σ² = γ^ij n_i n_j                          B(20)
    ν^μ = (1, −β^i)/α                                            B(21)
    ℓ^μ = (ν^μ + s^μ)/N,   N = α − β_i s^i                        B(22)

`s^i` is the sphere's unit normal, which the `e_r` of [`Ψ₄`'s
default triad](#the-tetrad-and-ψ₄) is not, and that of `tetrad = :normal` is.
The normalisation is `g(ℓ, ∂_t) = −1`. The derivative
of these along any direction, `d` the metric's and `dn` that of the coordinate normal, is

    ds^i = −γ^ij dγ_jk s^k + ½ s^i (s^j dγ_jk s^k) + (γ^ij dn_j − s^i s^j dn_j)/σ
    dν^μ = (−dα, β^i dα − α dβ^i)/α²
    dℓ^μ = [dν^μ + ds^μ − ℓ^μ (dα − d(β_i) s^i − β_i ds^i)]/N

with `dα` and `dβ^i` as [for the sampled quantities](#the-sampled-quantities). For `d = ∂_t`,
`dn = 0`, they are B(23)–B(25). For `d = q^A ∂_A`, `dn = m`; the paper does not write it out.

### The metric in affine null coordinates

`λ` is the affine parameter of the rays, zero on the worldtube, and `(u, λ, x^A)` the
coordinates of B(26)–B(32), with `g_uλ = −1`, `g_λλ = g_λA = 0`. Their angular components are
contracted with the dyad: with `p^i = r̆ m^i = q^A ∂_A x^i`, `L^μ = q^A ∂_A ℓ^μ` and
`∂_λ = ℓ^μ ∂_μ` on Cartesian components, B(31) is

    a = ½ q^A q^B g_AB = ½ p^i p^j γ_ij                 k = ½ q^A q̄^B g_AB = ½ p^i p̄^j γ_ij
    ∂_u a = ½ p^i p^j ∂_t γ_ij                          ∂_u k = ½ p^i p̄^j ∂_t γ_ij
    ∂_λ a = ½ p^i p^j ∂_λ γ_ij + L^μ p^i g_μi           ∂_λ k = Re(½ p^i p̄^j ∂_λ γ_ij + L^μ p̄^i g_μi)
    c = q^A g_uA = p^i g_ti
    ∂_λ c = L^μ g_tμ + p^i ∂_λ g_ti + p^i g_iμ ∂_u ℓ^μ

The dyad does not depend on `u` or `λ`. The Bondi radius is the fourth root of the
determinant, and its derivative along `u` or `λ` is B(35):

    R⁴ = det g_AB/det q_AB = k² − |a|²,     dR = (k dk − Re(ā da))/(2R³)

`ðR` and `ð ∂_λ R` are taken spectrally, by the transform on the sphere, as SpECTRE does:
the second would need second derivatives of the metric. The inverse of the angular metric is,
on `w = q^A w_A`,

    up(w) = q_A g^AB w_B = (k w − a w̄)/R⁴
    (∂_λ up)(w) = (∂_λ k w − ∂_λ a w̄)/R⁴ − 4 (∂_λ R/R) up(w)

and `v^A w_A = Re(V w̄)` for `V = q_A v^A`. With it B(32) reads

    G = q_A g^λA = up(c),   ∂_λ G = up(∂_λ c) + (∂_λ up)(c),   g^λλ = −g_tt + Re(G c̄).

### The Bondi–Sachs quantities

    J = a/R²,   K = k/R²                                                  B(45)
    ∂_λ J = ∂_λ a/R² − 2 (∂_λ R/R) J,   ∂_λ K = Re(J̄ ∂_λ J)/K              B(47)
    H = ∂_u a/R² − 2 (∂_u R/R) J                                           B(48)
    β = −½ ln ∂_λ R                                                        B(51)
    ∂_λ β = R/(8 ∂_λ R) (|∂_λ J|² − (∂_λ K)²)                               B(53)
    U = −(G + up(ðR)/∂_λ R)                                                B(54)
    W = [∂_λ R g^λλ + 2 (Re(G ð̄R) − ∂_u R) + Re(up(ðR) ð̄R)/∂_λ R − 1]/R     B(55), B(37)
    ∂_λ U = −[∂_λ G + up(ð∂_λ R)/∂_λ R + (∂_λ up)(ðR)/∂_λ R] + 2 ∂_λ β (U + G)   B(56)
    Q = R² (J ∂_λ Ū + K ∂_λ U)                                             B(57)
    ∂_r = ∂_λ/∂_λ R                                                        B(38)
    H_r = H − ∂_u R ∂_r J                                                  B(49)

`e^{2β} ∂_λ R = 1` turns `Q`'s definition into the form with `∂_λ`.

**The vacuum equations are used once,** in B(53), which replaces `∂_λ² R`. So `Q`, `∂rU` and
`∂rβ` assume vacuum at the worldtube, and nothing else does. The sign of B(53) is right and
that of the two papers after it wrong: [below](#where-the-papers-disagree).

### What the hierarchy needs

The hypersurface equations of Moxon et al. (2020) in `y`, each integrated from `y = −1`:

| equation | integrates | boundary value | coefficients from the worldtube |
|---|---|---|---|
| M(53) | `∂_y β` | `β` | |
| M(56) | `(1 − y) ∂_y Q + 2Q` | `Q` | `ðR/R` |
| M(59) | `∂_y U` | `U` | `R` |
| M(62) | `(1 − y) ∂_y W + 2W` | `W` | `R`, `ðR/R` |
| M(65), M(66) | `(1 − y) ∂_y H + H + …` | `H`, at fixed `y` | `R`, `ðR/R`, `∂_u R/R` |

- **The hierarchy takes `β, Q, U, W, H` and `R, ∂_u R`,** and no radial derivative; it forms
  `ðR` itself ([below](#the-hierarchy)). M(65) is for the `H` of this package, at fixed `y`.
- **The evolution takes `J`,** at every step, and `∂_r J` for the first cone.
- **[The partially flat gauge](#the-worldtubes-data-in-the-new-angles) takes all of these** and `J`,
  `∂_r J` and `∂_r β`.
- **`Hr` and `∂rU`** are for comparisons only, with SpECTRE, the papers and the analytic
  solutions.

### What was measured

In `bondi_tests`, and the vacuum equations in `riemann_tests`. "The modes" is the production
path.

- **Schwarzschild at rest,** Kerr-Schild, at `15 M` from the modes: `β`, `U`, `J`, `∂rU`,
  `∂rJ` below `7·10⁻¹⁶`; `H`, `Hr`, `∂uR` zero; `Q` to `5.5·10⁻¹⁵` and `ðR` to
  `1.7·10⁻¹⁴`, which are of size `R` times rounding; `R` the coordinate radius and
  `W = −2M/R²` to rounding. The same holds at `3 M` and `100 M`.
- **Against the null cone itself** (`test/helpers/null_cone.jl`): the rays followed off the
  worldtube to second order, the metric pulled back to their coordinates, and everything
  differenced in `BigFloat`, `∂_λ² R` included. It shares no formula with the above and does
  not use the vacuum equations. For a spinning, boosted, displaced hole at `12 M`, the
  bouncing hole at `15 M` and a displaced gauge wave, where no field vanishes, all thirteen
  agree to `4·10⁻¹⁶`, but for `ðR` and `Q`, to `5·10⁻¹⁴`, and `R`, to `2·10⁻¹⁵`.
- **The linearised solution** of `ℓ = 2` and `3` at `r = 5`: a metric that is exactly of the
  Bondi–Sachs form gives back its variables to `10⁻¹⁵`, `Q` and `ðR` to `2·10⁻¹⁴`. The metric
  that is itself linear in the amplitude `a` has the errors, from the modes,

  | `a` | `β` | `U` | `W` | `Q` | `R` | `∂uR` | `J` | `H` |
  |---|---|---|---|---|---|---|---|---|
  | 1e-2 | 7.2e-6 | 5.9e-5 | 3.7e-4 | 2.3e-4 | 1.3e-4 | 2.1e-4 | 5.2e-7 | 1.3e-6 |
  | 1e-3 | 7.2e-8 | 5.9e-7 | 3.7e-6 | 2.3e-6 | 1.3e-6 | 2.1e-6 | 5.2e-10 | 1.3e-9 |
  | 1e-4 | 7.2e-10 | 5.9e-9 | 3.7e-8 | 2.3e-8 | 1.3e-8 | 2.1e-8 | 5.2e-13 | 1.3e-12 |

  second order in `a`, and third in `J, H, Hr` and `∂rJ`: there `J = j/√(1 − |j|²)`, `j` the
  analytic one, which has no term of second order. The fields themselves are, over `a`,
  `β 0.32, U 0.87, W 1.7, Q 2.2, J 1.0, H 0.81`.
- **The modes against the provider,** the largest difference on the sphere, for the spinning,
  boosted hole `2.3 M` off the centre of a sphere of `12 M` and for the bouncing hole:

  | `ℓ_max` | 8 | 12 | 16 | 20 | 24 | 28 |
  |---|---|---|---|---|---|---|
  | hole, `J` | 1.4e-5 | 9.4e-8 | 8.0e-10 | 6.3e-12 | 4.2e-14 | 9.0e-16 |
  | hole, `β` | 1.0e-4 | 1.4e-6 | 1.2e-8 | 8.8e-11 | 8.4e-13 | 7.4e-15 |
  | hole, `Q` | 1.7e-3 | 2.2e-5 | 2.7e-7 | 3.5e-9 | 3.3e-11 | 3.4e-13 |
  | bouncing, `Q` | 5.6e-7 | 1.0e-10 | 2.8e-14 | 3.5e-14 | 5.3e-14 | 8.4e-14 |

  `Q` is the worst, being `R²` times a radial derivative of the shift.
- **The spin weights** hold under `q^A → e^{iψ} q^A` to `4·10⁻¹⁵` in every field.
- **A rotated metric's modes, rotated back,** are the first one's to `1.8·10⁻⁶` (`Q`:
  `9.3·10⁻⁶`) at `ℓ_max = 12`, `1.4·10⁻¹⁰` (`5.0·10⁻⁹`) at 20 and `1.2·10⁻¹³`
  (`3.1·10⁻¹²`) at 28.
- **The Teukolsky wave** has `J̄ = h₊ − i h×` at the worldtube to `9·10⁻⁵ a²`, at `r = 4`,
  and its modes other than `(2, 0)` are of second order in `J, β, U` and `W`.
- **The cost** at one time: 0.8 to 1.6 ms from the modes at `ℓ_max = 16` to `24`, and 0.3 to
  0.6 ms from a sample. A run of `5000 M` at `M/8` takes a minute (an estimate).

`scripts/compare_bondi.jl WORLDTUBE BONDI` compares this, quantity by quantity, with the
`BondiCceRXXXX.h5` that SpECTRE's `PreprocessCceWorldtube` leaves. On SpECTRE's own files the
two agree to rounding ([What SpECTRE returned](#what-spectre-returned)).

## The null cone

Given `J` on an outgoing null cone and the Bondi–Sachs data at its worldtube, the vacuum
equations determine the other variables on the cone, by radial integrations in the order
`β → Q → U → W → H`. "M" are the equations of Moxon et al. (2020), arXiv:2007.01339v2, "B"
those of Barkett et al. (2020), arXiv:1910.09677v2, and "M23" those of Moxon et al. (2023),
arXiv:2110.08635v1. The code is `src/cone.jl`, the grid and its linear algebra, and
`src/hypersurface.jl`, the equations.

    NullCone(lmax, nradial; filter)                  the grid
    solve_cone(cone, J, b::BondiWorldtube)           a `ConeFields`: β, Q, U, W, J, H
    solve_cone(cone, J; R, ∂uR, β, Q, U, W, H)       the same from the values themselves
    filter_cone(cone, f, s)                          a field of spin s, filtered

`solve_cone` does not know the gauge **(proposed)**. It takes matrices over the worldtube's
points, and any Bondi-like coordinates will do in which `J` is given too. Inside, it is two
stages: `solve_βQU` needs `R, β, Q, U`, and `solve_WH` the result and `∂uR, W, H`. **Between
them `U` may be changed by a function of the angles,** as the partially flat gauge does, whose
`∂_u R`, `W` and `H` at the worldtube are only known once `U` at scri⁺ is; `solve_WH` forms
everything that depends on `U` itself, and `∂_y U` from M(59).

### The null cone's grid

A field is an array over `θ`, `φ` and `y`: the values on an `EquiangularGrid(ℓ_max)` at each
of `n ≥ 4` points in `y = 1 − 2R/r`, from the worldtube, `y = −1`, to scri⁺, `y = 1`, both
of which are points.

**The points are Legendre–Gauss–Lobatto's** **(proposed)**, as SpECTRE's (M23, Sec. III B), so
that a volume can be compared with SpECTRE's node by node. Barkett et al. (2020) have
Chebyshev's; the two were not compared by measurement. They are the eigenvalues of the
recurrence matrix of the Jacobi polynomials `P^{(1,1)}`. The operators are dense `n × n`
matrices, made once:

- **`∂_y`** is that of the interpolating polynomial, by the barycentric formula, with a
  diagonal that makes the derivative of a constant zero. `∂_y²` is it twice.
- **`∫_{−1}^y`** is exact for polynomials to degree `n − 1`, by
  `∫ P_k = (P_{k+1} − P_{k−1})/(2k + 1)`, M23(32).

### The radial solvers

Three forms, M(48), M(49) and M(50):

| form | for | solution |
|---|---|---|
| `∂_y f = S` | `β`, `U` | the matrix of `∫_{−1}^y`, plus the boundary value |
| `(1 − y) ∂_y f + 2f = S` | `Q`, `W` | the inverse of the collocation matrix, made once |
| `(1 − y) ∂_y f + f + (1 − y) J (ℒ f + ℒ̄ f̄) = S` | `H` | a real `n × n` system at each angle |

- **The boundary value** at `y = −1` stands in the place of the equation there, which is not
  imposed.
- **At `y = 1` nothing is imposed.** The equation itself is `2f = S` there, or `f = S` for
  `H`, since every function on the grid is a polynomial and `(1 − y) ∂_y f` vanishes. It is one
  of the collocated equations. The homogeneous solutions `(1 − y)²` and `1 − y` are what the
  boundary value fixes.
- **Each is exact** where the solution is a polynomial of degree `n − 1`, whatever `J` and
  `ℒ`. SpECTRE solves the second form by the modes, M23(40), and adds `(1 − y)²`; that differs
  from this by the truncation.
- **Regularity** is a condition on `S`, not on the solver. If `S` has a part `(1 − y)²` in the
  second form, or `1 − y` in the third, beyond what the regularity conditions M(69) and M(71)
  allow, the solution has a term `(1 − y)² ln(1 − y)` or `(1 − y) ln(1 − y)`. Then the error
  falls as a power of `n` and nothing blows up: for `S = (1 − y)²` it is
  `3.4·10⁻³, 1.9·10⁻⁴, 1.1·10⁻⁵` at `n = 8, 16, 32`.

**The system for `H`** has the unknown `g = 2 Re(ℒ f)`, one real number at each point
**(proposed)**. With `P` the solution operator of `(1 − y) ∂_y f + f`,

    f = P [S − (1 − y) J g],     g + 2 Re(ℒ P [(1 − y) J g]) = 2 Re(ℒ P S)

This is the same discrete solution as the system of size `2n` for the real and the imaginary
part, M(51), in a system of half the size; the tests compare the two.

### The angular derivatives

The equations have `ð` at fixed `r`, and the grid has it at fixed `y`. By M(46c), and with
`ϵ = ðR/R`,

    ð|_r f = ð|_y f − (1 − y) ϵ ∂_y f,     ð̄|_r f = ð̄|_y f − (1 − y) ϵ̄ ∂_y f

- **Below, `ð` is at fixed `r`,** and `ð∂_y f` is `ð` at fixed `r` of the field `∂_y f`. A
  second derivative is the first one applied twice, so that `ððR` is not needed.
- **`ð|_y` commutes with `∂_y`,** which gives `ð∂_y f` without another transform.
- **No spin beyond 2 appears** if `ðJ` and `ð∂_y J` stand only in products, by the product rule:
  `C̄ ðJ = ð(J C̄) − J ðC̄` and `Ū ð∂_y J = ð(Ū ∂_y J) − ∂_y J ðŪ`.
- **All go through `transform` and `evaluate`,** one sphere after another, and products are
  formed at the points, without dealiasing.

### The filter

`ConeFilter(lmax; α, halfpower)` drops the modes with `ℓ > lmax`, and multiplies the `k`-th
Legendre coefficient along each ray, `k = 0 … n − 1`, by

    exp(−α (k/(n − 1))^{2p}),     p = halfpower

- **`solve_cone` filters `H`, after it is solved for, and nothing else** **(proposed)**, as
  SpECTRE (`Cce/Components/CharacteristicEvolution.hpp`). `J` is then the sum of filtered
  fields. `β, Q, U, W` come from it afresh at each time and are not filtered. Barkett et al.
  (2020), Sec. IV D, filter all six.
- **The defaults** are `lmax = ℓ_max − 2`, `α = 35`, `p = 64`, those of SpECTRE's example input
  for `LMax = 20`: they remove the last radial coefficient and hardly touch another. `α = 108`,
  `p = 8` is Barkett et al.'s, who also drop the two highest `ℓ`.
- **The filter does not keep the boundary value** of `H`, which is why the evolution [sets `J`
  there](#j-at-the-worldtube). It changes it by what it removes,
  `2·10⁻¹⁰` on the hole of the table below at 12 points, and `6·10⁻⁸` with Barkett et al.'s.
- **Moxon et al. (2023) have no filter in the paper,** only in the code.
- **`filter_cone(…; keep_ends = true)`** gives back what the radial part takes from the values at
  `y = ±1`, with a function linear in `y`. The [partially flat gauge](#the-filter-and-the-map) has `H`
  filtered so, and the worldtube's gauge not.
- `filter = nothing` turns it off; the comparisons below are made so.

### The hierarchy

In the numerical coordinates, `z = 1 − y`, `K = √(1 + JJ̄)`, and `(JJ̄)′ = ∂_y (JJ̄) = 2 Re(J̄ ∂_y J)`.

**`β`,** M(53) **with the sign of B(53):**

    ∂_y β = +(z/8) [∂_y J ∂_y J̄ − ((JJ̄)′)²/4K²]

**`Q`,** M(56) and M(57):

    z ∂_y Q + 2Q = −4 ðβ − z [2Λ + 2 Λ̄ J/K − 2 ð∂_y β − 2ϵ ∂_y β + (ð̄∂_y J + ϵ̄ ∂_y J)/K]
    4Λ = −ð(J̄ ∂_y J) + J ð∂_y J̄ − ðJ̄ ∂_y J + ð(JJ̄) (JJ̄)′/2K² + ϵ (J ∂_y J̄ − J̄ ∂_y J)

**`U`,** M(59):

    ∂_y U = (e^{2β}/2R) (K Q − J Q̄)

**`W`,** M(62) and M(61), whose real part is all that enters:

    z ∂_y W + 2W = 2 Re ð̄U + z [½ Re(ð̄∂_y U + ϵ̄ ∂_y U) + (e^{2β} Re Λ_W − 1)/2R]
    Λ_W = ðβ ðJ̄ + ½ ð̄ð̄J + J [(ð̄β)² + ð̄ð̄β] + |ð(JJ̄)|²/8K³ + (1 + K²)/2K − ð̄ð(JJ̄)/8K
          − ð(JJ̄) ð̄β/2K − |ð̄J|²/4K − J̄ ðð̄J/4K − K (ð̄ðβ + |ðβ|²) + ¼ (J Q̄² − K QQ̄)

M(61) has `−ðβ ðJ̄ + 2 ð̄β ð̄J` for the first term, with the same real part.

**`H`,** M(65)–M(67) and M(64), **corrected in three places:**

    z ∂_y H + H + z J (ℒ H + ℒ̄ H̄) = S^P + z S^R,     ℒ = ½ [−∂_y J̄ + J̄ (JJ̄)′/2K²]

    S^P = −½ [ð(J Ū) + ð̄(J U) + 2 J ðŪ] + 2 W J − K ðU
    S^R = 2 J Re 𝓑 + (z/2) V ∂_y² J − ½ (U ð̄∂_y J + Ū ð∂_y J) + J² ∂_y J̄ [𝒟/4 + J̄ ðU/2K]
          + ½ ∂_y J [−Re ð̄U − 2 Re(U ϵ̄) + W + z ∂_y W − J̄ ðU/K + K J ð̄Ū − ½ (K² + 1) 𝒟]
          + (e^{2β}/2R) [J/2K³ + ½ K ð̄J C + C̄ J² ðJ̄/2K − 2 J Re 𝓐 + ðC − C̄ ðJ/2K + C²]

    V = W + z/2R + 2 ∂_u R/R,     C = ðβ − ½ Q,     𝒟 = ðŪ − ð̄U
    2𝓑 = 1/2R + ∂_y W − 4 V ∂_y β − J̄ ðU (JJ̄)′/2K
          + ½ U [ð̄J ∂_y J̄ + ð̄(J̄ ∂_y J) − J̄ ð̄∂_y J − ð̄(JJ̄) (JJ̄)′/2K²]
    𝓐 = ¼ ððJ̄ − [ðð̄(JJ̄) − 2 J̄ ðð̄J]/16K³ − (J̄ ðð̄J − 3)/4K
          + ½ ðJ̄ [C + J ð̄(JJ̄)/4K³ − ð̄J (1 + 2JJ̄)/4K³]

- **M(67) has `+1` for the `−4` in front of `V ∂_y β`;** the sign goes with that of their `β`
  equation, the factor does not.
- **M(66c) has `J̄ ðU` for `J̄ ðU/K`** in the coefficient of `½ ∂_y J`.
- **M(66c) has a further `−ðŪ ∂_y J`** in that coefficient, which does not belong there: it is
  in `−Re ð̄U − ½ 𝒟` already.

SpECTRE's code, `Cce/Equations.cpp`, has all three as here, and the plus in `β`. **How each was
decided** is [below](#what-was-measured-of-the-hierarchy).

### At scri⁺

**All of `β, Q, U, W, J, H` are finite at `y = 1`,** the last sphere of the arrays, in any
Bondi-like gauge in which `J` is regular. The code relies on it, and only on it: no factor of
`r` is divided out, and `r` itself is not formed. By the equations at `z = 0`, where `ð` at
fixed `r` and at fixed `y` agree,

    Q = −2 ðβ,     W = Re ð̄U,     H = S^P

to rounding, as the discrete solution has it too. `β` and `U` are what the integrals give.

- **In the partially flat gauge,** `J = U = 0` at scri⁺, so that `W` and `H` vanish there, and
  `β` and `Q` do not, M(72)–M(77).
- **A coefficient of `1/r`** is a derivative at `y = 1`: with `f = f⁽⁰⁾ + f⁽¹⁾/r + …`,
  `f⁽¹⁾ = −2R ∂_y f` and `f⁽²⁾ = 2R² ∂_y² f`. These are finite, and lose digits as `n²` and `n⁴`.
- **`J` with a part that breaks the regularity conditions** gives logarithms. In the partially
  flat gauge a `1/r²` part of `J` is one, M(74). In the gauge of a worldtube, where `U` and `J`
  do not vanish at scri⁺, even `J = A z + B z³` does: on the data of the hole of the table
  below the last Legendre coefficient of `H` falls from `3·10⁻⁹` at 12 points to `3·10⁻¹⁰` at
  32 only, where `H` is `0.03`; on those of the bouncing hole it is `10⁻¹³`.

### The reference on the null cone

`test/helpers/cone_volume.jl` has the variables on the whole cone, scri⁺ included, for any
metric and any worldtube, from the null rays: it follows the rays, takes the metric's
components in the coordinates `(u, λ, x^A)` they carry, and transforms `λ` to `r`. **It uses
no field equation,** and no formula of `src/bondi.jl` or `src/hypersurface.jl`; it shares `ð`
and the transforms with them.

- **The rays** are geodesics of the metric in Cartesian coordinates, integrated by
  extrapolation of order 12 in `ln(1 + λ/a)`. They start along the outgoing null normal of a
  closed surface `X(u, n)`, with `g(ℓ, ∂_u X) = −1`.
- **The derivatives:** `ð` of the four Cartesian components, which have spin 0; `∂_u` by central
  differences of eighth order between nine cones; `∂_λ` spectrally on Gauss–Radau points
  in `s`, `λ = a (1 + s)/(1 − s)`, which leave out scri⁺. The regular combinations are then
  evaluated there: the interpolant in `s` reaches it.
- **The worldtube need not be a sphere,** so flat space will do: on the cones of a moving, wavy
  ellipsoid (`wavy_surface`) `J` is up to `0.3` and nothing vanishes. `wavy_flat_space` is flat
  space in coordinates in which that surface is a sphere, for the worldtube of a run. A metric in moving
  coordinates is followed in those in which it is at rest.
- **Its own error** is rounding far out, of some `10⁻⁹` in `Q` and `W` and `10⁻¹⁰` or less in the
  others. Where there is a closed form, a metric exactly of the Bondi–Sachs form, it agrees
  with it to `4·10⁻¹¹` in `J`, `5·10⁻¹⁰` in `H` and `W` and `2·10⁻⁹` in `Q`; at the worldtube
  of the two holes, with the package's data there.
- `null_cone_bondi` differences in `BigFloat` at a point of the worldtube, and is not extended
  into the volume **(proposed)**: `J` is needed at every point of the cone.

### What was measured of the hierarchy

In `cone_tests` and `hypersurface_tests`, and the tables by `scripts/check_cone.jl`.

**The radial solvers alone** are exact on polynomials to `10⁻¹³`, and converge on
`e^{iky}/(3.5 + y)`, `k ≤ 1.5`:

| `n` | 6 | 10 | 14 | 18 |
|---|---|---|---|---|
| `∂_y f = S` | 3.3e-5 | 1.5e-9 | 5.7e-13 | 4e-16 |
| `(1 − y) ∂_y f + 2f = S` | 6.3e-4 | 3.6e-8 | 2.0e-11 | 1.1e-14 |
| `H`'s form | 8.4e-4 | 4.4e-8 | 2.3e-11 | 1.2e-14 |

**Against the null cone:** the largest error on the cone, with `J` and the boundary values from
the reference at `ℓ_max = 32`. The largest `|J|` is 0.30, 0.13 and 0.005.

| case | `ℓ_max` | `n` | `β` | `Q` | `U` | `W` | `H` |
|---|---|---|---|---|---|---|---|
| flat space, wavy surface | 8 | 16 | 9.2e-6 | 7.7e-5 | 5.3e-5 | 6.9e-4 | 3.3e-4 |
| | 16 | 16 | 1.0e-8 | 3.3e-7 | 1.2e-7 | 2.4e-6 | 7.2e-7 |
| | 24 | 16 | 7.7e-12 | 7.2e-10 | 1.8e-10 | 5.0e-9 | 8.9e-10 |
| | 32 | 16 | 2.6e-12 | 1.8e-10 | 9.5e-12 | 2.7e-10 | 2.3e-10 |
| | 32 | 6 | 9.4e-10 | 1.9e-7 | 1.6e-8 | 2.0e-6 | 2.3e-7 |
| | 32 | 8 | 3.0e-12 | 5.9e-10 | 4.2e-11 | 1.5e-9 | 3.7e-10 |
| spinning, boosted hole, `12 M` | 8 | 16 | 2.0e-5 | 8.5e-5 | 4.9e-5 | 3.2e-4 | 1.8e-4 |
| | 16 | 16 | 6.2e-8 | 7.5e-7 | 1.5e-7 | 2.6e-6 | 1.7e-6 |
| | 24 | 16 | 1.3e-10 | 4.8e-9 | 5.6e-10 | 1.3e-8 | 7.4e-9 |
| | 32 | 16 | 2.6e-12 | 5.2e-10 | 4.3e-12 | 1.0e-10 | 1.0e-10 |
| | 32 | 6 | 1.3e-7 | 5.6e-5 | 1.4e-6 | 2.2e-5 | 1.1e-5 |
| | 32 | 8 | 2.9e-9 | 1.3e-6 | 3.1e-8 | 6.3e-7 | 2.5e-7 |
| | 32 | 12 | 3.3e-12 | 7.5e-10 | 1.6e-11 | 2.9e-10 | 2.2e-10 |
| bouncing hole, `15 M` | 8 | 16 | 2.0e-10 | 1.5e-9 | 2.3e-6 | 1.5e-5 | 9.8e-6 |
| | 16 | 16 | 6.9e-13 | 5.8e-10 | 9.7e-11 | 1.9e-9 | 7.8e-10 |
| | 20 | 16 | 1.3e-12 | 6.4e-10 | 3.2e-12 | 1.1e-9 | 2.2e-11 |
| | 32 | 6 | 2.1e-11 | 2.0e-8 | 6.4e-10 | 4.7e-8 | 1.3e-8 |

The last digits are the reference's. Twelve radial points hold these solutions, and `ℓ_max`
is what limits: a factor of about 20 to 100 for every four degrees.

- **Every term of the equations counts.** Each of 74 changes that leave out or simplify one
  term leaves an error of `5·10⁻⁷` to `0.5` in flat space at `ℓ_max = 24`, where that of the full equations is
  `6·10⁻⁹` in `W` and `1.4·10⁻⁹` in `H`. So does each misprint:

  | as printed | error of | flat space | spinning hole | bouncing hole |
  |---|---|---|---|---|
  | (nothing) | `H` | 1.4e-9 | 5.7e-9 | 1.2e-10 |
  | M(53), the sign of `β` | `β` | 2.2e-2 | 2.5e-3 | 2.3e-6 |
  | M(67), `+V ∂_y β` | `H` | 4.1e-4 | 3.2e-6 | 1.9e-10 |
  | M(66c), `J̄ ðU` | `H` | 6.6e-6 | 7.7e-8 | 1.2e-10 |
  | M(66c), `−ðŪ ∂_y J` | `H` | 2.0e-3 | 5.7e-5 | 2.1e-8 |

  The bouncing hole does not see two of them, because its `J` is small.
- **Appendix B of Barkett et al. (2020),** another derivation of the same equations, was
  evaluated on the reference in flat space at `ℓ_max = 24`: B(B1)–B(B6) with B(B7)–B(B13) hold
  as printed, to the truncation, `10⁻⁹` in `Q` and `4·10⁻⁸` in `H`. Their `ð` of a `ρ`
  derivative has to be read as `∂_ρ r` times `ð` of the `r` derivative.
- **The linearised solution,** on a sphere of radius 5 and on a worldtube
  `R = 5 (1 + 0.2 (n_x n_z + n_y/2))` that moves: what is left is of second order in the
  amplitude `a`, in every variable, to 2 % over `a = 10⁻², 10⁻³, 10⁻⁴`. It is
  `β 0.0043, Q 0.18, U 0.013, W 0.086, H 0.34` times `a²` on the second. At `a = 10⁻⁷` the
  error over `a` falls with `ℓ_max = 6, 9, 12` as `8·10⁻⁵, 3·10⁻⁶, 6·10⁻⁸` in `H`, down to that
  second order, `3·10⁻⁸`. Six radial points hold it.
- **Schwarzschild** has `H = 0` to `10⁻¹⁴` from the worldtube's data at `15 M`, and exactly from
  exact ones, on a worldtube of any shape; `W = −2M/r²` to `6·10⁻¹⁵` and `6·10⁻¹⁷`. The rotating
  hole keeps its closed form to `10⁻¹²`.
- **Noise in `J`** of size `δ` at every point makes errors of up to `30δ` in `Q`, `12δ` in `W` and
  `15δ` in `H`, at `ℓ_max = 24` and 12 to 20 points.
- **The cost** of one `solve_cone`, at one thread on an M3 Pro that other work was running on,
  the best of 20, with the default filter:

  | `ℓ_max` | `n = 12` | `n = 16` | `n = 20` |
  |---|---|---|---|
  | 16 | 6 ms | 10 ms | 12 ms |
  | 20 | 14 ms | 19 ms | 24 ms |
  | 24 | 13 ms | 20 ms | 22 ms |

  About 60 % of it are the transforms, 13 there and 18 back for each sphere at 10 to 24 µs. They
  take turns whatever the threads. `H`'s systems take 1 to 3 ms, and the algebra at the points
  the rest, with 24 to 80 MB of allocations.

## The evolution in retarded time

`J` is stepped from cone to cone, with [the hierarchy](#the-hierarchy) as its rate of change and
[the worldtube's data](#the-bondisachs-data-on-the-worldtube) as the boundary values. "M", "B" and
"M23" are the papers as [above](#the-null-cone). The code is `src/evolution.jl`.

    ev = CharacteristicEvolution(cone, source; J, first, gauge, reset)     at the first cone
    evolve!(ev; until, steps, observer) -> the number of steps      as far as the source goes
    save_checkpoint(path, ev)
    ev = load_checkpoint(path, source; gauge)

    FileSource(path; lmax, block)                   the worldtube of a run
    ProviderSource(provider_at, sphere, times)      an analytic one, sampled on the fly
    inverse_cubic(cone, b)                          J on the first cone

### The step

    ∂_u J = H     at fixed y and angles,

with nothing added for the grid that moves with the worldtube: `H` is that derivative
([above](#the-compactified-radius-and-h)). It is stepped by the classical fourth-order
Runge–Kutta rule over two samples of the worldtube, `h = 2δ`. With `F_n(J)` the filtered `H` of
the cone with `J` and the worldtube's sample `n`:

    k₁ = F_n(J),  k₂ = F_{n+1}(J + h k₁/2),  k₃ = F_{n+1}(J + h k₂/2),  k₄ = F_{n+2}(J + h k₃)
    J ← J + h (k₁ + 2k₂ + 2k₃ + k₄)/6

- **Every stage is at a sample,** and nothing is interpolated in time. SpECTRE chooses its
  steps by itself, with an Adams–Bashforth rule of third order in M23, Fig. 5, and interpolates
  the worldtube's data to them; Barkett et al. (2020), Sec. IV E, have an adaptive Dormand–Prince rule.
- **`J` at `y = −1` is set to the worldtube's `J`** after each step **(proposed)**, without the
  angular modes the filter drops, and [the rest of the ray with it](#the-reset-and-ψ₀). The stages are left alone. [Below](#j-at-the-worldtube) is why.
- **The first cone's `J` loses the modes that the filter drops** **(proposed)**. `H` never has
  any, so that they would stay as they were for the whole run.
- **The three samples of a step have to be at equal distances,** to `10⁻⁶ h`. A missing sample
  is therefore an error, wherever it is. The cadence may change from one step to the next.
- **A `J` that is not finite is an error,** which names the step.
- **The memory** is one state, the solved cone, the stages, and `block` rows of the file.

### The data on the first cone

By default they are M23(16), which is B(62) in `y` and SpECTRE's `InverseCubic`:

    J = A (1 − y) + B (1 − y)³,     A = (3J + R ∂_r J)/4,     B = −(J + R ∂_r J)/16

with `J` and `∂_r J` at the worldtube, so that `J` and `∂_y J = (R/2) ∂_r J` are matched there.
It has no `(1 − y)²`, which would be a logarithm later, and vanishes at scri⁺. Any other `J` on
the cone may be given instead.

### `J` at the worldtube

`H` at the worldtube is data, so `J` there is the integral of it and known besides. Three things
make the two differ: the filter, which changes `H` at `y = −1`; the step, since the integral is
Simpson's rule; and noise. For the linear equations about a hole at rest a constant error of `J`
at `y = −1` is the one mode that is neither damped nor grows: nothing corrects it. On the bouncing
hole, with steps of `M/2`, the largest difference of `J` at `y = −1` and the largest error of `J`
on the cone:

| | `ℓ_max`, `n` | after `20 M` | `200 M` | `400 M` | error at `400 M` |
|---|---|---|---|---|---|
| left alone | 12, 10 | 9.3e-10 | 1.1e-8 | 2.1e-8 | 2.5e-8 |
| | 16, 12 | 1.0e-11 | 1.1e-10 | 2.2e-10 | 2.0e-9 |
| left alone, no filter | 12, 10 | 4e-15 | 4e-15 | 4e-15 | 1.1e-6 |
| | 16, 12 | 6e-15 | 6e-15 | 6e-15 | 1.5e-8 |
| set after each step, `:linear` | 12, 10 | 2e-16 | 2e-16 | 2e-16 | 6.9e-9 |
| | 16, 12 | 3e-16 | 3e-16 | 3e-16 | 1.9e-9 |
| `:point` | 12, 10 | 2e-16 | 2e-16 | 2e-16 | 9.9e-9 |
| | 16, 12 | 3e-16 | 3e-16 | 3e-16 | 1.9e-9 |

- **The filter makes a drift that is linear in time,** `5·10⁻¹¹` and `5·10⁻¹³` a unit of `M` at
  the two resolutions. Within a period the step's own part is there too, up to `3·10⁻⁹`.
- **The filter is needed:** without it the error on the cone grows.
- **Setting `J`** removes the drift and keeps the fourth order. The neutral mode is then damped,
  by `10⁻³` a step at `h = R/10`, and the step limit is the same.
- **Taking the worldtube's `H` unfiltered** at `y = −1` was tried and removes the filter's part
  only. SpECTRE does neither (`Cce/Components/CharacteristicEvolution.hpp`).
- **Noise** in `H` at the worldtube does not add up either
  ([below](#what-was-measured-of-the-evolution)).
- **How `J` is set** is the option `reset`, the [next section](#the-reset-and-ψ₀).

### The reset and `Ψ₀`

`reset = :linear`, the default, spreads the correction of `J` along the ray. `:point`, which was
the only way until 2026-12-31, changes `J` at the one point `y = −1`, and **that spoils `Ψ₀` from a
distant worldtube.** With `δ` what `J(−1)` is off by,

    :linear      J(y) ← J(y) + δ (1 − y)/2
    :point       J(y) ← J(y) + δ ℓ₀(y),       ℓ₀(−1) = 1, and 0 at every other point

- **The kink of `:point`.** `ℓ₀` is the point's Lagrange polynomial, with `N = n − 1`

      ℓ₀(y) = ± (1 − y) P_N′(y)/(N(N + 1)),
      |ℓ₀‴(1)| = 3 P_N‴(1)/(N(N + 1)),     P_N‴(1) = (N + 3)!/(48 (N − 3)!)

  which is `169`, `1024` and `3481` for `n = 8, 12, 16`.
- **The size.** `J(−1)` is Simpson's rule for the integral of the worldtube's `H`, whose error is
  `h⁵/2880 ∂_u⁵J` a step. The cone hardly moves the kinks while a wave passes, so that they add up to
  `h⁴/2880 ∂_u⁴J`. With `Ψ₀ = −(3/2) J⁽³⁾ + … = 2R³ ∂_y³J + …`, [above](#the-weyl-scalars),

      |δΨ₀| ≈ 2R³ · (h⁴/2880) |∂_u⁴J(−1)| · |ℓ₀‴(1)|

  which goes as `h⁴`, `R²` for a wave, whose `J(−1)` is `J⁽¹⁾/R`, and as `n^4.4` from 8 to 16
  points, where `n^4.6` was measured. For the Teukolsky wave of [the reference
  run](#the-reference-run) it has no free number:

  | over the largest `Ψ₀` | `n = 6` | 8 | 10 | 12 | 16 |
  |---|---|---|---|---|---|
  | `R = 50`, `h = 1/4`, this formula | 0.078 | 0.31 | 0.85 | 1.9 | 6.4 |
  | measured against SpECTRE | 0.078 | 0.32 | 0.89 | 2.1 | 8.0 |
  | `R = 100`, `h = 1/4`, this formula | 0.31 | 1.2 | 3.4 | 7.6 | 26 |
  | measured | 0.31 | 1.3 | 3.5 | 7.8 | 28 |

- **`:linear`** leaves `J` at scri⁺, keeps `J⁽²⁾ = 0` and has no third derivative. It changes `J⁽¹⁾` by
  `Rδ`, as `:point` does too, since `|ℓ₀′(1)| = ½` for every `n`. The value at `y = −1` is then
  set to the bit.
- **The stepping itself is smooth:** without a reset the error of `J` has no Legendre coefficient
  above rounding beyond the third on the linearised solution, where with `:point` the coefficients
  to the eleventh are of one size.

**What was measured.** The Teukolsky wave of the reference run (`a = 10⁻³`), 12 points, steps of `1/4`,
the largest difference of any mode from SpECTRE's:

| `reset` | `R` | strain | news | `Ψ₄` | `Ψ₂` | `Ψ₁` | `Ψ₀` |
|---|---|---|---|---|---|---|---|
| `:point` | 50 | 3.6e-5 | 2.3e-6 | 2.2e-5 | 9.7e-6 | 1.1e-3 | 2.1 |
| `:linear` | 50 | 3.7e-5 | 9.9e-7 | 2.1e-5 | 2.7e-6 | 4.2e-4 | 6.6e-4 |
| `:point` | 100 | 5.5e-5 | 1.5e-6 | 2.1e-5 | 9.6e-6 | 2.5e-3 | 7.8 |
| `:linear` | 100 | 5.6e-5 | 1.0e-6 | 2.1e-5 | 3.0e-6 | 1.3e-3 | 4.2e-3 |

- **With `:linear` they do not depend** on `n = 8, 12, 16` to two digits, and `Ψ₁` and `Ψ₀` hardly on
  the step from `1/2` to `1/16`.
- **What is left is not the evolution's.** Against the closed form of first order,
  `Ψ₀ = −(3/2) ∂_u⁻² h` for `ℓ = 2` from [the identities](#the-identities-among-the-outputs), it is `2·10⁻³` at `a = 10⁻³` and `2·10⁻⁴` at `10⁻⁴`: the
  wave's own second order. At `R = 100` SpECTRE's `Ψ₀` drifts after the pulse, to `3.6·10⁻⁵` of a peak
  of `8.6·10⁻³`, where this package's stays at `2.6·10⁻⁵` and falls.
- **The closed form is the Riemann tensor's** to `1.5·10⁻⁴` in `Ψ₀` and `3·10⁻⁵` in `Ψ₁`, at
  `a = 10⁻⁴` and width 1, extrapolated from `r = 62.5` and `125`. From the `r = 500` and `1000` of
  `riemann_tests` rounding, which goes as `r⁵`, leaves `10⁻²` in `Ψ₀`.
- **On the orbiting hole** `Ψ₀Ψ₂ − ⅔Ψ₁²` over `⅔Ψ₁²` is `1.2·10⁻⁵` for `1.0·10⁻²` at `h = M/2`, and
  `3.1·10⁻⁶` for `3.2·10⁻⁴` at `M/4`, with 12 points.
- **Noise** in the worldtube's data, about a hole at rest with `R = 100 M`, comes out in `Ψ₀` at
  `4·10⁷` times its size with any `n`; with `:point` at `6·10⁹, 7·10¹⁰, 4·10¹¹` with 8, 12 and 16
  points. The strain's is `5·10³` for `1.1` to `2.2·10⁴`.
- **The step limit** is the same, to `0.005 R`.
- **For `1000 M`** at `R = 15 M`, `ℓ_max = 12`, `n = 10`, `h = M/2`, as in [the table of long
  runs](#what-was-measured-of-the-waveform), the largest values in `0 … 100 M`, `450 … 550 M` and
  `890 … 990 M`. Type D is `Ψ₀Ψ₂ − ⅔Ψ₁²`, and all of them should be zero:

  | hole, `reset` | news | change of the strain | type D |
  |---|---|---|---|
  | bouncing, `:point` | 9.8e-7, 9.3e-7, 1.2e-6 | 7.3e-6, 1.5e-4, 4.6e-4 | 0.39, 2.5, 4.6 |
  | bouncing, `:linear` | 9.7e-7, 9.4e-7, 9.2e-7 | 6.5e-6, 3.8e-5, 7.1e-5 | 0.017, 0.018, 0.018 |
  | orbiting, `:point` | 5.2e-7, 7.7e-7, 2.0e-6 | 5.1e-5, 5.0e-4, 1.5e-3 | 0.45, 3.0, 5.5 |
  | orbiting, `:linear` | 8.2e-7, 8.2e-7, 8.2e-7 | 5.2e-5, 2.9e-4, 5.2e-4 | 1.9e-4, 3.0e-4, 1.7e-3 |

  So with `:point` the kink grows with the time, near a hole too. **Slightly worse** with
  `:linear`: the news of the orbiting and the rotating hole in the first `100 M`, `8.2·10⁻⁷` for `5.2`
  and `5.1·10⁻⁷`; the orbiting hole's in `20 M`, by 10 to 30 %, `3.2·10⁻⁸` for `2.6·10⁻⁸` at `h = M/4`,
  and `300 M` after the cubic ansatz, `8.2·10⁻⁷` for `3.8·10⁻⁷`; and the regular linearised
  solution's strain, by 20 %. All of these are the step's error at sizes far below `10⁻⁵`, but for
  the strain at the coarsest step.

**Tried and not taken,** on the same wave:

- **No reset** does as well for `Ψ₀`, and it is what SpECTRE does. The neutral mode is then free, and
  the strain's error against the exact one is 6 and 17 times that with `:linear` at `R = 50` and `100`
  and steps of `1/2`.
- **`(1 − y)³/8` for `(1 − y)/2`** is a static mode and changes `J⁽³⁾` by `δ`: `Ψ₀` is off by `2.0·10⁻³` and
  `7.0·10⁻³` for `R = 50` and `100`.
- **The filter** does not matter: off, at `α = 108, p = 8`, or without `keep_ends` the error stays at
  `1.9` to `2.1`, and without the reset at `6.6·10⁻⁴`.
- **`J(−1)` set in the stages too,** at the point, is worse, `3.4` and `9.8`.
- **Shorter steps by interpolating the worldtube in time** with `:point`: `Ψ₀` falls as `h⁴` if six
  samples or more are used, to `8·10⁻³` at a quarter of the step and four times the cost; with four
  samples the interpolation makes it worse, `5.7`.
- **Richardson's extrapolation** from steps of `1/2` and `1/4`: `0.075` and `0.12`.
- **`Ψ₀` from `∂Ψ₀ = −½ðΨ₁ + ¾h̄Ψ₂`** by quadrature: `9·10⁻⁴` and `4.2·10⁻³` on this wave. It needs
  `Ψ₀` on the first cone and adds up every error of `Ψ₁`: over `390 M` of
  the orbiting hole it goes off by `2.3·10⁻²` with `:point`, where the direct one is off by `0.15`.
  With `:linear` the two agree to `7·10⁻⁵`.
- **A fit of `J` by `z` and `z³`** gives `2·10⁻³`, because the wave's `J` has no other power of `z`;
  it is wrong where `J` has.

**The default is `:linear`.** Erik decided it on 2026-12-31, on these measurements and with what is
slightly worse. `:point` stays available. **A run from before that is continued with
`:point`:** its checkpoint has no `reset`, which is read so, and `load_checkpoint` and an
`extract_waveform` that is not told a `reset` go on with it. Its `Ψ₀` stays as bad as it was; to
have the new one the run has to be started again.

### The sources

A `WorldtubeSource` is a sequence of samples: `length(source)`, which may grow, and `source[n]`, a
`BondiWorldtube`. `evolve!` asks for them in order and once each.

- **`FileSource`** reads the file of [step 1](#the-worldtube-file) in blocks of 16 rows and turns
  a row into Bondi–Sachs data when it is asked for. The file is open only while it is read. It can
  be read while a solver has it open for writing (tried with two processes on macOS only).
- **`ProviderSource`** samples `provider_at(t)` at given times. Its data differ from the file's by
  the modes' truncation: `7·10⁻⁷, 2·10⁻¹⁰, 2·10⁻¹⁴` in `J` at `ℓ_max = 6, 10, 14` after `2 M` of
  the bouncing hole.

### What a gauge can change

The evolution goes through four functions of a `ConeGauge` **(proposed)**, so that the partially
flat gauge is a new type and no change of the code. `b` is the worldtube's data at the stage's time
and `extra` a `NamedTuple` of arrays that the gauge evolves with `J`, by the same stages:

| function | returns | default |
|---|---|---|
| `initial_extra(g, cone, b, J)` | `extra` on the first cone | nothing |
| `inner_boundary(g, cone, b, extra)` | `(; R, β, Q, U)` for `solve_βQU` | those of `b` |
| `outer_boundary!(g, cone, b, extra, s)` | `(; ∂uR, W, H)` for `solve_WH`, and `∂_u` of `extra` | those of `b` |
| `boundary_J(g, cone, b, extra)` | what `J` at `y = −1` is set to after a step, or `nothing` | `b.J` |

- **`keeps_ends(g)`** says whether [the filter](#the-filter) leaves `H` at both ends of the cone;
  `false` by default.
- **`s` is the first half's solution** on the cone, with `J, ∂J` (`∂_y J`)`, K, β, ∂β, Q, U` and
  `R, ϵ`. `outer_boundary!` may take a function of the angles off `s.U`, in place, and the
  equations for `W` and `H` then have the new `U`.
- **They are not exported.** A gauge adds methods to `GravitationalWaveExtraction.initial_extra` and so on.
- **`extra` is not filtered** and may have arrays of any shape, `Float64` or `ComplexF64`.
- **An observer,** `observer(c::SolvedCone)`, gets every cone once: the first one and that after
  each completed step. `c` has `u`, all the `ConeFields`, `R` and `∂uR` as the gauge has them,
  `extra`, `∂extra` and the `worldtube` it was solved from. This costs no further solve: the cone
  is the next step's first stage.

`evolution_tests` has a gauge that takes a rigid rotation out of `U`, under which the rotating
hole is at rest to rounding, and evolves an angle and two clocks. A rate that depends on `u` alone
is integrated by Simpson's rule, and its error is that rule's, `h⁴/2880`.

### The checkpoint

An HDF5 file with `J` and the gauge's quantities as datasets, and as attributes `u`, the sample's
number, the cone's `lmax`, `nradial` and filter, the worldtube's centre and radius, the gauge's
name, and whether an observer has had the cone. It is written beside the old one and then moved
into its place.

- **A resumed run is the uninterrupted one to the bit,** in another process and with another number
  of threads too. The first stage is solved again from `J`.
- **The `reset`** is in it too. One without it is from before there was a choice and goes on with
  `:point`, not with the default ([The reset and `Ψ₀`](#the-reset-and-ψ₀)).
- **It refuses** another gauge's name, another sphere, a source that is too short, and one whose
  sample has another time.
- **To follow a run that is going on:** `evolve!` returns when the file has no two further rows, in
  the middle of a step or not; it can be called again, or a checkpoint saved and loaded later.
- **What an observer writes** is its own business: after a crash the cones since the last
  checkpoint come again. `save_checkpoint(path, ev; also = h5 -> …)` puts what the observer keeps in the same
  file, so that both are of one moment.

### What was measured of the evolution

In `evolution_tests`, and the tables by `scripts/check_evolution.jl`.

**Against the null cone** at the later time, which has [no field
equation](#the-reference-on-the-null-cone) in it, from its exact `J` at the earlier one: the
largest error of `J` through the volume. Flat space on the wavy surface runs from `u = 0.7` to
`4.7` at radius 5, with `|J|` up to `0.28`. The bouncing hole runs from `5` to `15`, and `|J|` goes
up to `0.013` on the way. The orbiting hole, a hole at a distance of `1 M` from the axis in
coordinates that rotate with `ω = 0.1`, runs from `0` to `10`, with `|J| = 0.0032`.

| `ℓ_max` | `n` | `h` | flat space | bouncing | orbiting |
|---|---|---|---|---|---|
| 8 | 12 | 1/4 | 7.5e-4 | 4.4e-6 | 5.1e-8 |
| 12 | 12 | 1/4 | 1.8e-5 | 4.1e-8 | 4.4e-10 |
| 16 | 12 | 1/4 | 6.2e-7 | 4.7e-10 | 4.4e-10 |
| 20 | 12 | 1/4 | 5.6e-8 | 2.5e-10 | 4.4e-10 |
| 20 | 5 | 1/4 | 9.1e-6 | 4.6e-6 | 2.0e-6 |
| 20 | 6 | 1/4 | 5.8e-7 | 4.4e-7 | 1.1e-7 |
| 20 | 8 | 1/4 | 5.6e-8 | 1.4e-9 | 4.3e-10 |
| 20 | 12 | 2 | 7.7e-3 | 1.4e-6 | 1.3e-5 |
| 20 | 12 | 1 | 9.9e-5 | 6.2e-8 | 1.2e-7 |
| 20 | 12 | 1/2 | 1.0e-6 | 3.9e-9 | 7.1e-9 |
| 20 | 12 | 1/8 | 1.9e-8 | 1.8e-11 | 2.7e-11 |

So the time evolution, the grid that moves with the worldtube and the hierarchy fit together,
with every nonlinear term. The step's error falls by 14 to 23 for each halving on the bouncing hole;
where the steps are coarse against the motion it falls faster.

**The linearised solution** with `J⁽⁰⁾ = 0`, `B = 0`, `C_a = 3/2`, `ν = 1`, on a sphere of radius 5 with
steps of `2π/40`: the largest error of `J` over the amplitude `a`, up to 1, 10 and 100 periods.

| `a` | 1 | 10 | 100 |
|---|---|---|---|
| 1e-2 | 8.0e-5 | 1.3e-4 | 1.3e-4 |
| 1e-3 | 8.0e-6 | 1.3e-5 | 1.4e-5 |
| 1e-4 | 8.0e-7 | 1.4e-6 | 1.4e-6 |

It is the second order in `a` that the solution leaves, and it stops growing. At `a = 10⁻⁷` the
error over a period is `3.9·10⁻⁵, 2.5·10⁻⁶, 1.5·10⁻⁷` with
8, 16 and 32 steps a period, which is the orders 3.99 and 4.02, and `4·10⁻³, 3·10⁻⁴, 9·10⁻⁹` with 4,
5 and 6 radial points. The solution has the degree 4, but the filter takes the last coefficient, so
that 5 points do not hold it.

**A hole at rest** stays at rest, `J < 10⁻¹⁴` after 100 steps of `M`, from `J = 0` and from the
worldtube's own data.

**Long runs** at `R = 15 M`, `ℓ_max = 16`, `n = 12` and `h = M/2`, to `1000 M`, 2000 steps:

| hole | largest `J` | error at `10 M` | `100 M` | `500 M` | `990 M` | `1000 M` |
|---|---|---|---|---|---|---|
| bouncing | 1.3e-2 | 4.5e-8 | 1.9e-9 | 1.9e-9 | 4.5e-8 | 1.9e-9 |
| rotating | exactly 0 | 8e-16 | 1.0e-15 | 1.0e-15 | 1.0e-15 | 9e-16 |
| orbiting | 3.2e-3 | 7.1e-9 | 1.4e-8 | 1.4e-8 | 1.4e-8 | 1.4e-8 |

Nothing grows. (The bouncing hole is where it started at `100 M` and in the middle of its motion at
`990 M`; the error is the step's.) They take one to two minutes each.

**Noise** of `10⁻¹³` at every point and sample in every field at the worldtube, relative in `R`: the
largest change of `J`, over `10⁻¹³`, at the same resolution and step.

| | `u = 1` | 10 | 100 | 300 | 1000 |
|---|---|---|---|---|---|
| bouncing | 6.7 | 8.8 | 8.1 | 6.7 | 8.1 |
| rotating | 6.5 | 7.0 | 7.6 | 7.5 | 8.9 |
| bouncing, `J` at `y = −1` not set | 6.6 | 8.0 | 11 | 19 | 36 |
| rotating, `J` at `y = −1` not set | 6.9 | 7.2 | 11 | 19 | 30 |

It does not grow. (With `reset = :point` it was `15` and `10` at `u = 1000`.) Where `J` at the worldtube is only the
integral of `H`, it grows as `√u`, a random walk of the neutral mode.

**The step limit.** The equations linearised about a hole at rest of radius `R` are a matrix for
each `ℓ`, and `h` is stable if no eigenvalue of the Runge–Kutta step, `J` at `y = −1` being set, is
above one. The largest such `h/R`:

| `R = 15 M`, `ℓ_max` | `n = 8` | 12 | 16 | 20 |
|---|---|---|---|---|
| 8 | 0.56 | 0.39 | 0.25 | 0.19 |
| 12 | 0.31 | 0.34 | 0.25 | 0.19 |
| 16 | 0.19 | 0.23 | 0.24 | 0.18 |
| 20 | 0.12 | 0.16 | 0.18 | 0.14 |
| 24 | 0.078 | 0.11 | 0.13 | 0.11 |

| `R = 100 M`, `ℓ_max` | `n = 12` | 20 |
|---|---|---|
| 16 | 0.22 | 0.16 |
| 20 | 0.15 | 0.13 |
| 24 | 0.11 | 0.11 |

- **Evolutions agree:** with noise of `10⁻¹³` at the worldtube of the hole at rest, 400 steps of
  `0.95` of the limit stay below `10⁻⁸` in all 26 cases, and with `1.1` of it they do not in 22.
  In the other four, `ℓ_max = 20` and `24` with 20 points at both radii, the growth is too slow to
  show in 400 steps.
- **It is of the order of `R`,** `11 M` or more at `R = 100 M` in this table, and `M/4` is far below
  it. The step is chosen for its error, not for stability.
- **Close to the limit noise is amplified** before it decays: the powers of the step's matrix reach
  `10` at `h = R/10` and some `10³` at `R/5`, for `ℓ_max = 16` and 16 points.
- **The limit is that of small `J` and of a worldtube at rest.** In other coordinates `U` advects
  as well, and the step has to resolve the worldtube's motion.

**The cubic ansatz** on the first cone where the exact `J` is another one, `ℓ_max = 16`, `h = M/2`:
the largest difference of `J` from the exact one, which is at scri⁺. The displaced hole is at
rest at `(1, 0, 0.5)`; the bouncing hole starts at `u = 7`.

| after | 0 | 1 | 10 | 50 | 100 | 200 | 400 |
|---|---|---|---|---|---|---|---|
| displaced | 4.0e-3 | 3.9e-3 | 2.7e-3 | 3.5e-4 | 1.8e-5 | 5.2e-8 | 1.1e-10 |
| bouncing | 5.1e-3 | 4.9e-3 | 3.5e-3 | 4.5e-4 | 2.2e-5 | 8.3e-8 | 2.7e-8 |
| orbiting | 3.2e-3 | 3.1e-3 | 2.2e-3 | 2.8e-4 | 1.4e-5 | 4.2e-8 | 1.4e-8 |

- **All of `J` at scri⁺ is wrong at first,** since the ansatz vanishes there and the exact `J` in the
  worldtube's gauge does not. It falls by `e` in some `18 M` at `R = 15 M`, so by `1.2 R`. In the
  partially flat gauge, where the exact `J` vanishes at scri⁺ too, the transient is another one.
- **The logarithm** does not build up in these runs: the second to last Legendre coefficient of `H`
  stays below `3·10⁻¹²` at 12 points and `4·10⁻¹⁴` at 20 for the three holes, and falls to rounding
  for the displaced one. With `reset = :point` it is up to `2·10⁻¹⁰`, which is the reset's
  [kink](#the-reset-and-ψ₀).

**The cost** of a step, four cones, on the same machine under load:

| `ℓ_max` | `n = 12` | `n = 16` | `n = 20` |
|---|---|---|---|
| 16 | 29 ms | 44 ms | 51 ms |
| 20 | 61 ms | 80 ms | 97 ms |
| 24 | 63 ms | 84 ms | 98 ms |

At `ℓ_max = 20`, `n = 16` and `h = M/4` a run of `5000 M` takes half an hour (an estimate).

## The partially flat gauge

In the worldtube's own gauge the angles at scri⁺ move, `U⁽⁰⁾ ≠ 0`, and the cone has pure-gauge
logarithms. The production gauge is Moxon et al.'s (2020), Sec. III: other angles `x̂`, constant
along the generators of scri⁺, on the same cones. The code is `src/flat_gauge.jl` and
`src/interpolation.jl`.

    PartiallyFlatGauge()                    the gauge, for `CharacteristicEvolution(…; gauge)`
    flatten_scri(cone, J)                   a J in the worldtube's angles, brought to it

**The coordinates** are `(u, r̂, x̂)` with `u` the worldtube's time still, `x^A = x^A(u, x̂)` on
the whole cone, and `r̂ = ω r`. `x` and `x̂` are the worldtube's angles and the cone's grid.
**The evolved `J` is `Ĵ`, the metric's in these coordinates,** and so is everything a
`SolvedCone` has in this gauge, `R` and `∂uR` included. `U = J = 0` at scri⁺, `β` is not zero
there, and `u` is not the inertial time.

**`y` is the same,** `1 − 2R̂/r̂ = 1 − 2R/r`, since `R̂ = ω R`. So the transformation is one of
the sphere alone at every fixed `y`, and `∂_u` at fixed `y` has no radial term. That is what
makes the formula for `Ĥ` below shorter than the papers'.

### The map of the sphere

The gauge evolves the unit vector `n(u, x̂)` to the point `x`, three real functions of spin 0, as
SpECTRE does (`GaugeUpdateTimeDerivatives`). `ð`, `K` and the dyad `q̂` without a mark are those
of the cone's grid from here on, and with `m_i = q_A ∂^A n_i` the [dyad
vector](#the-derivatives-of-the-metric) at `x`, M(31) and M(32) are

    a = q̂^Â ∂_Â x^A q_A = m_i ðn^i,     b = q̂̄^Â ∂_Â x^A q_A = m_i ð̄n^i,     ω = ½ √(|b|² − |a|²)

- **`a` and `b` are not fields of one sphere:** besides their weights 2 and 0 under `q̂` they
  turn with the dyad at `x`. They are only used in products with a field interpolated to `x`, in
  which that phase cancels, and are never transformed.
- **`n` is brought to length one** before it is used; the evolved one keeps its length to the
  truncation, and its rate has that length as a factor ([why](#what-was-measured-of-the-waveform)).
- **It moves by** `∂_u n^i = Re(V ð̄n^i)`, `V = V^Â q̂_Â` the vector that generates the map,
  `∂_u x^A = +V^Â ∂_Â x^A`. M23(12) prints a minus.

### The interpolation on the sphere

The worldtube's fields are needed at the points `x(x̂)`. `interpolate_modes` sums their modes
there in the dyad of `(θ, φ)` at `x`, by the recurrence in `l`

    cosθ ₛYₗₘ = α_{l+1} ₛY_{l+1,m} − s m/(l(l+1)) ₛYₗₘ + α_l ₛY_{l−1,m},
    α_l = √((l² − m²)(l² − s²)/(4l² − 1))/l

which was checked, not looked up: against `sYlm` it holds to `10⁻¹²` at `ℓ_max = 14` for
`s = −2 … 2`, at and near the poles too. It starts from `ₛY` at `l = max(|m|, |s|)`, a power of
`cos(θ/2)` and `sin(θ/2)` whose factor is taken from `sYlm`. It runs on all threads, and its
result does not depend on their number.

### The worldtube's data in the new angles

`f(x)` is the worldtube's field at the point `x`, `w = ðω`, `p = K̂w − Ĵw̄`, and `T` and `T′` are

    T(J) = (b̄² J + a² J̄ + 2a b̄ K)/4ω²,     T′(X) = (b̄² X + a² X̄ + 2a b̄ Re(J̄X)/K)/4ω²

with the worldtube's `J` and `K` at `x`. Then, for `solve_βQU`,

    R̂ = ω R,     β̂ = β − ½ ln ω,     Ĵ = T(J)                                  M(30), (33a), (33b)
    𝒰 = (b̄U − aŪ)/2ω² − (e^{2β̂}/R̂ω) p                                         M(78)
    Q̂ = ½(b̄Q + aQ̄) + [(1 − 2r ∂_rβ) w + r∂_rĴ p̄ + r∂_rK̂ p]/ω,   r∂_rĴ = R T′(∂_rJ)

`𝒰` is `Û` and the vector `V`: **`V` is `𝒰` at scri⁺,** known after the first half of the
hierarchy and then taken off `U`. For `solve_WH`

    ∂_uω = ½ω Re ð̄V + Re(V w̄)                                                   M(34a)
    ∂_uR̂/R̂ = [∂_uR + Re(V ð̄R(x))]/R + ∂_uω/ω
    Ŵ = W + (ω − 1)/R̂ − 2[∂_uω + Re(Û w̄)]/ω + (e^{2β̂}/R̂ω²) [Re(Ĵ w̄²) − K̂|w|²]     M(33d)
    Ĥ = T′(H) + ½[V ð̄Ĵ + ð(V̄Ĵ) − Ĵ ð̄V] + K̂ ðV

- **All are derived** here from the metric's transformation, and agree with the papers' where
  these are not misprinted. The form of `Q̂` is `q̂^Â ∂_Â x^A Q_A`, which has no factor of `ω`,
  and the derivative of the second term of `𝒰`. `Ĥ` is `T′(H)` and the Lie derivative of `ĥ_AB`
  along `V`, less `Ĵ Re ð̄V` from `ω`.
- **`∂_rJ` and `∂_rβ` at the worldtube are the worldtube's own** **(proposed)**, not the cone's
  as in M(B2), M(B3) and SpECTRE. What the hierarchy takes then depends on the worldtube and the
  map alone.
- **`boundary_J` is `Ĵ = T(J)`** at `y = −1`, set after each step as
  [before](#j-at-the-worldtube).
- **The gauge's two functions share one interpolation** for the same worldtube and map, which the
  gauge keeps. It is a saving of time and no state.

**Against the null rays:** `cone_volume` on a surface whose points are called by other, moving
angles has all of these without this transformation, without `V` and without a field equation.
The largest differences, with `|Ĵ|` up to `0.2`:

| case | `ℓ_max` | `R̂` | `∂_uR̂` | `β̂` | `Q̂` | `𝒰 − V` | `Ĵ` | `Ŵ` | `Ĥ` |
|---|---|---|---|---|---|---|---|---|---|
| flat space, wavy surface | 12 | 5.3e-6 | 6.5e-6 | 9.8e-6 | 1.5e-4 | 2.5e-6 | 1.4e-6 | 3.5e-6 | 2.0e-6 |
|  | 16 | 7.8e-8 | 8.1e-8 | 1.7e-7 | 5.3e-6 | 5.8e-8 | 2.1e-8 | 9.1e-8 | 2.4e-8 |
|  | 20 | 6.8e-10 | 1.3e-9 | 4.7e-9 | 1.6e-7 | 7.5e-10 | 1.7e-10 | 2.2e-9 | 3.4e-10 |
|  | 24 | 7.4e-12 | 1.4e-11 | 1.1e-10 | 4.9e-9 | 1.4e-11 | 1.8e-12 | 5.2e-11 | 4.7e-12 |
| orbiting hole | 12 | 5.4e-8 | 1.1e-5 | 2.6e-6 | 7.3e-5 | 7.3e-8 | 8.3e-9 | 1.6e-6 | 9.4e-7 |
|  | 16 | 6.0e-10 | 1.5e-7 | 3.5e-8 | 1.3e-6 | 1.0e-9 | 8.2e-11 | 2.2e-8 | 1.2e-8 |
|  | 20 | 5.3e-12 | 1.8e-9 | 3.8e-10 | 1.8e-8 | 1.2e-11 | 7.9e-13 | 2.7e-10 | 1.4e-10 |
|  | 24 | 7.8e-14 | 5.5e-11 | 1.4e-11 | 2.6e-10 | 1.4e-12 | 7.8e-15 | 6.0e-12 | 2.7e-12 |

They fall to the rays' own accuracy, so that every term above is right, in both the first and the
second half.

### The filter and the map

- **`V` is filtered in the angles as a field of spin 1,** to the `ℓ` that `H` keeps, and nothing
  else of the gauge is **(proposed)**. Filtering the three `∂_u n^i` instead cuts the vector
  harmonics of the highest `ℓ` in half, since these have `ℓ ± 1` in `n^i`; `Ĵ` at the worldtube
  is then not the integral of `Ĥ`, and the evolution is unstable from a third of the step on: on
  the wavy surface, at `ℓ_max = 20`, the map folds over.
- **The radial filter leaves the values of `H` at both ends** in this gauge **(proposed)**
  (`filter_cone(…; keep_ends)`). `H` vanishes at scri⁺. With the filter of the worldtube's gauge
  `J` there drifts to `6·10⁻¹⁰` in `20 M` on the bouncing hole and `5·10⁻⁹` on the orbiting one,
  growing with `u`; with this one it stays at `4·10⁻¹⁵`.
- **The step limit** is that of the [worldtube's gauge](#what-was-measured-of-the-evolution) to a
  few hundredths of `R`:

| `ℓ_max` | `R = 15 M`, `n = 8` | 12 | 16 | `R = 100 M`, `n = 8` | 12 | 16 |
|---|---|---|---|---|---|---|
| 12 | 0.315 | 0.340 | 0.255 | 0.305 | 0.320 | 0.215 |
| 16 | 0.190 | 0.230 | 0.240 | 0.185 | 0.220 | 0.215 |
| 20 | 0.115 | 0.155 | 0.185 | 0.115 | 0.155 | 0.180 |
| 24 | 0.075 | 0.110 | 0.135 | 0.075 | 0.110 | 0.135 |

This is the largest stable `h/R`, linearised about a hole at rest, with the map's mode in the
matrix. That mode is neutral: nothing damps an error of the map.

### The first cone

- **The default is the cubic ansatz,** with `x̂ = x`, `ω = 1` and the inertial time `u`. It
  vanishes at scri⁺ and has no `(1 − y)²`, as M, Sec. V C, requires. So in the partially flat
  gauge it is an admissible `J`, which it is not in the worldtube's; it is still not the right
  one.
- **`flatten_scri(cone, J)`** takes a `J` in the worldtube's angles that does not vanish at scri⁺
  and finds the map for which `T(J)` does, by Newton's method: `Ĵ` changes by `ðV` to first
  order, so `V = −ð⁻¹Ĵ`, without `ℓ = 1`, which are the Möbius transformations.
  `PartiallyFlatGauge(directions)` starts from it. M23, Sec. II E, has an iteration of some `10³`
  steps for the same.
- **A `J` that is above `10⁻³` at scri⁺ is refused** in this gauge.

## The waveform at scri⁺

The code is `src/scri.jl` and `src/waveform.jl`. `f⁽ᵏ⁾` is the coefficient of `r̂⁻ᵏ`, from the
derivatives at `y = 1`: `f⁽¹⁾ = −2R ∂_yf`, `f⁽²⁾ = 2R² ∂_y²f`, `f⁽³⁾ = −(4/3) R³ ∂_y³f`, and
`∂_uJ⁽¹⁾ = −2(∂_uR ∂_yJ + R ∂_yH)`. All of this section is in the partially flat gauge, without
hats.

### The inertial time and the frame

    ∂_u ů = e^{2β⁽⁰⁾}     at fixed x̂,   ů = u on the first cone                  M23, App. B

It is evolved with `J`, one real number at each angle. The outputs are at fixed `(ů, x̂)`.

- **The frame is a Bondi frame,** fixed by the first cone: its cut of scri⁺ is `ů = u₀`, and the
  inertial angles are there the worldtube's. With `r ≈ R` at the worldtube `ů` is about
  `t − r + R`.
- **What is free is a BMS transformation,** which depends on the worldtube, on where the run
  starts and on the data on the first cone: a supertranslation, by which the first cut differs
  from a good one, a boost and a rotation. Nothing is fixed here; `PLAN.md`, step 9. The strain
  of a stationary hole is a constant and not zero, and its `Ψ₁` and `Ψ₀` are those of a hole that
  is elsewhere.

### The strain and the news

    h = J̄⁽¹⁾ + ð̄²ů                                                               M(40c), M23, App. B
    N = e^{−2β⁽⁰⁾} [∂_uJ̄⁽¹⁾ + ð̄² e^{2β⁽⁰⁾}] = ∂h/∂ů                               M(42)

`ð̄²` at fixed `u`. The second is the derivative of the first, term by term.

### The Weyl scalars

The tetrad is M(81), at scri⁺ in the inertial frame

    n = √2 ∂_ů,     l = ∂_r/√2,     m = −q/(√2 r) = (e_θ + i e_φ)/√2

| output | definition | weight | in the partially flat gauge |
|---|---|---|---|
| `strain` | `r (h₊ − i h×)` | −2 | above |
| `news` | `∂_ů h` | −2 | above |
| `psi4` | `r C(n, m̄, n, m̄)` | −2 | `−∂N/∂ů` |
| `psi3` | `r² C(l, n, m̄, n)` | −1 | `½ ðN` |
| `psi2` | `r³ C(l, m, m̄, n)` | 0 | `½ e^{−2β⁽⁰⁾} (W⁽²⁾ − Re ð̄U⁽²⁾) − ¼ (ð²J̄⁽¹⁾ + J⁽¹⁾N)` |
| `psi1` | `r⁴ C(l, n, l, m)` | 1 | `⅛ (−12 ðβ⁽²⁾ + J⁽¹⁾ ðJ̄⁽¹⁾ + 2Q⁽²⁾)` |
| `psi0` | `r⁵ C(l, m, l, m)` | 2 | `(3/2) (⅛ J̄⁽¹⁾ J⁽¹⁾² − J⁽³⁾)` |

    U⁽²⁾ = −½ e^{2β⁽⁰⁾} (ð̄J⁽¹⁾ + 2 ð̄β⁽⁰⁾ J⁽¹⁾),     β⁽²⁾ = −|J⁽¹⁾|²/16

- **They are M(93)** with `Q⁽¹⁾ = ð̄J⁽¹⁾`, M(73b), and `ð̄Ū⁽¹⁾ = ð̄²e^{2β⁽⁰⁾}`, M(75a), put in,
  which leaves two and three radial derivatives only where there is no other way, in `W⁽²⁾, Q⁽²⁾`
  and `J⁽³⁾`. M(93d) is `½ ðN` by `ðð̄η = ð̄ðη + 2η`, `η = ð̄β` of weight −1. **The `⅛` in `Ψ₀`
  is `¼` in M(93a),** a misprint ([below](#where-the-papers-disagree)).
- **These are in the tetrad of the cut `u = const`.** That of `ů = const` has `m + (X/2r) n` for
  `m`, `X = ðů` at fixed `u`, and the same `n`, whatever `β⁽⁰⁾`. With it

      Ψ₃ → Ψ₃ + ½X Ψ₄,     Ψ₂ → Ψ₂ + X Ψ₃ + ¼X² Ψ₄,
      Ψ₁ → Ψ₁ + (3/2)X Ψ₂ + ¾X² Ψ₃ + ⅛X³ Ψ₄,
      Ψ₀ → Ψ₀ + 2X Ψ₁ + (3/2)X² Ψ₂ + ½X³ Ψ₃ + (1/16)X⁴ Ψ₄

  the binomial coefficients of a null rotation about `n` by `X/2`. This is M(94) and M23, App. B,
  but for the `(3/2)X²`, which they print as `¾X²`, and as SpECTRE has it.

**The sizes:** `Ψ₀` has a third derivative at `y = 1` and a factor `R³`, `Ψ₁` and `Ψ₂` a second
one and `R²`. Rounding in them grows with the radial points, `Ψ₀`'s as `n⁶`, and with `reset =
:point` the step's error does [too](#the-reset-and-ψ₀).
Between 8 and 12 points are better for it than 16 or 20 where they hold the solution.

### Uniform inertial time

At each angle the values of the cones are interpolated to the times `u₀ + k δ`, by the polynomial
of degree 5 in `ů` through six cones, three on either side, or the first six at the start
**(proposed)**. `∂N/∂ů` is that polynomial's derivative. The rotation of the tetrad follows, then
the transform to modes, at the cone's `ℓ_max`, cut to the output's.

**A row waits** until three cones are after its time at every angle, so that the last three or so
steps of a run have none. What is written does then not depend on where a run was interrupted.

### The identities among the outputs

In vacuum, in any Bondi frame, with `h̄` the conjugate of the strain and `∂` that in the time:

    ∂h = N,     ∂N = −Ψ₄,     Ψ₃ = ½ ðN,
    ∂Ψ₂ = −½ ðΨ₃ + ¼ h̄ Ψ₄,     ∂Ψ₁ = −½ ðΨ₂ + ½ h̄ Ψ₃,     ∂Ψ₀ = −½ ðΨ₁ + ¾ h̄ Ψ₂,
    2i Im Ψ₂ = −¼ (ð²h − ð̄²h̄) − ¼ (h̄N − hN̄)

- **How they were found:** the linear terms from the formulas above on the linearised solution;
  the coefficients of `h̄` are the only ones for which the equations keep their form under
  `ů → ů + α(x̂)`, with `h̄ → h̄ + ð²α` and the rotation above. The last is the imaginary part of
  `Ψ₂`'s formula.
- **`bianchi_residuals(w)`** has all seven, with a sixth-order difference between the rows,
  products on a grid of twice the output's `ℓ_max`, and the size of the terms for comparison.
- **The first three hold by construction,** up to the interpolation in time, and so does the
  last. **The three `∂Ψ` do not:** they are the evolution and the constraints on the worldtube,
  and test the metric data too. On a worldtube that is a solution to first order only they are
  left at second order.
- **The waveform file has the modes to its `ℓ_max` only,** and what the products lack is in the
  residuals.

### The waveform file

    open_waveform(path; lmax, attributes, restart)     `push!(file, t, modes)`, `close(file)`
    read_waveform(path) -> ScriWaveform                `w.t`, `w[:strain]`, `w[:strain, 2, 2]`

HDF5, with a dataset for each output by the names of the table above.

- **A row** is the inertial time, then `Re, Im` of mode `(l, m)` at the 0-based columns
  `1 + 2(l² + l + m)` and the next, as in the [worldtube file](#the-worldtube-file) and in
  SpECTRE's.
- **The attributes** are `format`, `version` (1), `lmax`, `quantities`; the numbers
  `worldtube_radius`, `worldtube_center`, `cone_lmax`, `nradial`, `filter`, `stride`, `step`,
  `row_step`, `output_lmax`, `t0`; and as text the conventions:
  `signature, time, angles, frame, tetrad, harmonics, row` and one for each output.
- **With `restart = t`** the rows at `t` and after are cut, by exact comparison.
- **Six rows a chunk,** 9 kB a row at `ℓ_max = 8`: a run of `5000 M` with a row each `M/4` makes
  185 MB.

**(proposed)** throughout.

### What was measured of the waveform

In `scri_tests`, `riemann_tests` and `psi4_tests`, and the tables by `scripts/check_scri.jl`. "Largest" is over all rows and modes
to `ℓ = 8`.

**Moving coordinates make no news.** From the exact `J` on the first cone, which the null rays
give and `flatten_scri` brings to this gauge. All of the outputs but `Ψ₂`, `Ψ₁`, `Ψ₀` and a
constant strain are zero. On the wavy surface `|J|` is up to `0.43` and the strain `3.7`.

| case | `ℓ_max` | `n` | `h` | news | `Ψ₄` | `Ψ₃` |
|---|---|---|---|---|---|---|
| flat space, wavy surface, `0.7 … 6.7` | 8 | 12 | 0.125 | 8.4e-2 | 4.5e-2 | 3.5e-1 |
|  | 12 | 12 | 0.125 | 9.3e-4 | 2.6e-3 | 3.9e-3 |
|  | 16 | 12 | 0.125 | 3.9e-5 | 5.4e-5 | 1.6e-4 |
|  | 20 | 12 | 0.125 | 3.5e-6 | 2.0e-6 | 1.4e-5 |
|  | 24 | 12 | 0.125 | 2.6e-7 | 8.6e-8 | 1.1e-6 |
|  | 16 | 6 | 0.125 | 2.6e-5 | 5.2e-5 | 1.1e-4 |
|  | 16 | 8 | 0.125 | 3.1e-5 | 5.3e-5 | 1.3e-4 |
|  | 16 | 16 | 0.125 | 4.4e-5 | 5.5e-5 | 1.8e-4 |
|  | 16 | 12 | 0.0625 | 3.9e-5 | 5.4e-5 | 1.6e-4 |
|  | 16 | 12 | 0.25 | 3.9e-5 | 5.2e-5 | 1.6e-4 |
|  | 16 | 12 | 0.5 | 3.9e-5 | 3.0e-5 | 1.6e-4 |
| bouncing hole, `5 … 25` | 8 | 12 | 0.25 | 2.1e-4 | 1.2e-4 | 9.3e-4 |
|  | 12 | 12 | 0.25 | 8.5e-7 | 1.6e-6 | 3.1e-6 |
|  | 16 | 12 | 0.25 | 5.0e-9 | 1.0e-8 | 1.3e-8 |
|  | 20 | 12 | 0.25 | 5.0e-9 | 6.1e-9 | 8.7e-9 |
|  | 24 | 12 | 0.25 | 5.0e-9 | 6.1e-9 | 8.7e-9 |
|  | 16 | 6 | 0.25 | 3.6e-5 | 3.0e-5 | 7.6e-5 |
|  | 16 | 8 | 0.25 | 1.4e-7 | 1.9e-7 | 4.7e-7 |
|  | 16 | 16 | 0.25 | 5.0e-9 | 1.1e-8 | 1.3e-8 |
|  | 16 | 12 | 0.125 | 3.2e-9 | 1.2e-8 | 1.2e-8 |
|  | 16 | 12 | 0.5 | 7.9e-8 | 9.2e-8 | 1.4e-7 |
|  | 16 | 12 | 1.0 | 1.3e-6 | 1.4e-6 | 2.2e-6 |
| orbiting hole, `0 … 20` | 8 | 12 | 0.25 | 3.4e-6 | 1.2e-6 | 1.2e-5 |
|  | 12 | 12 | 0.25 | 3.2e-8 | 5.7e-9 | 5.3e-8 |
|  | 16 | 12 | 0.25 | 3.2e-8 | 5.7e-9 | 5.3e-8 |
|  | 20 | 12 | 0.25 | 3.2e-8 | 5.7e-9 | 5.3e-8 |
|  | 24 | 12 | 0.25 | 3.2e-8 | 5.7e-9 | 5.3e-8 |
|  | 16 | 6 | 0.25 | 3.5e-8 | 5.7e-9 | 4.8e-8 |
|  | 16 | 8 | 0.25 | 3.2e-8 | 5.7e-9 | 5.3e-8 |
|  | 16 | 16 | 0.25 | 3.2e-8 | 5.7e-9 | 5.3e-8 |
|  | 16 | 12 | 0.125 | 2.0e-9 | 3.5e-10 | 3.3e-9 |
|  | 16 | 12 | 0.5 | 4.9e-7 | 9.1e-8 | 8.5e-7 |
|  | 16 | 12 | 1.0 | 7.1e-6 | 1.4e-6 | 1.4e-5 |

- **The angular grid is what limits** in flat space, by a factor of 10 to 90 for four degrees;
  then the step, with 14 to 17 for a halving until the grid's error is met. The constant strain drifts by the step's error.
- **With all the modes the filter keeps,** to `ℓ_max − 2`, the news of the wavy surface is
  `2.4·10⁻², 3.9·10⁻³, 7.0·10⁻⁴, 1.2·10⁻⁴` at `ℓ_max = 8, 12, 16, 20`: the highest modes are the
  worst.
- **`Ψ₂` of the holes** is `−M`: `−√(4π)` in the `(0, 0)` mode, to `10⁻³` with the motion and to
  `10⁻¹⁰` at rest, where everything else is below `10⁻¹¹` but `Ψ₀`, `10⁻⁹`.
- **The gauge wave** has none of the others to `10⁻¹²`. The inertial time alone sees it.

**For long:** `R = 15 M`, `ℓ_max = 12`, `n = 10`, steps of `M/2`, the news and the change of the
strain:

| hole | `0 … 100 M` | `450 … 550 M` | `890 … 990 M` |
|---|---|---|---|
| bouncing | 9.7e-7, 6.5e-6 | 9.4e-7, 3.8e-5 | 9.2e-7, 7.1e-5 |
| orbiting | 8.2e-7, 5.2e-5 | 8.2e-7, 2.9e-4 | 8.2e-7, 5.2e-4 |
| rotating | 8.2e-7, 5.2e-5 | 8.2e-7, 2.9e-4 | 8.2e-7, 5.3e-4 |

- **The evolved vector is linear in itself:** `∂_u n = |n| Re(V ð̄ (n/|n|))`. Without `|n|`
  Runge–Kutta's error in a rotation depends on the latitude, and the news of the two holes in
  rotating coordinates grew to `1.4·10⁻⁵` and their strain's error to `7·10⁻³` in `1000 M`.

**The cubic ansatz** on the first cone where the exact `J` is another one, `ℓ_max = 16`,
`h = M/2`, `R = 15 M`: the largest news, which should be zero, after

| | 0 | 1 | 10 | 50 | 100 | 200 | 300 |
|---|---|---|---|---|---|---|---|
| displaced | 7.6e-3 | 7.6e-3 | 6.3e-3 | 1.1e-3 | 6.3e-5 | 1.7e-7 | 2.4e-9 |
| bouncing | 1.2e-2 | 1.2e-2 | 1.0e-2 | 1.8e-3 | 9.4e-5 | 2.4e-7 | 1.3e-8 |
| orbiting | 7.6e-3 | 7.6e-3 | 6.3e-3 | 1.1e-3 | 6.3e-5 | 9.6e-7 | 8.2e-7 |

- **It falls by `e` in some `18 M`, `1.2 R`,** as `J` does in the worldtube's gauge. The gauge
  does not remove the transient, only its largest part at scri⁺, `Ĵ⁽⁰⁾`.
- **The strain keeps a constant** of it, `0.2` to `0.35` here, an error of the BMS frame.

**The linearised solution,** `R = 5`, from its exact `J`, errors over the amplitude `a`.
"Regular" has `J⁽⁰⁾ = β = 0`, "general" the constants of Barkett et al. (2020), with neither,
which the map and the inertial time have to take out; its news is `0.14 a` against `1.30 a`.

| `a` | `h` | `ℓ_max`, `n` | regular: `N` | `h` | `Ψ₄` | general: `N` | `h` | `Ψ₄` |
|---|---|---|---|---|---|---|---|---|
| 1e-2 | 0.1 | 8, 8 | 5.7e-4 | 2.1e-3 | 6.2e-4 | 1.6e-1 | 7.3e-1 | 1.6e-1 |
| 1e-3 | 0.1 | 8, 8 | 5.7e-5 | 2.1e-4 | 6.2e-5 | 1.6e-2 | 7.3e-2 | 1.6e-2 |
| 1e-4 | 0.1 | 8, 8 | 5.7e-6 | 2.1e-5 | 6.2e-6 | 1.6e-3 | 7.3e-3 | 1.6e-3 |
| 1e-7 | 0.8 | 8, 8 | 1.7e-4 | 1.2e-3 | 9.1e-3 | 1.3e-3 | 1.1e-2 | 1.2e-3 |
| 1e-7 | 0.4 | 8, 8 | 1.1e-5 | 7.2e-5 | 1.8e-3 | 7.8e-5 | 6.9e-4 | 2.1e-4 |
| 1e-7 | 0.2 | 8, 8 | 7.5e-7 | 4.6e-6 | 6.8e-5 | 4.7e-6 | 4.3e-5 | 2.2e-5 |
| 1e-7 | 0.1 | 8, 8 | 6.0e-7 | 2.0e-6 | 9.2e-6 | 2.3e-6 | 1.2e-5 | 2.1e-5 |
| 1e-7 | 0.1 | 8, 5 | 2.2e-2 | 4.6e-2 | 2.0e-2 | 2.5e-3 | 5.1e-3 | 2.2e-3 |
| 1e-7 | 0.1 | 8, 6 | 6.3e-7 | 2.0e-6 | 9.2e-6 | 2.3e-6 | 1.2e-5 | 2.1e-5 |
| 1e-7 | 0.1 | 4, 6 | 1.2 | 1.5 | 1.2 | 17 | 57 | 7.9 |
| 1e-7 | 0.1 | 6, 6 | 2.3e-7 | 5.2e-7 | 7.0e-6 | 2.7e-6 | 1.6e-5 | 5.0e-6 |

The first three rows are the second order in `a`, which the solution leaves (`0.057 a²` and
`16 a²` in the news), the next the step's fourth order.

**The Teukolsky wave** of width 1, its `(2, 0)` mode against `¾ √(32π/15) F⁗(ů − R)` and its
derivatives, over their largest values, and the largest other mode of the strain:

| `R` | `a` | `n` | `h` | strain | news | `Ψ₄` | others |
|---|---|---|---|---|---|---|---|
| 10 | 1e-1 | 8 | 0.05 | 3.5e-4 | 2.8e-4 | 5.3e-4 | 2.4e-4 |
| 10 | 1e-2 | 8 | 0.05 | 3.5e-5 | 2.8e-5 | 5.6e-5 | 2.4e-5 |
| 10 | 1e-4 | 8 | 0.05 | 3.8e-7 | 2.8e-7 | 5.5e-6 | 2.4e-7 |
| 20 | 1e-1 | 8 | 0.05 | 9.1e-5 | 6.9e-5 | 1.3e-4 | 6.5e-5 |
| 20 | 1e-2 | 8 | 0.05 | 9.3e-6 | 6.8e-6 | 1.6e-5 | 6.6e-6 |
| 40 | 1e-1 | 8 | 0.05 | 2.3e-5 | 1.7e-5 | 3.6e-5 | 1.7e-5 |
| 20 | 1e-4 | 8 | 0.2 | 4.3e-6 | 7.4e-8 | 4.9e-3 | 6.5e-8 |
| 20 | 1e-4 | 8 | 0.1 | 2.9e-7 | 6.6e-8 | 1.7e-4 | 6.8e-8 |
| 20 | 1e-4 | 8 | 0.05 | 1.1e-7 | 6.8e-8 | 5.3e-6 | 6.6e-8 |
| 20 | 1e-4 | 8 | 0.025 | 9.4e-8 | 6.8e-8 | 2.5e-7 | 6.8e-8 |
| 20 | 1e-4 | 16 | 0.05 | 1.1e-7 | 6.8e-8 | 5.3e-6 | 6.6e-8 |

- **What the wave leaves is `0.035 a/R²`** (`R` in widths) of its peak in the strain, its own
  second order.
- **`Ψ₄` has another derivative in time** by the polynomial of degree 5, and needs a step half as
  long.
- **From the cubic ansatz** before the pulse there is no transient, for the first cone is flat.
  Started on the maximum of the pulse, `R = 10`: the news is off by `1.1·10⁻²` of the strain's
  peak at first and `8.0, 4.4, 2.2, 1.0, 0.44·10⁻³` after `1 … 5 R`, by `e` in `1.25 R`; at
  `R = 20` `2.7·10⁻³`, falling at the same rate over `R`. The strain keeps `0.32` and `0.16` of
  its peak, a constant.

**`Ψ₄` at finite radius** against it, on the same wave: `R Ψ₄(t)` of [the
provider](#ψ₄-at-finite-radius) at `t = R + (ů − R_wt)`, `R_wt` the worldtube's radius, both
clocks being `t − r`, is off by `3.0, 1.5, 0.75 %` at `R = 20, 40, 80`.

**The Weyl scalars against the Riemann tensor** of SpacetimeMetrics at `r = 500` and `1000`,
extrapolated in `1/r`, contracted with the definitions of the table in the flat tetrad, which is
right to first order in the curvature:

| | `Ψ₀` | `Ψ₁` | `Ψ₂` | `Ψ₃` | `Ψ₄` |
|---|---|---|---|---|---|
| hole of `M = 10⁻⁴`, `v = 0.27`, displaced by 1.2: size over `M` | 46 | 11 | 1.9 | 0 | 0 |
| difference | 0.16 | 2.7e-3 | 1.9e-4 | 1.3e-4 | 1.1e-5 |
| Teukolsky wave, `a = 10⁻⁴`: size over `a` | 0.063 | 0.14 | 0.39 | 1.2 | 0.28 |
| difference | 3.9e-4 | 4.9e-6 | 6.8e-7 | 7.2e-7 | 2.8e-5 |

This is the only check of `Ψ₁` and `Ψ₀` against an exact value that is not zero, and it is
linear. The wave's difference in `Ψ₀` is the reference's rounding at `r = 1000`: against `r = 62.5` and
`125` it is `2.7·10⁻⁵`, at steps of `0.05` as at `0.0125`. With `reset = :point` it was the step's,
`1.1·10⁻³`.

**The nonlinear terms** have three checks:

- **A strong wave on a flat worldtube,** `J = a Y (1 − y)(…)` on the first cone with `|J⁽¹⁾|`
  about 2, which is a solution until what it sends back reaches the worldtube. The largest
  residuals of the identities, `ℓ_max = 12`, `h = 0.025`:

  | `n` | 12 | 16 | 20 | 24 | the terms |
  |---|---|---|---|---|---|
  | `∂Ψ₂` | 1.8e-2 | 1.0e-3 | 1.2e-5 | 6.0e-7 | 5.0e-2 |
  | `∂Ψ₁` | 1.2e-1 | 1.2e-2 | 3.6e-4 | 1.2e-5 | 11 |
  | `∂Ψ₀` | 160 | 24 | 0.68 | 3.7e-2 | 280 |
  | the others | | | | < 6e-10 | 2e-2 … 7 |

- **`Ψ₀ = 0` in flat space** on the wavy surface, `|J⁽¹⁾| = 2.2`: on the first cone it is
  `1.1·10⁻⁴, 2.0·10⁻⁶, 6.9·10⁻⁸, 2.9·10⁻⁸` at `ℓ_max = 12, 16, 20, 24`, and with the printed `¼`
  it is `1.9`.
- **A single hole is of type D** in every frame, `Ψ₀Ψ₂ = ⅔Ψ₁²`: on the orbiting hole that holds
  to `2.9·10⁻⁵` and `1.2·10⁻⁵` at steps of `1/2` and `1/4` with 8 points, where the printed `¾X²`
  would leave `4.6·10⁻²`. (With `reset = :point`, `2.2·10⁻³` and `7.4·10⁻⁵`.)

**The cost** of a step and of a step with its row, at four threads on the same machine under
load:

| `ℓ_max` | `n = 12` | `n = 16` | `n = 20` |
|---|---|---|---|
| 16 | 37, 52 ms | 51, 68 ms | 59, 71 ms |
| 20 | 69, 91 ms | 90, 114 ms | 109, 125 ms |
| 24 | 82, 117 ms | 100, 131 ms | 122, 149 ms |

A run of `5000 M` with steps of `M/4` at `ℓ_max = 20` and 12 points takes half an hour (an
estimate).

## How to extract a waveform

From a worldtube file `R0100.h5` of [`open_worldtube`](#the-worldtube-file):

```bash
julia --project=. scripts/extract_waveform.jl R0100.h5 waveform_R0100.h5
```

or `extract_waveform("R0100.h5", "waveform_R0100.h5")`, and then

```julia
w = read_waveform("waveform_R0100.h5")
w.t, w[:strain, 2, 2]                   # inertial time and r (h₊ − i h×)
bianchi_residuals(w)
```

| option | default | |
|---|---|---|
| `lmax` | the file's | the cones' `ℓ_max`; not below the file's |
| `nradial` | 12 | the radial points |
| `output_lmax` | 8 | the modes written |
| `stride` | 1 | a step is `2 stride` samples of the worldtube |
| `cadence` | a step | the inertial time between rows |
| `filter` | `ConeFilter(lmax − 2)` | [the filter](#the-filter) |
| `reset` | `:linear`, or the checkpoint's | [how `J` at the worldtube is set](#the-reset-and-ψ₀) |
| `until` | the file's end | the last worldtube time |
| `checkpoint`, `checkpoint_steps` | `<output>.checkpoint`, 200 | |

**(proposed)** all of them.

- **To follow a run that is going on,** give the same command again later: it goes on from the
  checkpoint with the new samples, and the result is that of one run, to the bit. Other options
  than the first time's are refused. The rows after the last checkpoint are cut and made again.
- **To start again** delete the output and the checkpoint.
- **The checkpoint** is the [evolution's](#the-checkpoint) with a group `scri`: the cones whose
  values later rows need, and the number of the next row.
- **Leave out the beginning.** The first cone's data are wrong, and their transient decays by `e`
  in about `1.2 R`: `500 M` are four of these at `R = 100 M`.
- **Do not compare a strain** with another code's without fixing the BMS frame; the news and `Ψ₄`
  have the constants of the supertranslation gone, but not the times.

## The analytic worldtubes

`test/helpers/bondi_solutions.jl`: vacuum metrics, each a SpacetimeMetrics `AbstractMetric` and
so a provider through `analytic_provider`. They are test helpers, not part of the package, like
the Teukolsky wave, and scripts can load them from there **(proposed)**. `bondi_exact(m, u, r, n)`
is the closed form of `β, Q, U, W, J, ∂rU, ∂rJ, Hr`, where there is one.

| metric | closed form |
|---|---|
| `LinearizedBondi(; amplitude, ν, m2, m3, B2, …)` | at any `(u, r)`, and `news_exact(m, u, n)` |
| `rotating(m = KerrSchild(1); ω)` | at any `(u, r)`, for a hole without spin |
| `gauge_wave(; mass = 0, amplitude, w, …)` | on the worldtube, `r = R` |
| `bouncing(m = KerrSchild(1); amplitude = 2, period = 40)` | none |
| `TeukolskyWave(; amplitude, width)` | none; `J̄` is its strain to first order |

**All are vacuum solutions, checked** at a point by SpacetimeMetrics' Ricci tensor: the moving
ones to `10⁻¹⁵`, and the linearised one with a Ricci tensor of second order in the amplitude,
for each of its six constants alone.

**The linearised solution** (Bishop 2005) is one mode with `ℓ = 2` and one with `ℓ = 3`:

    J = Re(J_ℓ(r) e^{iνu}) ð²Z,  U = Re(U_ℓ e^{iνu}) ðZ,  β = Re(B_ℓ e^{iνu}) Z,  W = Re(W_ℓ e^{iνu}) Z

with the real harmonics `Z_ℓm = √2 Re Yₗₘ` for `m > 0`, `√2 Im Y_ℓ|m|` for `m < 0`, B(137);
`ðZ = √(ℓ(ℓ+1)) ₁Z` and `ð²Z = √((ℓ+2)!/(ℓ−2)!) ₂Z` make it B(136). The radial functions are
B(139) and B(140), **with three coefficients of `W₃` corrected**, in powers of `iν`, `C = C_b`:

    J₂ = (24B + 3iν C_a + (iν)³C)/36 + C_a/4r − C/12r³
    U₂ = −(24iν B + 3(iν)²C_a + (iν)⁴C)/36 + 2B/r + C_a/2r² + iν C/3r³ + C/4r⁴
    W₂ = (24iν B + 3(iν)²C_a + (iν)⁴C)/6 + (3iν C_a − 6B + (iν)³C)/3r
         + (iν)²C/r² + iν C/r³ + C/2r⁴
    J₃ = (60B + 3iν C_a + (iν)⁴C)/180 + C_a/10r − iν C/6r³ − C/4r⁴
    U₃ = −(60iν B + 3(iν)²C_a + (iν)⁵C)/180 + 2B/r + C_a/2r² + 2(iν)²C/3r³ + 5iν C/4r⁴ + C/r⁵
    W₃ = (60iν B + 3(iν)²C_a + (iν)⁵C)/15 + (3iν C_a − 6B + (iν)⁴C)/3r
         + 2(iν)³C/r² + 4(iν)²C/r³ + 5iν C/r⁴ + 3C/r⁵

The metric is that of the Bondi–Sachs form with these, `h_AB = K q_AB + (its trace-free part)` and
`t = u + r`, exactly or, with `truncated = true`, to first order in the amplitude. The first has
`R = r` on a centred sphere and gives its variables back to rounding, which tests the
transformation; the second tests the order in the amplitude.

**Its news,** `N = ∂_u h`, `h = h₊ − i h×`, of weight `−2`, in the inertial frame:

    N = Σ_ℓ Re[(iν J_ℓ⁽¹⁾ − ½ℓ(ℓ+1) J_ℓ⁽⁰⁾ + 2B_ℓ) e^{iνu}] ð̄²Z

    ℓ = 2: Re[iν³ C e^{iνu}] ð̄²Z/12,     ℓ = 3: −Re[ν⁴ C e^{iνu}] ð̄²Z/30

`J⁽⁰⁾` and `J⁽¹⁾` the coefficients of `1` and `1/r`. It is twice the conjugate of B(138), with
the sign of its first term corrected. The factor of two is the normalisation of M(42), and
SpECTRE's. `B` and `C_a` drop out, and with `J⁽⁰⁾ = B = 0` it is `∂_u J̄⁽¹⁾`; both are tested.
`J⁽⁰⁾` vanishes for `C_2b = 3C_2a/ν²` and `C_3b = −3i C_3a/ν³`, as SpECTRE has them.

**The moving metrics** are `g_ab(x) = ∂_a X^μ ∂_b X^ν g_μν(X(x))`:

- **bouncing,** B(148): `X = x + a sin⁴(2πt/b)`; the hole is at `x = −a sin⁴(2πt/b)`.
- **rotating:** `Φ = φ + ωt`. In closed form `U = iω sin θ` (`U^φ = −ω`), `W = −2M/r²`, and the
  rest zero. The base is the Kerr-Schild hole, where B(147) has Eddington–Finkelstein's.
- **gauge wave,** B(149), B(150): `T = t + F(t − r)/r` with `F` a sine-Gaussian. On the
  worldtube, with `E = 1 + F′(u − R)/R`: `β = ½ ln E`, `W = ((1 − 2M/R) E − 1)/R`, the rest
  zero. The defaults of `F` are the paper's; `mass = 0` is Minkowski. It is singular at `r = 0`.

The closed forms come back from the transformation, through the modes, to `6·10⁻¹⁴` or better.

## SpECTRE's CCE as a reference

SpECTRE's standalone `CharacteristicExtract` can take this package's worldtubes and
return a waveform, before the package's own characteristic code exists and as a check
of it afterwards. It has run on them, and agrees ([What SpECTRE
returned](#what-spectre-returned)).

Everything here about SpECTRE is from its source, `sxs-collaboration/spectre` at
`c05896b` (`develop`, 2026-12-18), read on 2026-12-30. The files that decide are the
same in release v2026.11.17, except `Dat.cpp`, `Cce.cpp` and `File.cpp` in `IO/H5`, whose
differences do not touch what is below: the release also knows an optional `header.hdr`. Paths are relative to `src/` unless they begin with
another directory; `Cce/` is `Evolution/Systems/Cce/`.

### SpECTRE's worldtube file

`PreprocessCceWorldtube` turns metric data into the Bondi–Sachs modes that
`CharacteristicExtract` reads. Of its inputs the package writes **`MetricNodal`**, real
values at points, which needs no agreement about harmonics
(`Cce/WorldtubeBufferUpdater.cpp`, `MetricWorldtubeH5BufferUpdater<DataVector>`).

- **30 datasets** at the root of the file, `update_radial_formulation`:

  | datasets | quantity | ours |
  |---|---|---|
  | `gxx.dat, gxy.dat, gxz.dat, gyy.dat, gyz.dat, gzz.dat` | `g_ij = γ_ij` | `g_xx …` |
  | `Shiftx.dat, Shifty.dat, Shiftz.dat` | `β^i`, **index up** | `shift_x …` |
  | `Lapse.dat` | `α` | `lapse` |
  | `Dr` in front of each | the derivative along the radius | `dr_…` |
  | `Dt` in front of each | the derivative in time | `dt_…` |

- **The shift's index** is up by the type, `tnsr::I`, and by its use in
  `gr::spacetime_metric`.
- **`Dr` is `n^i ∂_i` at fixed Cartesian `t`,** `n` the coordinate unit vector from the
  centre: `cartesian_to_spherical_coordinates_and_jacobians` in `Cce/BoundaryData.cpp`
  has `∂_i = n_i Dr + …`. The angular parts of `∂_i` SpECTRE takes itself, with its `ð`
  and `1/R`, so `R` has to be the coordinate radius.
- **`Dt` is `∂_t` at fixed Cartesian coordinates.** Both are this package's `∂_r` and
  `∂_t`, and nothing is converted.
- **The points:** `θ_i = acos(−x_i)`, `x_i` the `ℓ_max + 1` Gauss–Legendre nodes ascending,
  so from the north pole on, and `φ_j = 2π j/(2ℓ_max + 1)`, `j = 0 … 2ℓ_max`
  (`sharp_make_gauss_geom_info` in `external/libsharp/libsharp/sharp_geomhelpers.c`,
  called with `φ_0 = 0` in
  `NumericalAlgorithms/SpinWeightedSphericalHarmonics/SwshCollocation.cpp`). The sphere's
  centre does not enter.
- **A row** is `t`, then `(ℓ_max + 1)(2ℓ_max + 1)` values, **`φ` varying fastest**: point
  `(θ_i, φ_j)` is at the 0-based column `1 + i (2ℓ_max + 1) + j`.
- **`ℓ_max` is taken from the number of columns** of `Lapse.dat`,
  `(√(9 + 8 (N − 1)) − 3)/4` with `N` columns besides the time
  (`set_time_buffer_and_lmax`). It is exact for every admitted `ℓ_max`.
- **The times** have to increase strictly.
- **The attribute `Legend`** of every dataset is a one-dimensional array of strings, one
  for each column, of variable length, null-terminated and **ASCII**. UTF-8, HDF5.jl's
  default, is an error (`IO/H5/Helpers.cpp`, `read_rank1_attribute<std::string>`). Its
  length is taken for the number of columns (`IO/H5/Dat.cpp`); the strings are not read.
- **No version marker is needed.** `Dat.cpp` reads an attribute `version.ver` if there is
  one, and `/VersionHist` matters only to `FixSpecNormalization`, for old SpEC data. The
  writer makes neither.
- **The file's name** has to have `.h5` at the end and nowhere else (`IO/H5/File.cpp`).
  The radius is the number between the last `R` and the last `.` of the name, by
  `std::stod` (`Cce/ExtractionRadius.cpp`), unless the input file gives it. So `…R0100.h5`
  is 100, and `…R0062.5.h5` is 62.5.
- **`ℓ_max` from 4 to 32** is what the tutorial's routine for the points supports. The code
  itself goes to 200 (`SwshSettings.hpp`).

**The tutorial has the order of a row the other way round,** `θ` fastest, with legends
`Phi_0_Theta_0, Phi_0_Theta_1, …` (reported as sxs-collaboration/spectre#7742). The source is
followed, for three reasons that agree:

- `CollocationMetadata::theta` and `phi` in `SwshCollocation.cpp` take the index of `θ` from
  `offset / (2ℓ_max + 1)` and that of `φ` from the remainder;
- `update_buffer` copies a row's columns as they are, and nothing up to
  `create_bondi_boundary_data` transposes them;
- `WriteCceWorldtubeCoordsToFile` transposes SPHEREPACK's order, which has `θ` fastest, for
  `AngularOrdering::Cce`, "points on a sphere ordered by Libsharp"
  (`NumericalAlgorithms/Strahlkorper/IO/StrahlkorperCoordsToTextFile.cpp`).

A file in the wrong order is read without an error. `scripts/check_spectre_points.jl`
settles it against SpECTRE's executable.

**SpECTRE does not dealias a nodal file.** `metric_nodal_to_bondi_modal` in
`Executables/PreprocessCceWorldtube/PreprocessCceWorldtube.cpp` works at the file's own
`ℓ_max`; the option `LMaxFactor` is for modes only. A file with a larger `ℓ_max` than the
fields need is the remedy. (That option is also read from `BufferDepth`: the tag
`ReduceCceTags::LMaxFactor` names the wrong option, so that the factor is 2 whatever the input
file says. It matters to `MetricModal` only. Reported as sxs-collaboration/spectre#7740.)

### The writer

    open_spectre(path, sphere; lmax)       a new file; `push!(file, modes)`, `close(file)`
    write_spectre(path, series; lmax)      a whole `WorldtubeSeries`
    write_spectre(path, worldtube; lmax)   a worldtube file of this package, in pieces
    spectre_points(sphere; lmax)           the points, in the order of a row
    spectre_filename(prefix, radius)       `<prefix>CceRXXXX.h5`

The values are the sums over the package's modes, `f = Re Σ f_lm Yₗₘ`, at SpECTRE's points,
by `mode_matrix(s, lmax, θ, φ)`, a precomputed matrix of `sYlm`. The quantities are real; the
imaginary part of the sum is rounding and dropped. The nodes are found by Newton's iteration,
without a new dependency.

- **`lmax` is the sphere's by default** and may be any from 4 to 32 **(proposed)**. A
  smaller one than the sphere's is allowed and aliases in SpECTRE.
- **There is no restart** **(proposed)**. The package's own file is the record, and the one
  for SpECTRE is made again from it.
- **A name from which SpECTRE would read another radius** than the sphere's is refused
  **(proposed)**. A name without a radius is allowed; SpECTRE then needs `ExtractionRadius`.
- **The legend** names the columns `Phi_j_Theta_i` in their true order **(proposed)**.

Measured (`spectre_tests`):

- The nodes in `θ` are those of SpECTRE's table (`tests/Unit/NumericalAlgorithms/
  SphericalHarmonics/Test_Spherepack.cpp`) to `8.9·10⁻¹⁶` for all `ℓ_max = 4 … 32`; the suite
  has the first two. The weights integrate every monomial they have to, to `10⁻¹⁴`.
- `mode_matrix` agrees with `evaluate` on the package's grid at `ℓ_max = 12` to `4.3·10⁻¹⁵` of
  the field, for `s = −2 … 2`.
- Minkowski comes out to `10⁻¹⁴`.
- All 30 datasets against the analytic provider at SpECTRE's points, for a hole of spin `0.5`,
  boosted, on a sphere of `20 M` whose centre is `1.1 M` off, the file at `ℓ_max = 10`:

  | sphere's `ℓ_max` | 4 | 8 | 12 | 16 | 20 | 24 |
  |---|---|---|---|---|---|---|
  | largest error | 7.7e-4 | 2.9e-6 | 7.6e-9 | 2.3e-11 | 8.3e-14 | 5.1e-15 |

- The cost of a `push!`, and a row in the file (an M-series laptop):

  | sphere's `ℓ_max` | 8 | 16 | 20 | 24 | 20 |
  |---|---|---|---|---|---|
  | file's `ℓ_max` | 8 | 16 | 20 | 24 | 32 |
  | `push!` | 0.8 ms | 0.9 ms | 1.4 ms | 1.5 ms | 2.4 ms |
  | a row | 37 kB | 135 kB | 207 kB | 294 kB | 515 kB |

### The reference run

`scripts/` takes the Teukolsky wave through SpECTRE. SpECTRE's part ran on Symmetry on
2026-12-30 ([What SpECTRE returned](#what-spectre-returned)); its executables are for Linux.

1. `write_teukolsky_worldtube.jl DIR` writes the worldtubes at `R = 50` and `100`, in this
   package's format and in SpECTRE's.
2. `spectre/run_spectre_cce.sh`, a SLURM job or a plain script, runs for each radius
   `WriteCceWorldtubeCoordsToFile`, `PreprocessCceWorldtube` and `CharacteristicExtract`, with
   the two YAML files next to it. These are SpECTRE's examples, and a comment has the reason
   for each value changed.
3. `check_spectre_points.jl` compares the points with SpECTRE's, in order.
4. `compare_strain.jl` prints the largest error of the strain's `(2, 0)` mode over its peak,
   for each radius: the number `PLAN.md` asks for.

**The wave** has amplitude `10⁻³` and width `λ = 4` **(proposed)**. It solves the equations to
first order only, and its fields at the worldtube are about `aλ/R`, `4·10⁻⁵` to `8·10⁻⁵`, so
that the second order is about that small a part of the first (an estimate). SpECTRE's
largest step in the example, `0.1`, is a fortieth of the width. The Cartesian components have
`ℓ ≤ 4`, so the sphere's `ℓ_max = 8` is exact, and the file has `ℓ_max = 12` for the products
SpECTRE forms.

**The times** are `R − 32 … R + 32` in steps of `1/8`, 513 rows: eight widths before and after
the pulse passes. The worldtube is flat on the first cone, so that this run should have no
transient from the data there; the comparison leaves out the first `8` all the same. The
files are 29 MB and 41 MB a radius, written in 15 s, start included.

**The analytic strain** is, to first order,

    r (h₊ − i h×) → ¾ sin²θ F⁗(u),     h₂₀(u) = ¾ √(32π/15) F⁗(u),     u = t − r,

with the helper's `F(x) = (aλ⁵/24)(x/λ) e^{−x²/λ²}`; its peak is `5.29·10⁻³`. **The helper's
wave is regular at the origin:** it is the outgoing wave of `F` and the ingoing one of `−F`. The
ingoing half has passed the worldtubes at `t = −R`, long before the first row, so only the
outgoing one is in the data. SpECTRE's own `TeukolskyWave` is outgoing only and has
`F(u) = a e^{−u²/k²}`, another profile: its analytic output is not this wave's.

**What the comparison assumes of SpECTRE's output:**

| assumption | status |
|---|---|
| the dataset is `/SpectreRXXXX.cce/Strain`, `XXXX` the rounded radius (`Cce/Actions/ScriObserveInterpolated.hpp`) | verified from source |
| the columns are `time`, then `Real Y_l,m`, `Imag Y_l,m`, `m` fastest from `−l` (`IO/H5/Cce.cpp`); they are found by these names | verified from source |
| the strain is `conj(J⁽¹⁾) + ð̄ð̄u⁽⁰⁾`, of spin `−2`, `J⁽¹⁾` the `1/r` coefficient (`Cce/ScriPlusValues.cpp`), so `h₊ − i h×` times `r` as here | verified from source |
| no further factor: SpECTRE's `TeukolskyWave` has the news `¾ sin²θ F⁗′(t − R)` (`Cce/AnalyticSolutions/TeukolskyWave.cpp`), the derivative of the strain above | verified from source |
| the harmonics are this package's | checked in step 0 against the paper's definition, not against the code |
| `time` is the inertial retarded time, which starts at the worldtube's `t` on the first cone and there everywhere (`Cce/Actions/InitializeFirstHypersurface.hpp`), so `u = time − R` | verified from source |
| later the inertial time runs as `∫e^{2β}`, and differs from `t` by first order in `a` only, which changes the strain at second order | unverified, an estimate |
| a constant supertranslation is at most a constant in the strain; the comparison prints the error with and without a constant | unverified |

**How far the scripts were run.** The first in full. The shell script with stubs in the place of
SpECTRE's three programs, which only check that their inputs are there: its checks, the
directories, the substituted YAML files and the order of the calls work. The two YAML files
parse as YAML; SpECTRE has not parsed them. The last two scripts on files made here in SpECTRE's
layout, which the test suite does too: a strain that is wrong by a known factor gives that
number, and points with `θ` first are found out.

### How SpECTRE forms the Bondi–Sachs data

[This package's](#the-bondisachs-data-on-the-worldtube) follows the same equations. `create_bondi_boundary_data` in `Cce/BoundaryData.cpp`,
the overload for nodal `DataVector`s, calls in this order; `Cce/BoundaryData.hpp` documents each
with the equation of Barkett et al. (2020), and the third column is that documentation's:

| function | gives | Barkett et al. (2020) |
|---|---|---|
| `trigonometric_functions_on_swsh_collocation`, `cartesian_to_spherical_coordinates_and_jacobians` | the Jacobians, with factors of `sin θ` taken out | |
| `deriv_cartesian_metric_lapse_shift_from_nodes` | `∂_i` of `γ`, `β`, `α` from `Dr` and `ð` | |
| `gh::phi`, `gr::time_derivative_of_spacetime_metric`, `gr::spacetime_metric` | `∂_i g_ab`, `∂_t g_ab`, `g_ab` | |
| `worldtube_normal_and_derivatives` | `s^i`, `∂_t s^i` | (20), (23) |
| `null_vector_l_and_derivatives` | `l^μ`, `∂_u l^μ` | (22), (25) |
| `null_metric_and_derivative` | `g` and `∂_u g` in `(u, λ, x^A)` | (31) |
| `dlambda_null_metric_and_inverse` | `∂_λ` of `g` and its inverse | (31), (32) |
| `bondi_r`, `d_bondi_r` | the Bondi radius and its derivatives | (35) |
| `dyads` | `q_A, q^A`, the dyad of this package | |
| `beta_worldtube_data` | `β` | (51) |
| `bondi_u_worldtube_data` | `U` | (54) |
| `bondi_w_worldtube_data` | `W` | (55) |
| `bondi_j_worldtube_data`, `dr_bondi_j` | `J`, `∂_r J` | (45), (47) |
| `d2lambda_bondi_r` | `∂_λ² r`, by an Einstein equation | (52), (53) |
| `bondi_q_worldtube_data` | `Q`, `∂_r U` | (56), (57) |
| `bondi_h_worldtube_data` | `H = ∂_u J` at fixed `y`, as here | (48) |
| `du_j_worldtube_data` | `∂_u J` at fixed `r` | (50) |

`BondiCceRXXXX.h5`, which `PreprocessCceWorldtube` writes, has the result as modes: `Beta, DrJ,
DuR, H, J, Q, R, U, W`, each with `.dat`. For a field of spin 0 it has `m ≥ 0` only and no
imaginary part of `m = 0` (`Cce/WorldtubeModeRecorder.cpp`). Its columns
are named `Time`, `Re(l,m)` and `Im(l,m)`. `scripts/compare_bondi.jl` compares it with this
package's data, before any evolution.

### SpECTRE's waveform

`scripts/compare_spectre.jl REDUCTION.h5 WAVEFORM.h5 RADIUS [SKIP]` compares, mode by mode, the
`CharacteristicExtractReduction.h5` of `CharacteristicExtract` with a waveform file of this
package for the same worldtube, all seven outputs. It has run on SpECTRE's files, which have
the layout assumed ([What SpECTRE returned](#what-spectre-returned)). What it assumes, read at
`c05896b`:

| assumption | status |
|---|---|
| the datasets are `Strain, News, Psi4, …, Psi0` in `/SpectreRXXXX.cce` (`Actions/ScriObserveInterpolated.hpp`, `ScriOutput`) | verified from source |
| the columns, found by their names, and the harmonics | as for [the strain](#the-reference-run) |
| `time` is the inertial time, which starts at the worldtube's `t`; the angles start as the worldtube's | verified from source (`InitializeGauge`, `InitializeFirstHypersurface`) |
| the first cone is the cubic ansatz here and `InverseCubic` there, so that both are in one Bondi frame; another choice there is not comparable | verified from source |
| the strain and the news are the formulas [above](#the-strain-and-the-news), factor 1 (`ScriPlusValues.cpp`) | verified from source |
| `Psi4 = −∂N/∂ů`, the derivative of an interpolant in time | verified from source; the interpolants differ |
| `Psi3 … Psi0` in the partially flat gauge are the formulas [above](#the-weyl-scalars), sign and factor | verified from source, by putting `r = 2R/(1 − y)` in |
| they are turned to the inertial tetrad with the coefficients above, `3/2` for `X²Ψ₂` included | verified from source |
| nothing else is done to them in writing | verified from source |

SpECTRE also writes `EthInertialRetardedTime`, `ðů` at the interpolated time, which this package
does not. Its map and inertial time are not filtered, `H` loses its value at both ends to the
filter, and `∂_yJ` at the worldtube is the cone's: the two differ by truncation there.

### What SpECTRE returned

SpECTRE `v2026.11.17`, the release's `CceExecutables-x86-64`, ran on Symmetry on 2026-12-30
(job 659767, an EPYC node, `scripts/spectre/symmetry_job.sh`) on the two worldtubes of [the
reference run](#the-reference-run), with the inputs of `scripts/spectre/` unchanged. It read
the files without complaint; both radii took `4 min 42 s`.

- **The points agree in order** with `WriteCceWorldtubeCoordsToFile`'s, to `5·10⁻¹⁴` at
  `R = 50` and `1·10⁻¹³` at `100`. `φ` runs first, as the source said and the tutorial does not.
- **The Bondi–Sachs data on the worldtube agree to rounding.** `compare_bondi.jl` on SpECTRE's
  `BondiCceRXXXX.h5`, over all 513 times: the largest difference of any mode of `R, ∂_uR, β, Q,
  U, W, J, H, ∂_rJ` is `9·10⁻¹³`, in `H` of size `10⁻⁴`, and `4·10⁻¹³` in `R` of size 354. The two
  codes share no code and no formula's transcription.
- **SpECTRE's strain against the analytic one** (`compare_strain.jl`): the `(2, 0)` mode is off
  by `3.9·10⁻⁵` of its peak from `R = 50` and `5.6·10⁻⁵` from `100`; without a constant,
  `3.4·10⁻⁵` and `5.1·10⁻⁵`. This package's is off by `2.3·10⁻⁶` and `6.2·10⁻⁷` on the same
  worldtubes (`3.1·10⁻⁶` and `1.2·10⁻⁶` with `reset = :point`). Every other mode is below `1.6·10⁻⁶` and `4.3·10⁻⁷` of the peak, in both codes to
  three digits: that part is in the data.
- **This package against SpECTRE** (`compare_spectre.jl`), the largest difference of any mode
  over SpECTRE's largest, at this package's defaults (steps of `1/4`, 12 radial points):

  | | strain | news | `Ψ₄` | `Ψ₃` | `Ψ₂` | `Ψ₁` | `Ψ₀` |
  |---|---|---|---|---|---|---|---|
  | `R = 50` | 3.7e-5 | 9.9e-7 | 2.1e-5 | 9.9e-7 | 2.7e-6 | 4.2e-4 | 6.6e-4 |
  | `R = 100` | 5.6e-5 | 1.0e-6 | 2.1e-5 | 1.0e-6 | 3.0e-6 | 1.3e-3 | 4.2e-3 |
  | `R = 50`, `reset = :point` | 3.6e-5 | 2.3e-6 | 2.2e-5 | 2.3e-6 | 9.7e-6 | 1.1e-3 | **2.1** |
  | `R = 100`, `reset = :point` | 5.5e-5 | 1.5e-6 | 2.1e-5 | 1.5e-6 | 9.6e-6 | 2.5e-3 | **7.8** |

  The strain's difference is SpECTRE's own distance from the analytic one.
- **`Ψ₀` and `Ψ₁` do not depend on the step or the radial points** any more: with `n` from 8 to 16 and
  steps from `1/4` to `1/16` `Ψ₀` stays at `6.5` to `6.6·10⁻⁴` and `4.2` to `4.3·10⁻³`, and `Ψ₁` at
  `4.2·10⁻⁴` and `1.3·10⁻³`. With 6 points `Ψ₀` is off by `1.1·10⁻³` at `R = 50`. What is left is the
  wave's second order and SpECTRE's own error ([The reset and `Ψ₀`](#the-reset-and-ψ₀)).
- **With `reset = :point`,** the only one when SpECTRE's run was first compared, `Ψ₀` was wrong and
  converged to SpECTRE's at fourth order in the step:

  | `:point`, `R = 50`, radial points | 6 | 8 | 10 | 12 | 16 |
  |---|---|---|---|---|---|
  | steps of `1/4` | 0.078 | 0.32 | 0.89 | 2.1 | 8.0 |
  | steps of `1/8` | | 0.020 | | 0.13 | |
  | steps of `1/16` | | 0.0018 | | 0.0084 | |

  At `R = 100` and steps of `1/4` it was `0.31, 1.3, 3.5, 7.8, 28`. `Ψ₁` fell from `1.1·10⁻³` to
  `4.3·10⁻⁴` with the step. The strain, the news and `Ψ₄ … Ψ₂` depend on neither at this level.
- **The first cone differed and did not matter:** SpECTRE ran with its example's
  `CauchySecondOrder`, this package with the cubic ansatz. Both start before the pulse, where
  the cone is flat, so both are in the same Bondi frame.
- **Cost, on different machines:** SpECTRE `2 min 13 s` for the `64 M` of one radius at its
  `LMax = 20` and 15 radial points; this package `33 s` on a laptop at `ℓ_max = 8` and 12.
- **A bug the run found:** `compare_spectre.jl` called from the command line without `SKIP`
  passed `Base.skip` for the number. The tests call the function and did not see it.

## Where the papers disagree

What is followed where a source is inconsistent with itself or another. A
step that transcribes a formula adds its findings here.

Where SpECTRE's code or documentation has a slip, and not only a paper, it was reported on
2026-12-31: the `LMaxFactor` option (sxs-collaboration/spectre#7740), `W₃` of
`LinearizedBondiSachs` (#7741), the tutorial's order of nodal data (#7742), and its Doxygen
comments (#7743: the sign of the `β` equation, `ð𝒰̄` for `ð𝒰` and missing hats in `Ĥ`, a missing
`½` in `J` and `K`, and the comments of `LinearizedBondiSachs`' `∂_u` functions). The papers'
own misprints have not been sent to their authors.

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
  followed **(checked** on the null cone**)**. The leading `1` of Eq. (60) should
  be `−1` as well: flat space has `Λ_W = 1` and `W = 0`, and Eq. (62) has it so.
- **The H equation in `y`,** Moxon et al. (2020), Eqs. (66c) and (67), has three misprints: the
  factor of `V ∂_y β`, a missing `1/K`, and a term twice. They are listed [with the
  equation](#the-hierarchy), and what each does is [measured](#what-was-measured-of-the-hierarchy).
  SpECTRE's code has none of them.
- **The H equation in `r`,** Eqs. (63) and (64), which this package does not use, differs from
  Eq. (66c) in the bracket with `e^{2β}`: it lacks `J/2K³`, and `−J ðC̄/K` is left over where
  the terms with `ðC̄` have to cancel. Transcribed to `y`, the two leave errors of `4.5·10⁻³`
  and `7·10⁻³` in `H` in flat space. And Eq. (64b) has `+2 ∂_r β (rW + 1)` for
  `−2 ∂_r β (rW + 1)`, with the sign of their `β` equation.
- **The `Q`, `U` and `W` equations in `y`,** Eqs. (56), (57), (59), (61) and (62), are right as
  printed, and so is Appendix B of Barkett et al. (2020), all **(checked)** the same way.
- **The β equation.** Barkett et al. (2020), Eqs. (53) and (B1), have
  `∂_r β = +(r/8)(|∂_r J|² − (∂_r K)²)`. Moxon et al. (2020), Eqs. (52) and (53), have a minus
  sign, and so has their `β̂⁽²⁾ = +J̄⁽¹⁾J⁽¹⁾/16`, Eq. (72b), which follows from it and should be
  negative. Their own Eq. (B2) needs the plus. SpECTRE's code has the plus
  (`Cce/Equations.cpp`), and its documentation in `Equations.hpp` the minus. **The plus is
  right** **(checked)**: differenced from the null cone without the field equations, `∂_r β`
  is `9·10⁻⁵` on the moving hole and agrees with it to `3·10⁻¹⁹`.
- **The boundary formulas in Moxon et al. (2020),** Sec. II B, are misprinted in several places;
  Barkett et al. (2020), whom they quote, are followed, and **(checked)** the same way.
  Eq. (21) has `+(∂_λ K)²` for `−(∂_λ K)²`. Eq. (19b) has `g^uA`, which is zero, for `g^rA`.
  Eq. (19c) has `W = (1 − g^rr/g^ur)/r` for `(−1 − g^rr/g^ur)/r`. The last `g^AB` of Eq. (20a)
  lacks its `∂_λ`, and the first bracket its `q_A`. In Eqs. (20b) and (22) the term with
  `h^AB` belongs to `g^AB`, and the one after it has the wrong sign.
- **`∂_r̂ Û`, Moxon et al. (2020), Eq. (B2):** the second `ð̄ω̂` in the last bracket has to be
  `ðω̂`, by differentiating Eq. (33c). SpECTRE has it so. **(checked)** against the null rays, in
  the [form of `Q̂`](#the-worldtubes-data-in-the-new-angles) used here.
- **`Ĥ` in the partially flat gauge.** Moxon et al. (2020), Eq. (B3), and Moxon et al. (2023),
  Eq. (15), have `1/4ω` in front of the transformed `H` for `1/4ω²`, and `K̂ ð𝒰̄⁽⁰⁾`, of weight
  0, for `K̂ ð𝒰⁽⁰⁾`. SpECTRE has `1/4ω²` and `ð𝒰⁽⁰⁾` in its code, and `ð𝒰̄⁽⁰⁾` in its
  documentation. **(checked)** the same way.
- **The rest of Moxon et al. (2023), Eq. (15).** `𝒰` has `1/2ω` for `1/2ω²`, and `∂_uR̂` has
  `∂_uω` for `R ∂_uω`. Their Eq. (12) has the wrong sign: `∂_u x^A = +𝒰⁽⁰⁾^Â ∂_Â x^A`, from
  `∂_u x̂^Â = −U⁽⁰⁾^A ∂_A x̂^Â`, which is Eq. (28) of Moxon et al. (2020) and right. SpECTRE has
  these right.
- **Right as printed** in Moxon et al. (2020): Eqs. (30)–(34), (42), (78) and (93b)–(93e).
- **`Ψ₀` in the partially flat gauge.** Moxon et al. (2020), Eqs. (93a) and (94a), have
  `(3/2)(¼ J̄⁽¹⁾J⁽¹⁾² − J⁽³⁾)`. Expanding their own Eq. (91a) with the right sign of `β⁽²⁾` gives
  `⅛` for the `¼`, and SpECTRE has that (`Cce/ScriPlusValues.hpp`). **(checked)**: with `⅛` flat
  space has `Ψ₀ = 0`, and with `¼` it does [not](#what-was-measured-of-the-waveform).
- **`W₃` of the linearised solution.** Barkett et al. (2020), Eq. (140), have
  `(iν C_a − 2B + ν⁴C)/3r`, `−4iν²C/r³` and `5νC/2r⁴`. The linearised W equation, their Eq. (17),
  with their `J₃`, `U₃` and `β₃`, gives `(3iν C_a − 6B + ν⁴C)/3r`, `−4ν²C/r³` and `5iνC/r⁴`.
  **The second are right** **(checked)**: with them the Ricci tensor is `O(a²)`, `10⁻⁸` at
  `a = 10⁻²`; with the printed ones it is `O(a)`, `3.6·10⁻⁴` for the first and `2.3·10⁻⁴` for the
  other two. **SpECTRE's `LinearizedBondiSachs` has the last two as printed,** in `W`, in
  `∂_r W` and in `∂_u W`, so its `(3, ±3)` mode is not a solution: with its coefficients put
  into this package's metric the Ricci tensor is of first order in the amplitude, `8·10⁻⁵` at
  `a = 10⁻⁴`, and of second with the corrected ones. (The first it leaves out, and its
  constants make it zero.) Its tests do not see it: the unit test compares `W` with the same
  formula, and the news does not depend on `W` to first order. Reported on 2026-12-31 as
  sxs-collaboration/spectre#7741.
- **The linearised news.** Barkett et al. (2020), Eq. (138), have `+ℓ(ℓ+1)/4 J_ℓ` in it. Only
  `−ℓ(ℓ+1)/4` gives their own Eqs. (139) and (140), in which the gauge constants drop out
  **(checked)**. Their news is of weight `+2` and half of Moxon et al.'s (2020), Eq. (42).
- **`H`** is the derivative at fixed `r` in Barkett et al. (2020), and at fixed `y` here and in
  SpECTRE.
- **`Ψ₀` in the inertial frame.** Moxon et al. (2020), Eq. (94b), and the arXiv version of Moxon
  et al. (2023) have `3/4` as the coefficient of `(ðu′)² Ψ₂` in `Ψ₀′`. It is `3/2`, `6 · (1/2)²`,
  by the null rotation about `n` that takes one tetrad into the other, and SpECTRE has that and
  says that the papers are wrong (`Actions/ScriObserveInterpolated.hpp`). **(checked)** on a
  hole, whose Weyl scalars are of type D.
- **The published version was corrected** on 2021-08-04: Eqs. (33b), (33d),
  (34b), (51), (78), the inline equation after (78), (79) and (91a), by the
  journal's notice. arXiv v2 is dated 2021-08-20, after it. Use v2 or the
  corrected journal version, not arXiv v1; whether v2 has every correction was
  not compared.
- **The angular momentum in Ruiz et al. (2008)** has `Im(a + ib) = ib`, stated only
  after Eq. (3.25). Read with the usual `Im`, Eqs. (3.22) and (3.24) are imaginary.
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

The suite follows TreeAMR's
[`TESTING.md`](https://github.com/eschnett/TreeAMR.jl/blob/main/TESTING.md): tiers, a core
budget, the machine-wide lock, and the layout over processes, all from TreeAMR's shared test code
(`test/shared/TreeTests.jl`), which `test/runtests.jl` includes from the TreeAMR in the test
environment; the package itself does not depend on TreeAMR. `test/test_groups.jl` lists every test
file with its weight and its tier, and the helper files, which every test process includes first.
Each file then runs on its own. No file starts subprocesses.

**There are two tiers (proposed),** quick and gate; `full` is the gate's set, since nothing here
runs longer than minutes. In the quick tier every file but `riemann_tests` runs, with some
testsets left out:

| Left to the gate | seconds | What the quick tier keeps |
|---|---|---|
| `riemann_tests`, the whole file | 142 | `Ψ₄` against the Teukolsky wave's closed form, its falloff on holes, and against scri⁺; the Weyl scalars by the type-D relation, a hole's `Ψ₂` and the Bianchi identities. That the analytic worldtubes are vacuum is the gate's alone |
| `hypersurface_tests`: "The hierarchy is the vacuum equations", the spinning and the bouncing hole | 18 | flat space on a wavy surface, which has the largest `J` |
| `evolution_tests`: "An exact nonlinear evolution is followed", the bouncing hole | 15 | flat space on a wavy surface |
| `evolution_tests`: "The … hole stays stable", the orbiting hole | 6 | the bouncing hole |
| `scri_tests`: "Moving coordinates make no news", the wavy surface and the bouncing hole | 25 | the orbiting hole, which has the steps' convergence too |
| `scri_tests`: "The Teukolsky wave has its strain", from `R = 20` | 7 | from `R = 10` |

**The suite is bound by compilation,** and what compiles is SpacetimeMetrics' second derivatives
(half a minute and 3.5 GB a process) and its Riemann tensor (a minute more, 5 to 6 GB), and the
null cone's rays for each type of metric (10 to 20 s). The tests hide the metric's type from the
first two behind `test/helpers/opaque.jl`, so that they compile once and not for each type.

**`riemann_tests` is the gate's for its memory (proposed):** beside two other processes it took a
run to 10.5 GB, against the 8 GB `TESTING.md` allows on the laptop; a hint of 2 GB for the heap
(`--heap-size-hint`) left it at 4.9 GB and took longer. Everything that needs the tensor is in that
one file, which costs one compilation in place of the three it was.

**Measured on the laptop on 2026-12-30,** at a load of 5 to 19 from other work, waiting for the
lock not counted:

| Run | Took |
|---|---|
| quick, `Pkg.test()`: three processes of one thread | 116 and 110 s, and 124 and 119 s with `Pkg`'s own work; 7.1 and 7.6 GB resident in all at most, of the 8 allowed |
| quick with `--check-bounds=yes` | 119 s; 6.5 GB |
| gate, by file: `riemann_tests`, `scri_tests`, `evolution_tests`, `hypersurface_tests` | 147, 93, 81 and 63 s |
| the same with `--check-bounds=yes` | 137, 100, 88 and 68 s |
| gate on a cluster; scheduled, on GitHub; quick, on GitHub | not run yet |

The other files have no gate testsets, and `riemann_tests`' time is its compilation.

**The estimate for the quick job on GitHub** is 5 to 9 minutes of its ten, in one job. The suite
is 119 s here with bounds checks; TreeMultiPatch's, 55 to 85 s on this laptop, took 116 s there,
1.4 to 2.1 times as long, which makes 2.8 to 4.2 minutes. Setup took the siblings' quick jobs 2 to
5 minutes on 2026-12-30, most of it to precompile after a new release of TreeAMR. If it does not
hold, the next to move is `psi4_tests`' comparison with scri⁺, or the job becomes two.

**The transforms' lock on Linux threads** ([Known
limitations](#known-limitations-and-open-questions)) is tested first by the scheduled run's
four-thread job and the gate's threaded run. On macOS `modes_tests` and `scri_tests` pass on three.

| File | What it asserts | quick, s | gate, s |
|---|---|---|---|
| `package_tests` | the public names; the package loads the transforms' backend itself; the round trip; the signature of the tests' metrics | 1 | 1 |
| `conventions_tests` | everything marked (checked) above | 3 | 3 |
| `sample_tests` | the spheres, the providers and the sampled quantities, against `BigFloat` differences | 33 | 33 |
| `modes_tests` | the names, the closed form of a static hole, the decay and the convergence, the transforms from several tasks, which say something only on several threads | 5 | 5 |
| `file_tests` | the round trip, the layout, restarts, crashes, refusals | 8 | 8 |
| `psi4_tests` | `Ψ₄` against the Teukolsky wave and against scri⁺, its sign, its modes, its two tetrads and the energy it carries | 87 | 87 |
| `riemann_tests` | against SpacetimeMetrics' Riemann and Ricci tensors: `Ψ₄` with both tetrads and off vacuum, the Weyl scalars at scri⁺, the analytic worldtubes' vacuum equations | – | 142 |
| `adm_tests` | the integrals on Kerr-Schild holes | 4 | 4 |
| `radiation_tests` | the mode sums and the running integrals | 2 | 2 |
| `spectre_tests` | SpECTRE's points, the evaluation at them, the format, the values, and the scripts on files in SpECTRE's layout | 12 | 12 |
| `bondi_tests` | the Bondi–Sachs data against closed forms and against the null cone, the spin weights, a rotated sphere, the modes against the provider, the analytic worldtubes' news, the script on a file in SpECTRE's layout | 25 | 25 |
| `cone_tests` | the radial matrices and solvers on manufactured data, `ð` at fixed `r`, the filter | 7 | 7 |
| `hypersurface_tests` | the hierarchy on Schwarzschild, the rotating hole and the linearised solution, and against the null cone | 46 | 59 |
| `evolution_tests` | the evolution against the null cone at a later time and against the linearised solution, its order, stability and noise, the gauge's functions, the observer, the checkpoint and the files | 64 | 77 |
| `scri_tests` | the interpolation on the sphere, the gauge transformation against the null rays, no news from moving coordinates, the linearised and the Teukolsky wave's strain, news and `Ψ₄`, the identities, the waveform's file, the entry point on a growing file, the script on a file in SpECTRE's layout | 85 | 89 |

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
    the lock is right. **The cause** (found 2026-12-31): on macOS FastTransforms uses LLVM's
    OpenMP runtime, which tells threads apart by their stack addresses, and Julia's tasks
    have stacks of their own, so it takes one thread for another and the loops skip columns
    or do them twice. With `KMP_GTID_MODE=2` in the environment, which makes it use
    thread-local storage, the lock alone gave no wrong result in 25 runs. On Linux
    FastTransforms uses the compiler's OpenMP library; whether the fault exists there is
    not known, and this package's gate passes there at four threads with the workaround.
  - A lock and one OpenMP thread, `ft_set_num_threads(1)` before every call,
    gave no wrong result in some 10⁴, and are no slower.

  `transform` and `evaluate` in `src/modes.jl` do the last, and all of this
  package's transforms have to go through them. **They do not protect** against
  a caller that uses AbstractSphericalHarmonics directly in another task at the
  same time, such as a horizon finder: the plans are shared. Making plans at the same time
  crashes even with a cache per task, in FFTW's planner. Reported as
  eschnett/AbstractSphericalHarmonics.jl#4.
- **FFTW has to plan the transforms for one thread.** By default it plans them for several,
  and then nearly the whole time of these small transforms goes into waking threads and waiting
  for them: 125, 190, 217 and 158 µs at `ℓ_max = 12, 16, 20, 24`, against 4.5, 10, 24 and 22 µs
  with `ft_fftw_plan_with_nthreads(1)`, which `transform` and `evaluate` call too. The backend
  plans when it first meets a pair `(s, ℓ_max)` and keeps the plan, so a caller that uses
  AbstractSphericalHarmonics directly before this package leaves it slow ones. The setting is the
  whole process's: FFTW.jl's own plans made afterwards are for one thread as well, unless
  `FFTW.set_num_threads` is called again. The default is FastTransforms.jl's, half the CPU's
  threads for FFTW and for OpenMP (JuliaApproximation/FastTransforms.jl#267). Reported as
  eschnett/AbstractSphericalHarmonics.jl#5.
- **`ash_transform!` and `ash_evaluate!` allocate** two matrices of coefficients
  per call, although they are in place in their arguments: one in the extension and one in
  FastSphericalHarmonics, 28832 bytes at `ℓ_max = 20`. The 42 transforms of
  `worldtube_modes` allocate 1.8 MB there. Reported as
  eschnett/AbstractSphericalHarmonics.jl#6.
- **A gap in a worldtube file's times is not detected** when the file is written or read, only by
  [the evolution](#the-step). A restart from later
  than the last row is accepted, since the file does not know the cadence. A
  restart time that differs from a row's by rounding leaves two rows next to
  each other: a solver has to pass the time it wrote.
- **SpacetimeMetrics has no Teukolsky wave.** `test/helpers/teukolsky.jl` is a copy
  of TreeGeneralizedHarmonic's, on which this package cannot depend. It goes when
  the wave moves to SpacetimeMetrics. The scripts load it from there **(proposed)**.
- **`Ψ₀` and `Ψ₁` are good to some `10⁻³`** on the reference run, `4·10⁻³` and `1.3·10⁻³` at `R = 100`
  against SpECTRE ([What SpECTRE returned](#what-spectre-returned)). They have been measured against
  an exact value on weak waves and on holes only. A run continued from a checkpoint without a
  `reset`, or with `reset = :point`, has a wrong `Ψ₀` from a distant worldtube
  ([The reset and `Ψ₀`](#the-reset-and-ψ₀)).
- **The Bondi–Sachs data are formed on the sphere's own grid,** without dealiasing. A worldtube
  whose `ℓ_max` just resolves the metric has `Q` two digits worse than `g_ab`; `lmax` helps
  against the products and not against modes the file does not have.
- **The hierarchy does not dealias.** Products are formed on the cone's own grid; the filter is
  the only remedy, and is enough on the holes evolved so far. It has not been tried with a strong
  wave.
- **`CharacteristicEvolution` is in the worldtube's gauge** unless `gauge = PartiallyFlatGauge()` is
  given; the values at scri⁺ are then not a waveform, and `ScriObserver` refuses them.
- **The waveform is in the Bondi frame of the first cone,** and has its transient and a constant of
  it in the strain ([above](#the-inertial-time-and-the-frame)).
- **`Ψ₀` is fragile:** `R³` times a third radial derivative at scri⁺. It amplifies
  what is not smooth along the ray, as the reset at one point was, and rounding and noise.
- **The map has to stay invertible on the grid.** An evolution stops with an error if it folds over.
- **The waveform has met no strong wave from a worldtube** with an exact answer: the nonlinear
  checks are flat space, single holes and a pulse on a flat worldtube.
- **A checkpoint is of a worldtube file as it was.** If the solver restarts from before the
  checkpoint and writes other rows, only the time of one row is compared.
- **`solve_cone` does not check** that `J` at `y = −1` is the worldtube's, nor that it is regular
  at scri⁺.
- **`Ψ₄` cannot be formed from a worldtube file,** which has no `∂_r² g`. It is
  computed where the provider is.
- **`Ψ₄` at finite radius has the errors of its tetrad and its radius,** `O(M/R)`:
  the coordinate radius for the areal one, and `t` for the retarded time. Nothing
  here corrects them.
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
- N. T. Bishop, R. Gómez, L. Lehner, B. Szilágyi, J. Winicour, R. A. Isaacson,
  "Cauchy-characteristic matching" in "Black Holes, Gravitational Radiation and the
  Universe", eds. B. R. Iyer, B. Bhawal, 383 (1998),
  [arXiv:gr-qc/9801070](https://arxiv.org/abs/gr-qc/9801070). The origin of the worldtube
  transformation; not consulted, and the entry is from the bibliography of Moxon et al. (2020).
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
- J. Baker, M. Campanelli, C. O. Lousto, "The Lazarus project: A pragmatic
  approach to binary black hole evolutions", Phys. Rev. D 65, 044001 (2002),
  [arXiv:gr-qc/0104063](https://arxiv.org/abs/gr-qc/0104063). Its tetrad was not
  read there, only in WeylScal4.
- The Einstein Toolkit's WeylScal4, `WeylScal4/m/WeylScal4.m` in
  `einsteintoolkit/einsteinanalysis` on Bitbucket, `master`, read on 2026-12-30.
- C. Reisswig, D. Pollney, "Notes on the integration of numerical relativity
  waveforms", Class. Quantum Grav. 28, 195015 (2011),
  [arXiv:1006.1632](https://arxiv.org/abs/1006.1632).
- M. Boyle, "Transformations of asymptotic gravitational-wave data", Phys. Rev. D 93,
  084031 (2016), [arXiv:1509.00862](https://arxiv.org/abs/1509.00862). Named by SpECTRE's
  source; not consulted.
- SpECTRE's CCE tutorial, <https://spectre-code.org/tutorial_cce.html>, read
  at v2026.11.17, and its source, <https://github.com/sxs-collaboration/spectre>, at
  `c05896b` (2026-12-18), read on 2026-12-30.
