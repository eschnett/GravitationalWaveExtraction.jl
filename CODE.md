# TreeWaveExtract — Design

**Status.** Steps 0 to 3 of `PLAN.md`: the conventions, [the worldtube
data](#the-worldtube-data) and [`Ψ₄` at finite radius](#ψ₄-at-finite-radius),
the first two of the three layers under [The design](#the-design), and [the worldtube
files for SpECTRE](#spectres-cce-as-a-reference), on which SpECTRE itself has not run.
The third layer is planned, not built; `PLAN.md` says which step builds what, and `HISTORY.md` who
decided it and when.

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
- [SpECTRE's CCE as a reference](#spectres-cce-as-a-reference)
  - [SpECTRE's worldtube file](#spectres-worldtube-file)
  - [The writer](#the-writer)
  - [The reference run](#the-reference-run)
  - [How SpECTRE forms the Bondi–Sachs data](#how-spectre-forms-the-bondisachs-data)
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

`radial_triad(γ, n)` orthonormalises, by Gram–Schmidt with `γ_ij` and in this
order, the contravariant vectors

    v₁ = (−n_y, n_x, 0) → e_φ,     v₂ = n → e_r,
    v₃^a = √γ γ^ad [dbc] e_φ^b e_r^c → e_θ

with `n` the coordinate direction from the sphere's centre. It is WeylScal4's
tetrad (`WeylScal4.m`, `va`, `vb`, `vc`), that of Baker, Campanelli and Lousto.
**It starts from `e_φ`,** not from `r̂` as TreeGeneralizedHarmonic's `CODE.md` can
be read. So `e_φ` is along the circles of constant `θ`, `e_r` is not the
sphere's normal, and at the poles there is no triad; the grid has no point there.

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
| 8 | 0.33 ms | 0.45 ms | 0.8 ms |
| 16 | 1.3 ms | 1.5 ms | 1.6 ms |
| 24 | 2.6 ms | 2.8 ms | 1.5 ms |

A `push!` takes 2 µs. Nothing here is written to a file; that waits for the
solver's step.

## SpECTRE's CCE as a reference

SpECTRE's standalone `CharacteristicExtract` can take this package's worldtubes and
return a waveform, before the package's own characteristic code exists and as a check
of it afterwards. It has not run on them yet ([below](#the-reference-run)).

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
`Phi_0_Theta_0, Phi_0_Theta_1, …`. The source is followed, for three reasons that agree:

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
`ReduceCceTags::LMaxFactor` names the wrong option. It matters to `MetricModal` only.)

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

`scripts/` takes the Teukolsky wave through SpECTRE. **SpECTRE's part has not been run:** its
executables are for Linux, and fetching them is Erik's step (`PLAN.md`, "What Erik
decided").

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

For step 4, which does the same here. `create_bondi_boundary_data` in `Cce/BoundaryData.cpp`,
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
imaginary part of `m = 0` (`Cce/WorldtubeModeRecorder.cpp`). Step 4 can be compared with it
quantity by quantity, before any evolution.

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
- **`Ψ₀` at scri⁺.** Moxon et al. (2020), Eq. (94b), and the arXiv version of Moxon et al.
  (2023), Eq. (B2g), have `3/4` as the coefficient of `(ðu′)² Ψ₂` in `Ψ₀′`. SpECTRE has `3/2`
  and says that the papers are wrong, by the BMS transformations of Boyle (2016), Eqs. (17a–e)
  (`Actions/ScriObserveInterpolated.hpp`; not derived here).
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

`test/runtests.jl` runs every file of its list, or the files named as
arguments; it has no tiers and does not use TreeAMR's shared test code
**(proposed)**. The suite takes about two minutes, 90 s of them to compile
SpacetimeMetrics' second derivatives and its Riemann tensor. The tests hide the
metric's type from both behind `test/helpers/opaque.jl`, so that they compile once
and not for each type of metric.

- **`package_tests`:** the public names, the package loads the transforms'
  backend itself, the round trip, the signature of the tests' metrics.
- **`conventions_tests`:** everything marked (checked) above.
- **`sample_tests`:** the spheres, the providers and the sampled quantities,
  against `BigFloat` differences.
- **`modes_tests`:** the names, the closed form of a static hole, the decay and
  the convergence, the transforms from several tasks. The last says something
  only on several threads.
- **`file_tests`:** the round trip, the layout, restarts, crashes, refusals.
- **`psi4_tests`:** `Ψ₄` against the Riemann tensor and against the Teukolsky wave,
  its sign, its modes and the energy it carries.
- **`adm_tests`:** the integrals on Kerr-Schild holes.
- **`radiation_tests`:** the mode sums and the running integrals.
- **`spectre_tests`:** SpECTRE's points, the evaluation at them, the format, the values, and
  the scripts on files in SpECTRE's layout. It takes 12 s alone.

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
- **SpacetimeMetrics has no Teukolsky wave.** `test/helpers/teukolsky.jl` is a copy
  of TreeGeneralizedHarmonic's, on which this package cannot depend. It goes when
  the wave moves to SpacetimeMetrics. The scripts load it from there **(proposed)**.
- **SpECTRE has not read a file of this package.** The order of a row above all rests on
  reading its source, against its tutorial.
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
