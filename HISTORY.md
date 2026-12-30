# TreeWaveExtract — History

**Contents**

- [Origin](#origin)
- [Step 0 — Scaffolding and conventions](#step-0--scaffolding-and-conventions)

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
