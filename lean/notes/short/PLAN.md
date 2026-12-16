# Lean formalization of `writeup/proof/short_proofs.tex`: plan and ranked targets

Started 2026-12-16. TeX checked against: the working-tree version of `writeup/proof/short_proofs.tex` on
2026-12-16 (1357 lines, HEAD 19ecc53c plus the user's uncommitted changes to the `.bib` only). Line numbers
below refer to that version.

Library: `RKShort` (folder `lean/RKShort/`), a second `lean_lib` of the `RKBound` Lake project, so it
reuses `RK.Word`, `RK.Letter`, `RK.RTree`, `RK.RTree.gamma`, `RK.leaf`, `RK.addLeaf`, `RK.polyJ`,
`RK.wpoly`, `RK.Lmom`, `RK.catMom`, `RK.hankel_a` (Gram nondegeneracy for the weights
`t^a (1-t)^ν`), the matrix interface `RK.StrictLower`, `RK.MCaterpillarOrder`, `RK.MHasOrder`.
Shared polynomial definitions (frozen): `RKShort/Poly.lean` (`ang` = ⟨·⟩, `Jstar` = J*, `wt01` = t(1-t),
`OrthTo w k f`).

## The paper is one connected development

Apart from a few closing algebraic steps, the results are not independent short proofs: every bound
from order 5 on rests on one framework (generalized tableaux with a start vector η, word columns and
rows, the spaces E_ℓ, F_ℓ, Ê_k, F̂_k, the polynomial pairing (eq:pair), and the minimal-tableau
device of lem:min). "Simplest first" therefore means: the standalone algebra first, then the
framework from its definitions upwards.

## Ranked list (simplest first)

Difficulty: E easy (< 200 Lean lines), M medium (200–700), H hard (> 700 or new infrastructure).
"Needs" lists the infrastructure beyond `Poly.lean`.

| # | result (TeX label, lines) | diff. | needs | notes |
|---|---|---|---|---|
| 1 | `lem:differentiation` (803–820) | E | diagonal matrices, `Polynomial.aeval` on a matrix | standalone linear algebra |
| 2 | order-8 closing algebra (thm:eight, 770–794), as a polynomial statement | E | `OrthTo`, char 0 | standalone |
| 3 | order-9 Step 3 algebra (891–925): π₃, π₄, no common root, the "two quartics" fact, the cases a₇₆ = 0 and c₆ = c₇ as polynomial statements | E–M | `OrthTo`, char 0 | standalone; heavy `linear_combination` |
| 4 | Definitions: generalized tableau, words acting as matrices, τ_w and γ, the order conditions (eq:cat), μ_j, μ̂_j, E, F, Ê, F̂, minimality | M | Mathlib `Matrix`, `Submodule.span` | interface; frozen after review |
| 5 | order-one normalization (177–182) | E | 4 | |
| 6 | caterpillar rewrite (eq. caterpillar-rewrite, 194–209) and the row residual identity (214–226) | M | 4, `RK.RTree.gamma` | density bookkeeping |
| 7 | spanning claims (258, 285) and cut bounds (eq:cut-bounds, 305–316) | M | 4, 6, finrank of annihilators | |
| 8 | column and row polynomials, eq:pair (431–456), `lem:sep` (462–473) | M | 4–7, `RK.hankel_a` | "expressions" as formal word combinations |
| 9 | minimality: η₁ ≠ 0, b_n ≠ 0, c₁ = 0 (348–354), `lem:min`, `cor:common-eigenvectors`, eq:second-stage (356–414) | M–H | 4, stage deletion and conjugation on `Fin n` | |
| 10 | `lem:growth`, `lem:end` (475–519) | M | 8, 9 | |
| 11 | order-5 bound (521–540), `thm:count` (544–560): orders 5, 6, 7 need 6, 7, 9 | M | 7–10 | first stage bounds; bridge to `RK.MCaterpillarOrder` |
| 12 | triangular-C remark (1343–1344) | E–M | 4 | example: A = J, C = t on polynomials mod t^p |
| 13 | `lem:reflection` (592–625) | M | 4, 8, `Fin.rev` | |
| 14 | `lem:prefix` (638–661) | M | 9, support predicates | |
| 15 | `lem:opening`, `cor:g`, `cor:five-stage-orthogonality` (666–754) | H | 8, 14 | the core of orders 8–10 |
| 16 | `thm:eight` (763–795) | M | 2, 13, 15 | |
| 17 | `lem:six` (822–841), `cor:surplus` (936–941) | M | 1, 15 | |
| 18 | `thm:nine` (845–925) | M–H | 3, 13, 15, 17 | Step 2 over ℝ, Step 3 over any char-0 field |
| 19 | `lem:typezero`, `thm:general` (1080–1126) | H | 10, 13, transposed/reversed coordinates | ⌈3p/2⌉ for p ≥ 11 |
| 20 | `lem:onestep`, `lem:two`, `thm:higher` (1132–1321) | H | pivots, the three situations (i)–(iii) | 5q−11 / 5q−8 |
| 21 | order-10 closing (Steps 5–6, 1034–1066): Lobatto nodes, Eisenstein, Galois transitivity, positivity of N, E; Step 6 real root bounds | H | Galois theory over ℚ, real analysis | |
| 22 | `thm:ten` (950–1066), over ℝ | H | 13, 15, 17, 21 | |

Already in Lean by other proofs (`RKBound`): the bounds at orders 5–8 (Butcher 1975/1985 route,
`RK.caterpillar_stage_barriers`) and s ≥ p+4 for p ≥ 9 over any field of characteristic 0
(`RK.stage_bound_caterpillar_unconditional`, which includes order 9 ≥ 13). New in Lean would be:
`thm:count` for all p, `thm:general`, `thm:higher`, `thm:ten`, and the short proofs themselves.

## Round 1 (2026-12-16)

* Part **alg** (items 1–3): `RKShort/Algebra/{Differentiation,Order8,Order9}.lean`, blueprint
  `notes/short/alg_blueprint.md`.
* Part **base** (items 4–7): `RKShort/Defs.lean`, `RKShort/Residual.lean`, `RKShort/Cut.lean`,
  blueprint `notes/short/base_blueprint.md`. `Defs.lean` is reviewed by the supervisor before the
  proofs start.

**Status 2026-12-16: round 1 done** (items 1–7 and the bridge to `RK.MCaterpillarOrder`; no `sorry`,
standard axioms, independent check `CHECK-round1.md`). See `STATE.md`.

## Round 2 (2026-12-16)

* Part **pair** (item 8): `RKShort/{Pair,Sep}.lean`, blueprint `pair_blueprint.md`.
* Part **min** (item 9): `RKShort/{Delete,Minimal}.lean`, blueprint `min_blueprint.md`.
* Part **cnt** (items 10–11): `RKShort/{Growth,End,Count}.lean`, blueprint `cnt_blueprint.md`.

**Status 2026-12-16: items 8–11 proved** (no `sorry`, standard axioms; orders 5, 6, 7 need 6, 7, 9
stages for generalized tableaux and for classical methods with the caterpillar conditions, and the
general bounds `3p ≤ 2s + 4` (p even), `3(p−1) ≤ 2s` (p odd) for p ≥ 4). Independent check:
`CHECK-round2.md`. See `STATE.md`.

## Round 3 (2026-12-16)

* Part **refl** (items 12–13): `RKShort/{Triangular,Reflect}.lean`, blueprint `refl_blueprint.md`.
* Part **pre** (item 14): `RKShort/Prefix.lean` (with the shared `RKShort/Support.lean`), blueprint
  `pre_blueprint.md`.
* Part **open** (item 15): `RKShort/{Opening,OpeningCor}.lean`, blueprint `open_blueprint.md`.

**Status 2026-12-16: items 12–15 proved** (no `sorry`, standard axioms). Independent check:
`CHECK-round3.md`. See `STATE.md`.

## Round 4 (2026-12-16)

* Part **eight** (item 16): `RKShort/{EndOpening,Eight}.lean`, blueprint `eight_blueprint.md`.
* Part **six** (item 17): `RKShort/Six.lean`, blueprint `six_blueprint.md`.
* Parts **ninea**, **nineb** (item 18): `RKShort/{NineSetup,NineCases,Nine}.lean`, blueprints
  `ninea_blueprint.md`, `nineb_blueprint.md`.

**Status 2026-12-16: items 16–18 proved** (no `sorry`, standard axioms): orders 8 and 9 need 11 and 13
stages over any field of characteristic 0 (caterpillar conditions), and order 10 needs 14 (eq:fourteen).
Independent check: `CHECK-round4.md`. See `STATE.md`.

## Round 5 (2026-12-16)

* Shared: `RKShort/Situation.lean` (`structure Sit`, the three situations), `RKShort/TenDefs.lean`
  (supervisor).
* Parts **sit**, **sit2** (situations (i)–(iii)): `RKShort/{SitTr,SitMin,SitNoEig,SitEig}.lean`;
  **two** (lem:onestep, lem:two): `RKShort/{OneStep,TwoAlg,Two}.lean`; **tz** (lem:typezero,
  thm:general, thm:higher): `RKShort/{TypeZero,General,Higher}.lean`; **tenA**, **tenG**, **tenX**
  (thm:ten): `RKShort/{TenSetup,Ten}.lean`, `RKShort/Algebra/{TenGeneric,TenExceptional}.lean`.

**Status 2026-12-16: items 19–22 proved; all 22 items of this plan are formalized** (no `sorry`,
standard axioms). Independent check: `CHECK-round5.md`. See `STATE.md`.

Each part: blueprint + compiling skeleton (sorry only in proof bodies) → statement check → proofs →
axiom audit by the supervisor → independent statement check by a fresh agent.
