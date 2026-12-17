# Blueprint, part att9 (attainment round 2): order 9, Moenius's 13-stage method

Status 2026-12-17: done (route A, supervisor's go-ahead). `Main9.lean` has no `sorry`. Labels: [P] proved in Lean (compiled), [S] stated, proof `sorry`,
[X] exact computation, [N] numerical, [H] estimate.

## The earlier proof in `RKBound/Witness`

`lean/RKBound/Witness/` (commit 5a74e44, Phase II part f, December 2026) proves Moenius's tableau in the library:

* `RK.Witness.hasOrder_of_cert certOK : IsPoint tw t y → HasOrder (aR D13 t y) (bR D13 t y) 13 9` for **every**
  point `(t, y)` of the tower in any field of characteristic 0 (`IsPoint`: `t⁸ = …` (F(t) = 0 divided by F₈) and
  `y² = P₁(t) y + P₀(t)`); `HasOrder` ranges over all `RTree` values (all rooted trees, ordered children).
* `RK.Witness.real_point`: a real point, by the intermediate value theorem on `[lo, hi]` (width 2⁻⁶², around
  `t ≈ 0.18920271`) and a termwise rational lower bound of `D = P₁² + 4P₀`; `y = (P₁(t) + √D)/2`.
* `RK.Witness.moenius13_order9_matrix : ∃ M b, StrictLower M ∧ MHasOrder M b 9` (13 × 13, real).
* Built in the workstation copy of this part; `#print axioms` of `moenius13_order9`, `moenius13_order9_matrix`:
  `[propext, Classical.choice, Quot.sound]` [P] (rerun 2026-12-17). Kernel cost recorded in
  `lean/notes/p2f_witness_blueprint.md` Section 5: about 55 CPU-minutes over 26 check files, at most about 9 GB per
  process. `RKBound.lean` does not import `RKBound.Witness`; it is a separate root.
* The Witness tableau data (`RKBound/Witness/Data/Tableau.lean`, integer triples) equal the JSON coordinates in all
  91 entries (up to trailing zero coefficients) [X] (scratch comparison script, Fractions).

**The result rests on `RKBound/Witness`** (committed earlier, 5a74e44): its kernel-checked certificate `certOK` and
its real-point lemmas. This part adds no new certificate check and no heavy kernel job; route B (a second certificate
with the checker of `Cert.lean`) was not started, by the supervisor's decision.

## Relation between the Witness's tower and the JSON

* Same variables: the Witness's `t`, `y` are the JSON's `t` (= `c₃`) and `y` (= `c₁₂`); no rescaling or change of
  variables.
* `F`: `tw.F8`, `tw.FdL` are the integer coefficients of `tower.F` (`tw.Fq` = `tower.F`, ascending, not divided by the
  leading coefficient). `IsPoint` uses the monic form `t⁸ = Σ (−Fᵢ/F₈) tⁱ`; `hmon_of_root` (F₈ ≠ 0, kernel-checked)
  converts `F(t) = 0` into it.
* `tw.P0`, `tw.P1` are `tower.P0`, `tower.P1` (rational, ascending).
* These identities are proved in `Main9.lean` (`att9_F`, `att9_P0`, `att9_P1`: `moeniusF θ = evalQ θ tw.Fq` etc.; the
  coefficient lists of `Spec9.lean` and of the Witness agree up to trailing zeros, `att9_eqz`, by `decide +kernel`)
  [P]. The 91 tableau coordinates: `att9_matA`, `att9_vecb` [P] (and the scratch comparison above [X]).

## Files

| file | content | status |
|---|---|---|
| `lean/notes/short/attain/gen9.py` | `spec OUT` writes `Spec9.lean` from the JSON; `points` the real points [N] and exact interval checks [X] | done |
| `lean/RKShort/Attain/Spec9.lean` | `moeniusPoly`, `moeniusF`, `moeniusP0`, `moeniusP1`, `moenius9A θ y`, `moenius9b θ y`, `Order9Statement`, `Point9Statement`, `Least9Statement` | generated, compiles (5.5 s); frozen by the supervisor |
| `lean/RKShort/Attain/Main9.lean` | bridge lemmas `att9_*`; `order9`, `point9`, `least9`, `att9_strictLower` | [P], standard axioms; imports `RKBound.Witness.Main`, `RKShort.Nine` |

Not created (route B only): `ArithPoly.lean`, `Moenius9*.lean`.

## Statements (frozen)

* `moeniusPoly [c₀, …, c_n] θ = c₀ + θ (c₁ + θ (⋯))` (Horner, coefficients in ℚ cast to ℝ; the same recursion as
  `RK.Witness.evalQ`).
* `moeniusF` with the 9 integer coefficients of `tower.F` (not divided by the leading one); `moeniusP0`,
  `moeniusP1` with the rational coefficients of `tower.P0`, `tower.P1`.
* `moenius9A θ y` (`!![…]`): entry `(i, j)` (0-based) is coordinate `a{i+1},{j+1}`: fixed rationals as literals,
  free coordinates as `moeniusPoly u θ + moeniusPoly v θ * y`, the rest 0. `moenius9b θ y` likewise (`b1…b13`).
* (a) `Order9Statement : ∀ θ y : ℝ, moeniusF θ = 0 → y ^ 2 = moeniusP1 θ * y + moeniusP0 θ →
  OrderStatement 9 (moenius9A θ y) (moenius9b θ y)`.
* (b) `Point9Statement : ∃ θ y : ℝ, θ ∈ Set.Icc (473/2500) (1893/10000) ∧ moeniusF θ = 0 ∧
  y ^ 2 = moeniusP1 θ * y + moeniusP0 θ ∧ moeniusP1 θ < 2 * y` (the larger root `y`; this pins down one real point).
* (c) `Least9Statement : IsLeast (RealStages 9) 13`.

## Real points of the tower

* `F` has 8 real roots (Sturm [X]; numerically 0.188999900580, 0.189202711487, 0.190057201428, 0.191146744921,
  0.875812527728, 0.876959382655, 0.881841281325, 0.888185636100 [N]); at each `D = P₁² + 4P₀` is positive
  (0.348691 or 0.0692331 [N]), so there are **16 real points** `(t, y)` [N].
* `t = c₃` and `y = c₁₂` at every point (differences below 1e-108 [N]); `c₁₂` takes only 4 values
  (0.327578, 0.420844, 0.683966, 0.918079).
* Each of the 16 points matches exactly one embedding of `data/moenius13_order9_16_embeddings.json` (all 77 free
  coordinates within 3e-28, the 30 digits shown there; next best embedding off by at least 2) [N].
* The point of `Point9Statement` and of the Witness: `t ≈ 0.189202711487305`, larger root `y ≈ 0.683966117595267`,
  embedding index 4 [N]. Interval `[473/2500, 1893/10000]`: `F(lo) < 0 < F(hi)` and exactly one root of `F` in it
  (Sturm) [X]. The termwise lower bound of `D` is not positive on this wide interval, but after 49 bisections (width
  1.8e-19, inside it) it is 0.028 > 0 [X]; the Witness interval (width 2⁻⁶²) lies inside it and has
  `D_lb_pos` [P].
* **Which point Moenius describes: not determined.** The data files do not say, and his preprint
  (doi:10.5281/zenodo.23874041) is not in `literature/`. Embedding 4 was chosen because the Witness uses it.

## Proofs (`Main9.lean`, 160 lines)

* `att9_poly_eq`: `moeniusPoly l θ = evalQ θ l`; `att9_eqz` (lists equal up to trailing zeros, structural recursion
  on the first list so that the kernel reduces it), `att9_eqz_eval`.
* `att9_matA`: `moenius9A θ y i j = if j < i then ev θ y ((Arows.getD i []).getD j ZERO) else 0` by `fin_cases` on
  the 169 entries, `simp only` with the `Matrix.cons_val` simprocs, then `att9_free` / `att9_zero` / `att9_num` with
  `decide +kernel` on the coefficient lists; `att9_vecb` likewise for `b`. Hence `att9_A_eq`, `att9_b_eq`:
  the readable tableau is `ofTab 13 (aR D13 θ y)`, `ofVec 13 (bR D13 θ y)`.
* `order9`: `IsPoint tw θ y` from `hF`, `hy` (`hmon_of_root`, `att9_F`, `att9_P0`, `att9_P1`), then
  `hasOrder_of_cert certOK`, `mHasOrder_iff`, `wit_hasOrder_congr` (as in `moenius13_order9_matrix`).
* `point9`: `exists_t0` (IVT on the Witness interval, width 2⁻⁶²), its inclusion in `[473/2500, 1893/10000]`
  (`decide +kernel` in ℚ), `D > 0` from `termLB_le` and `D_lb_pos`, `y = (P₁(θ) + √D)/2`; `P₁(θ) < 2y` since
  `√D > 0`.
* `least9`: `order9`, `point9`, and `classical_nine` with `MHasOrder.mCaterpillarOrder`.
* `#print axioms` of `order9`, `point9`, `least9`, `att9_strictLower`: `[propext, Classical.choice, Quot.sound]`.
* Cost [N]: `lake env lean RKShort/Attain/Main9.lean`, one core: 16.9 s wall, peak RSS 7.2 GB (Mathlib baseline
  about 6.8–7 GB), given the built Witness modules (their own build: about 55 CPU-minutes of kernel checks, at most
  about 9 GB per process, `p2f_witness_blueprint.md` Section 5).

## Gaps in the TeX

None (this part does not formalize the TeX).
