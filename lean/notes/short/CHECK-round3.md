# Independent check, round 3: statement fidelity and non-vacuity

> Supervisor, 2026-12-16: the build failure recorded in the last section was in a version of
> `OpeningCor.lean` that was still being edited. The final version builds (`lake build RKShort` EXIT=0,
> standard axioms for every theorem), and `RKShort_Examples/Round3.lean` builds against it with
> standard axioms.

Date 2026-12-16. Checker: a fresh agent that wrote none of the code. TeX: working-tree
`writeup/proof/short_proofs.tex`, lines 580–754 (reflection, the first five stages) and 1343–1344
(remark on lower triangular `C`), with 154–578 for definitions. The Lean code was read before the
blueprints. Labels: [P] checked by the Lean compiler; [X] exact computation (Python, `sympy` over
`Q(√21)`); [N] numerical (mpmath, 200 digits); [J] judgment by reading.

Files checked: `lean/RKShort/{Support,Triangular,Reflect,Prefix,Opening,OpeningCor}.lean` and the
round-3 cleanups of `Growth.lean` and `Count.lean`. Reflect, Opening and OpeningCor were first read
with `sorry` bodies; their public statements were compared again at the end ("Final state").

Build and axioms: see "Final state" at the end of this file.

## Verdicts

| file | verdict |
|---|---|
| `Support.lean` | OK |
| `Triangular.lean` | OK |
| `Reflect.lean` | OK |
| `Prefix.lean` | OK |
| `Opening.lean` | OK with remarks (R1, R2) |
| `OpeningCor.lean` | OK with remark (R3) |
| `Growth.lean`, `Count.lean` (cleanups) | OK |

No statement problem found. No gap or error found in the TeX proofs of 580–754 and 1343–1344 [J].

## 1. Definitions

* `SupportedOn v a b` (`Support.lean`): `v i = 0` unless `a ≤ i + 1 ≤ b`; index `i` is TeX stage `i+1`,
  as in `Defs.lean`. "Supported on stages 2, …, r" is `SupportedOn v 2 r`, "the first five stages" is
  `SupportedOn v 1 5` (TeX 629). No off-by-one.
* `restrH v` sets the stage-1 entry to zero. A functional on `H = {x₁ = 0}` represented by its entries
  at stages `2, …, n` (TeX 630–632) is exactly such a row, and for a row `u` with `u₁ = 0` the product
  "`u A` on `H`" is `restrH (u ᵥ* A)`: for `x ∈ H`, `u (A x) = (u A) x = restrH (u A) · x`. Correct.
* `Annihilates v S`: `v ⬝ᵥ x = 0` for `x ∈ S`. Correct.
* `triWord A C (Z :: w) = Z * triWord A C w`, `triWord A C [] = 1`: the same order as `GTab.word`
  (`word (Z :: w) = letter Z * word w`), so `w η` is `Z₁ ⋯ Z_l η` in both. `triA` is `J` modulo `t^p`
  (`t^j ↦ t^(j+1)/(j+1)`), `triC` is multiplication by `t` modulo `t^p`, `triEta` the constant `1`,
  `triB` the functional `t^j ↦ 1/(j+1)`; `triA_mulVec`, `triC_mulVec`, `triB_dot` prove these
  readings [P]. `triC` is strictly lower triangular, hence lower triangular and not diagonal.
* `revMat n`: entry `(i, j)` is 1 iff `i = rev j`, so `Π e_j = e_(rev j) = e_(n+1-j)` in TeX numbering.
  `reflVec n v = v ∘ rev` = `Π v` (`reflVec_eq_mulVec` [P]).
* `GTab.refl T hD`: `Ã i j = A (rev j) (rev i)`, `c̃ i = 1 - c (rev i)`, `η̃ i = b (rev i)`,
  `b̃ i = η (rev i)`; these are the entries of `(Π Aᵀ Π, Π (I - C) Π, Π bᵀ, ηᵀ Π)` (eq:reflection,
  586–590), proved in `refl_matrices` [P]. `D(1)` is a hypothesis of the definition because it is what
  gives `Ã η̃ = C̃ η̃` (TeX 604–605); the TeX also assumes it.
* `reflAppend Z` multiplies an expression on the right by `A' = A` or `C' = I - C`;
  `reflWord (Z₁ ⋯ Z_l) = reflAppend Z₁ (⋯ (reflAppend Z_l [∅]))` is the expansion of
  `Z_l' ⋯ Z₁'`. Check: `Π (b Z₁ ⋯ Z_l)ᵀ = (Π Z_lᵀ Π) ⋯ (Π Z₁ᵀ Π) Π bᵀ`, with `Π Aᵀ Π = Ã` and
  `Π Cᵀ Π = I - C̃`; so the reflected column of the row `b Z₁ ⋯ Z_l` is `Z_l' ⋯ Z₁' η̃`, as defined
  (TeX 609–615). `reflExpr` is its linear extension. `col_reflExpr` [P] confirms it.

## 2. Public theorems against the TeX

| Lean | TeX | relation |
|---|---|---|
| `TriangularRemarkStatement`, `triangular_remark` | 1343–1344 | equal: for every `p`, `A` strictly lower, `C` lower triangular of size `p`, `A η = C η`, all caterpillar conditions `|w| ≤ p - 1`; `η = 1` (`triEta`) |
| `TriangularCountFailsStatement`, `triangular_count_fails` | 1344 ("none of the bounds above p") | instance: `thm:count`'s bounds fail for `p ≥ 5`. The full claim ("no bound above `p`") already follows from the remark statement, which exhibits size `p` |
| `tri_not_D1` | not in the TeX | extra (the example violates `D(1)`) |
| `GTab.refl` + `refl_matrices` | eq:reflection 586–590 | equal |
| `refl_D1` | 596–597, 606–607 | equal |
| `refl_hasOrder` | 594–596, 620–624 | equal (hypothesis `D(1)` built into `refl`) |
| `refl_isMinimal` | 624–625 | equal; same `n` by the type |
| `map_Ehat_refl`, `map_Fhat_refl` | 597–600 | equal, for every `k`; need no order conditions (correct: the TeX proof uses none) |
| `colPoly_reflExpr`, `rowPoly_reflExpr`, `col_reflExpr`, `row_reflExpr`, `reflExpr_mem_exprLE`, `reflExpr_reflExpr` | 600–601, 609–618 | the expression-level statements of "a row expression with polynomial `P(t)` gives a reflected column expression with polynomial `P(1-t)`" and of the converse |
| `prefix_eq_zero` | lem:prefix, first sentence (639) | more general: `1 ≤ r ≤ n` dropped; still true (docstring explains) and still the TeX's claim for `1 ≤ r ≤ n` |
| `prefix_surj` | 640 | equal for `r ≤ n` (every assignment at stages `2..r` attained = onto `K^(r-1)`); also true for `r > n` |
| `prefix_next`, `prefix_next_ne` | 640–641 | equal; `prefix_next` drops `r < n` (for `r ≥ n` the space is 0) |
| `prefix_eigen` | first paragraph of the proof (642–650) | equal; reused in `lem:opening` Step 2 |
| `prefix_col_eq_zero` | used at 696, 734 | derived (dimension count); correct |
| `IsMinimal.opening` | lem:opening 666–678 | equal (see below) |
| `IsMinimal.cor_g` | cor:g 722–725 | equal (see below) |
| `IsMinimal.five_stage_orth` | cor:five-stage-orthogonality 739–745 | equal (see below) |

Details.

* **`IsMinimal.opening`.** Hypotheses: minimal, `8 ≤ p`, `finrank (F j) + 1 = j` for `1 ≤ j ≤ 4`, as in
  the TeX. Conclusions: `5 ≤ n` (needed to name stages 4, 5); `ξ ≠ 0` with `c` at indices 3, 4
  (stages 4, 5) equal to `ξ`; `u₄` supported on stages `2..5` annihilating `F₄`, `u₃` on `2..4`
  annihilating `F₃`; each "unique up to a factor" is written as: every row with the same support and
  annihilation property is a multiple of it; the two moment identities for every `P` with `P(0) = 0`
  and the TeX's degree bounds, with `∫₀^ξ P = (J P)(ξ)`; `u₄ C = ξ u₄`. The rows are nonzero because
  `P = t` gives `u₄ C η = ξ ≠ 0`. The products are full products over all `n` stages; since
  `u₄`, `u₃` have first entry zero and `P(C) η ∈ H`, they equal the TeX's products on `H`, and
  `u₄ C = ξ u₄` on `K^n` is equivalent to the TeX's statement on `H` (`(u₄ C)₁ = u₄,₁ c₁ = 0`). Equal.
* **The node `ξ` in the corollaries.** Both take a scalar `ξ` with `T.c i = ξ` at index 3 (stage 4),
  plus all hypotheses of `lem:opening`. Under those hypotheses `n ≥ 10`, so this `ξ` exists, is
  unique, and by `opening` equals `c₅` and is the lemma's `ξ`. The example at the end of
  `RKShort_Examples/Round3.lean` feeds the `ξ` obtained from `opening` into `five_stage_orth` [P].
* **`cor_g`.** TeX: a nonzero `x ∈ E₃` vanishing on stages `1..5` has, up to a factor, polynomial
  `g = (ϑ²)'`. Lean: for every `P` with `deg P ≤ 3` and `x - P(C) η ∈ F₃` (a polynomial of `x`;
  unique by `lem:sep` since `2·3 ≤ p`), `P = a g` with `a ≠ 0`. Equal ("up to a factor" with a
  nonzero factor; the TeX proves `g ≠ 0`, last sentence of the proof).
* **`five_stage_orth`.** TeX: `v ∈ Ê_k` supported on the first five stages, with row polynomial `ω`,
  `k + 4 ≤ p - 1`. Lean: `SupportedOn v 1 5`, `deg ω ≤ k`, `v - b ω(C) ∈ F̂_k`, `k + 5 ≤ p`. The
  hypothesis `v ∈ Ê_k` was dropped because it is implied: `b ω(C) ∈ Ê_k` and `F̂_k ≤ Ê_k`. The pair
  `(deg ω ≤ k, v - b ω(C) ∈ F̂_k)` is equivalent to "`ω` is the row polynomial of an expression of
  `v` of length `≤ k`" (`row_sub_aeval_mem_Fhat` and `mem_Fhat_iff`, round 2), so when `2k > p - 1`
  (row polynomial not unique) the Lean statement covers every choice, as the TeX proof does. The
  conclusion `OrthTo (X * (X - C ξ)) 2 ω` unfolds to `⟨t (t - ξ) ω r⟩ = 0` for all `deg r ≤ 2`,
  which is the TeX's display (744) up to commutativity. Equal.
* **Coverage.** Every target of 580–754 and 1343–1344 has a Lean statement: eq:reflection,
  lem:reflection (all four sentences and the minimality remark of its proof), the claims of 629–634
  are definitions plus `F_apply_zero` (round 2), lem:prefix (three assertions), lem:opening (all
  conclusions), cor:g, cor:five-stage-orthogonality, and the remark 1343–1344. The intermediate
  identities eq:ab, eq:diag, eq:nu, eq:two are helper theorems in `Opening.lean`
  (`open_ab`, `open_diag`, `open_nu_A`, `open_nu_C`, `open_step3_alg`); I checked each of them for
  truth by hand (all true under their stated hypotheses; `open_step3_alg` is eq:two rewritten for the
  moments `s_k = k! a_k`, and its algebra matches TeX 708–713) [J].

## 3. Non-vacuity

`lean/RKShort_Examples/Round3.lean` (new, not imported by the library root) compiles [P]:

* `rk4` (classical 4-stage method of order 4, `classicalTab`): `HasOrder 4` from the 15 word columns
  of length `≤ 3` computed directly, `¬ HasOrder 5`, `D(1)`, and `IsMinimal 4` (from
  `HasOrder.count_even`, `p = 4`).
* Its reflection `R4 = rk4.refl rk4_D1` is computed entry by entry: `c̃ = (0, 1/2, 1/2, 1)`,
  `η̃ = (1/6, 1/3, 1/3, 1/6)`, `b̃ = 𝟙`, `Ã` with subdiagonal `(1, 1/2, 1/2)`; `Ã ≠ A` and `η̃ ≠ 𝟙`, so
  the reflection is a genuine generalized tableau with `η ≠ 𝟙`. Two of its order conditions
  (`AAA`: 1/24, `CAC`: 1/8) are checked directly from these entries, independently of
  `refl_hasOrder`, and agree with it. `refl_hasOrder`, `refl_D1`, `refl_isMinimal`, `refl_matrices`,
  `map_Ehat_refl`, `map_Fhat_refl` are applied, and `R4` is reflected a second time.
* `prefix_surj`, `prefix_eq_zero`, `prefix_next` are applied to `rk4`.
* `triangular_remark`, `triangular_count_fails`, `tri_not_D1` over `ℚ`; `triC 3` is not diagonal.

`lem:opening` and its corollaries cannot be instantiated in Lean cheaply (no minimal tableau of order
`≥ 8` is available in closed form with a Lean proof of minimality). Checks outside Lean:

* **Cooper–Verner (8, 11)** (coefficients in `figures/structure/rkstruct.py`, entries in `Q(√21)`;
  Butcher's and the TeX's order-8 bound make 11 stages minimal for order 8 [Q: TeX sec:eight]). Exact
  computation over `Q(√21)` [X]: all 255 caterpillar conditions of order 8 hold (positive control),
  one order-9 condition fails, `D(1)` holds. Forward end: `dim F_1..4 = 0, 1, 2, 4`, so the opening's
  hypothesis fails (`dim F₄ = 4`), and no nonzero row on stages `2..5` annihilates `F₄` (although
  `c₄ = c₅`). Reflected end: again `dim F_1..4 = 0, 1, 2, 4`; nevertheless the conclusions of
  `lem:opening` hold exactly: `c̃₄ = c̃₅ = ξ = 1/2 + √21/14`, `u₄` and `u₃` exist and are unique up to
  a factor, `u₄ C = ξ u₄`, `u₄ C^k η ∝ ξ^k` (`k ≤ 4`), `u₃ C^k η ∝ ξ^(k+1)/(k+1)` (`k ≤ 3`); every
  nonzero `x ∈ E₃` vanishing on stages `1..5` has polynomial proportional to `g = (ϑ²)'` (`cor:g`);
  and for the rows of `Ê₃` supported on stages `1..5` (a nonzero space), `⟨ω ϑ t^a⟩ = 0` for
  `a = 0, 1, 2` (`cor:five-stage-orthogonality`).
* **Khashin's (9, 13) method** (`data/khashin13_order9_refined_S1.txt`) and **Stepanov's (10, 15)
  method** (`data/stepanov15_order10.txt`), 200-digit arithmetic [N]. At the reflected end of both,
  `dim F_1..4 = 0, 1, 2, 3` (smallest kept singular value ≥ 1e-3, next ≤ 1e-200): the hypotheses
  of `lem:opening` are met (given that 13 and 15 stages are minimal for orders 9 and 10 [Q: TeX
  sections on orders 9, 10, `stage_bounds.md`]). There `c₄ - c₅` is below 1e-200, `u₄`, `u₃` are
  unique up to a factor (next singular value ≥ 1e-3), and the moment identities and `u₄ C = ξ u₄`
  hold to about 1e-200. At the forward ends `dim F₄ = 4` (`c₄ ≠ c₅` there). This matches TeX 1346
  ("Stepanov's method has `dim F₄ = 4` at one end").

So the hypotheses of `lem:opening` are satisfiable (numerical evidence [N]), and its conclusions hold
on the examples [X], [N]. The computations were throwaway scripts (deleted); they follow the
definitions directly: `F_ℓ` spanned by the columns `w μ_j η`, `j ≥ 2`, `|w| + j ≤ ℓ`; reflection by
eq:reflection; ranks by exact nullspaces over `QQ<√21>` (sympy `DomainMatrix`) or by singular values.

## 4. Remarks (notes only; nothing to fix for correctness)

* **R1 (Opening, hypothesis stronger than needed).** Under minimality, `F_j < F_(j+1)` for
  `j ≤ p - 2` (`F_ne_F_succ`), so `dim F₄ = 3` alone implies `dim F_j = j - 1` for `j ≤ 4`. The
  hypothesis `hdim` could be `finrank K (T.F 4) = 3`. It matches the TeX as written, so no change is
  needed.
* **R2 (Opening helpers).** `open_step1` assumes `8 ≤ p` but its proof needs only `6 ≤ p` (`lem:sep`
  at `ℓ = 3`). The degree bound `deg P ≤ 4` in the `u₄` identity is not needed (the blueprint notes
  this: `u₄ C^k η = ξ^(k-1) u₄ C η` for every `k`); it is the TeX's statement.
* **R3 (OpeningCor).** `cor_g` and `five_stage_orth` restate all hypotheses of `lem:opening` and fix
  `ξ` through `c₄`; this is the clean choice (the rows `u₃`, `u₄` are determined only up to a factor),
  and the module docstring explains it.
* `Triangular.lean`: helper names start with `refl_` (`refl_coeff_polyJ_zero`, `refl_sum_shift`, ...)
  although the file is not about reflection; harmless (shared part prefix). Docstrings accurate.
* `Reflect.lean`: the `[CharZero K]` hypotheses are needed for the polynomial statements (blueprint's
  characteristic-2 example); `map_Ehat_refl` and `col_reflExpr` correctly have none.
* Growth/Count cleanups: `cnt_F_mono`, `cnt_Fhat_mono` are gone and no file refers to them; the
  replacements `pair_F_mono`, `pair_Fhat_mono` (`Pair.lean`) have the same statements. The new
  docstring of `IsMinimal.order5` is accurate (`order5` is the case `p = 5` of `count_odd`, and
  `order5_dims` exists).

## Final state

Last sync 2026-12-16 about 22:45 (+03): workstation copy equal to the local tree (md5 of
`RKShort.lean`, every `RKShort/*.lean`, `RKShort/Algebra/*.lean`, `RKShort_Examples/Round3.lean`).

* Public statements of all six round-3 files unchanged between my first and last reading (scripted
  comparison of every `theorem`/`def` signature; new helpers only).
* No `sorry`, `axiom`, `native_decide`, `implemented_by`, `unsafe`, `skipKernelTC` in `RKShort/`.
* `lake build RKShort` **fails**: `RKShort/OpeningCor.lean:86:56: No goals to be solved` (the
  OpeningCor proofs were landing while I checked; local file dated 22:33). Hence the last build of
  `RKShort_Examples/Round3.lean` stopped at the missing `OpeningCor.olean`.
* Previous build (22:35, OpeningCor still with 10 `sorry` bodies, everything else final): `lake build
  RKShort` EXIT=0 and `Round3.lean` EXIT=0, with `#print axioms` = `[propext, Classical.choice,
  Quot.sound]` for `rk4_hasOrder`, `rk4_D1`, `rk4_isMinimal`, `R4_A`, `R4_AAA`, `R4_CAC`,
  `R4_hasOrder`, `R4_D1`, `R4_isMinimal`, `triangular_remark`, `triangular_count_fails`,
  `IsMinimal.prefix_surj`, `IsMinimal.opening`; `cor_g`, `five_stage_orth` then had `sorryAx`.
  Round3.lean uses only the frozen statements, so once OpeningCor builds, rerun it: its
  `#print axioms` lines cover the two corollaries.
