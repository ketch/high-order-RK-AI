# Independent check, round 1: statement fidelity and non-vacuity

Date 2026-12-16. Checker: a fresh agent that wrote none of the code. TeX: working-tree
`writeup/proof/short_proofs.tex` (lines 1–475 and 756–930 read). Code read before the blueprints.
Labels: [P] checked by the Lean compiler; [X] exact computation (sympy over ℚ); [J] judgment by
reading.

Proof bodies were still changing during the check. At the last sync, `Defs`, `Poly`, `Normalize`,
`Residual`, `Cut`, `Bridge`, `Orth` had no `sorry`; `Differentiation`, `Order8`, `AngReal` had one
each, `Order9` three. Every module built (`lake build`, EXIT=0). Public statements were compared at
the start and at the end of the check: none changed. One helper changed: `alg_orth_low_eq_zero` is
now stated for `k = 2` only (it was for all `k`); it is a helper, so this is not a problem.

## Verdicts

| file | verdict |
|---|---|
| `Poly.lean` | OK |
| `Defs.lean` | OK with remarks (R1, R2) |
| `Normalize.lean` | OK |
| `Residual.lean` | OK |
| `Cut.lean` | OK |
| `Bridge.lean` | OK |
| `Algebra/Differentiation.lean` | OK |
| `Algebra/Orth.lean` | OK |
| `Algebra/Order8.lean` | OK with remark (R3) |
| `Algebra/Order9.lean` | OK with remark (R3) |
| `Algebra/AngReal.lean` | OK |

No statement problem found: every public statement is equivalent to its TeX source, or stronger
(it holds for every generalized tableau rather than only a minimal one) [J].

## 1. Definitions (TeX 154–346, 419–431)

* `ang` = Σ aₖ/(k+1) = ⟨f⟩ (TeX 425); `Jstar P = ⟨P⟩ − J P` = ∫ₜ¹ P (TeX 428), with `RK.polyJ` the
  term-by-term J; `wt01 = X(1−X)`; `OrthTo w k f` = ⟨w f r⟩ = 0 for all r with deg r ≤ k. All
  correct [J]. `RK.catMom 1 k = k!/(k+2)! = ⟨tᵏ(1−t)⟩`, so `alg_ang_wt01` is correct as stated [J].
* `tau` (TeX 162–166): `tau [] = leaf`; `A :: w` puts a new root above `tau w`; `C :: w` adds a
  leaf at the root of `tau w`. The orientation is right: `word (Z :: w) = letter Z * word w`, so
  `T.word w *ᵥ η` is w𝟙 with the leftmost letter applied last. Examples (TeX 173–174):
  `tau [A, C]` = `node [node [leaf]]`, the 3-vertex chain with γ = 3·2·1 = 6, and `tau [C, A]` =
  `node [leaf, leaf]`, the bush with γ = 3. Both match [J]; the `rk4` example computes
  b A C 𝟙 = 1/6 and b C A 𝟙 = 1/3 against these γ values [P].
* `GTab` (TeX 320–324 without the order conditions): `A` strictly lower triangular
  (`RK.StrictLower`: `i ≤ j → A i j = 0`), `C = diagonal c` with `c` free, `A η = C η`, row `b`.
  `HasOrder p`: `b ⬝ᵥ (word w *ᵥ η) = 1/γ(τ_w)` for `w.length + 1 ≤ p`, the same as |w| ≤ p−1 for
  p ≥ 1 [J]. `HasOrder` is not trivially satisfiable: `rk4` fails `HasOrder 5` [P].
* `mu j = A C^(j−1) − (1/j) C^j` (TeX 187), `muHat j = C^(j−1) A − (1/j)(I − C^j)` (TeX 216).
  Correct for j ≥ 1. All uses have j ≥ 2 (`F`) or j ≥ 1 (`Fhat`, `mu_one_eta`) [J].
* `E ℓ`: |w| ≤ ℓ. `F ℓ`: j ≥ 2, |w| + j ≤ ℓ, column `(word w * mu j) *ᵥ η` = w μⱼ η. `Ehat k`:
  |w| ≤ k, row `b ᵥ* word w`. `Fhat k`: j ≥ 1, j + |w| ≤ k, row `b ᵥ* (muHat j * word w)` = b μ̂ⱼ w.
  All index ranges agree with TeX 254–255 and 281–282, and η replaces 𝟙 as in TeX 339–341. No
  off-by-one [J].
* `IsMinimal p` agrees with TeX 335–337: it holds over the same `K`, for all `m` and all
  `GTab K m` [J]. `classicalTab`: `c = M𝟙`, `η = 𝟙`, as in TeX 156–158 and 326 [J].
* R1 (remark): `HasOrder 0` holds for every tableau, and `IsMinimal 0` holds only for `n = 0`.
  Neither is used at p = 0. This is harmless.
* R2 (remark): the docstring of `HasOrder` explains why it writes `w.length + 1 ≤ p` instead of
  `|w| ≤ p − 1`, and the explanation is accurate.

## 2. Public theorems

* **Normalize** (TeX 177–182). `classicalTab_word_first`: the first entry of every nonempty word
  column is 0. `normB_dot_one`, `normB_dot_word`, and `classicalTab_normB_hasOrder` (if every
  condition with a nonempty word and |w| ≤ p−1 holds, then the normalized row gives `HasOrder p`)
  are equivalent to the TeX. One hypothesis is not in the TeX: `hs : 0 < s`. It is needed to name
  stage 1, and the TeX assumes it implicitly. Any field, as in the TeX (no characteristic is
  needed) [J].
* **Residual.** `hasOrder_iff_rewrite` matches eq. `caterpillar-rewrite` (TeX 194–198): the
  bushy conditions for r + 1 ≤ p, and b w μⱼ η = 0 for j ≥ 2 and |w| + j + 1 ≤ p. It is an iff,
  for any η with Aη = Cη, assuming `[CharZero K]`. This is equivalent to the TeX (TeX 200–209
  argues both directions). `row_residual` is TeX 218–219 (j ≥ 1, j + |w| ≤ p−1). The γ lemmas
  `base_gamma_ratio` and `base_gamma_rowpair` agree with TeX 201–205 and 219–222 (r = |w|+1) [J].
  `mu_one_eta` is TeX 190.
* **Cut.** The spanning claims `E_eq_F_sup` and `Ehat_eq_Fhat_sup` agree with TeX 258–259 and
  285–286, written as equalities. They hold for any field and need no order conditions (checked by
  hand: for j = 1 the residual vanishes by Aη = Cη, and when 1/j = 0 the reduction is still
  valid). `A/C_mulVec_mem_F` is TeX 260. Its row version `vecMul_*_mem_Fhat` is not stated in the
  TeX, but Table `tab:rows` uses it, and it is true. `Ehat_orth_F` and `Fhat_orth_E` give the
  orthogonality for k + ℓ ≤ p−1 (TeX 305–307). The index sums are correct: |u| + |w| + j ≤ k + ℓ,
  and j + |u| + |w| ≤ k + ℓ. `cut_E` and `cut_F` are eq. `cut-bounds`, with n in place of s.
  They hold for every generalized tableau of order p, which is stronger than the TeX needs and
  includes the classical case s [J].
* **Bridge.** `hasOrder_classicalTab_iff`: `HasOrder p ↔ RK.MCaterpillarOrder M b p`, for any field.
  This is true. Every `IsCat` tree is some `tau w` up to the order of children, and `mEw` and γ do
  not change when children are reordered. Also `order (tau w) = |w| + 1` (`order_tau`, proved) [J].
  `classicalTab_word_mulVec_one` and `spine_eq_tau` are correct (checked by unfolding) [J].
* **Differentiation** (TeX 803–820). D = `diagonal d`. "P ∈ t²ℙ₂" becomes `natDegree ≤ 4 ∧ X² ∣ P`.
  P(D) is `aeval`. The hypotheses, the quantifier order (κ and ρ universally quantified, fixed
  before P) and the conclusion κ = ρ = 0 match the TeX. The statement holds for any field. A hand
  check of the TeX proof finds no use of the characteristic. The Jordan-chain step needs u ≠ 0,
  which follows from P = t² and ξ ≠ 0, as the blueprint notes [J].
* **Orth.** `pi3` and `pi4` are TeX 891–893. They satisfy the TeX facts: π₃ ⟂ ℙ₂, π₄ ⟂ ℙ₃,
  π₃ = (t−½)(t²−t+1/7), π₃(1−t) = −π₃(t), res(π₃, π₄) = 1/29042496 ≠ 0, π₃(0) = −1/14 [X].
  `pi3_unique` and `quartic_eq_pi4_add` are correct for characteristic 0 [J].
* **Order8.** `Order8ClosingStatement` assumes both cubics of TeX 776–789 (the second is already
  transformed by π₃(1−t) = −π₃(t)) and concludes `False`. This is a faithful polynomial form of the
  closing step. The derivation from the tableau is planned for item 16 [J]. The ideal generated by
  the six orthogonality equations is (1) over ℚ, so the statement is true for every field of
  characteristic 0 [X].
* **Order9.** `QuarticFactStatement` is the "fact" of TeX 895–896. `Order9CaseA76Statement` is
  TeX 901, and `Order9CaseC67Statement` is TeX 909–911. The Gröbner bases over ℚ are [1] for
  case A76 and case C67 with both hypotheses [X].
* **AngReal**: `ang f = ∫₀¹ f`. Correct [J].

## 3. Non-vacuity: `lean/RKShort_Examples/Round1.lean` (compiles, EXIT=0)

The example file imports `RKShort.{Cut, Normalize, Bridge, Algebra.Order8, Algebra.Order9,
Algebra.Differentiation}`. The axiom output for the following is
`[propext, Classical.choice, Quot.sound]`, so they do not depend on any library `sorry` [P]:

* `rk4_hasOrder`: the classical 4-stage method over ℚ (`classicalTab`) has `HasOrder 4`, by direct
  computation on all 15 words of length ≤ 3.
* `rk4_not_hasOrder5`: b c⁴ = 5/24 ≠ 1/5, so `HasOrder` is not vacuous.
* `rk4_col_residual_direct`: b C μ₂ 𝟙 = 0, computed directly.
* `b7_not_hasOrder`, `b7_nonempty`: the row (7/6, 1/3, 1/3, 1/6) fails b𝟙 = 1 but satisfies
  every nonempty condition of order 4.
* `g3_orth`: the nonzero cubic 14t³ − 21t² + 9t − 1 satisfies `OrthTo wt01 2`, proved from the
  definition of `ang`. `g3_eq_pi3`: this cubic is 14 π₃.

The file also applies the library theorems to `rk4` or `b7`: `col_residual`,
`hasOrder_iff_rewrite`, `row_residual`, `cut_E`, `cut_F`, `hasOrder_classicalTab_iff`,
`classicalTab_normB_hasOrder` (normalizing `b7` gives `HasOrder 4`), and `pi3_orth`. All of these
typecheck [P].

The hypotheses of `DifferentiationStatement` are satisfiable: take n = 1, d = (ξ), z = (1),
u = (1), v = 0, κ = χ = ρ = 0. This instance was checked by hand only [J]. Mathlib has no lemma
for `aeval` of a diagonal matrix, so it was not written in Lean.

## 4. Notes (not statement problems)

* **R3: redundant hypotheses** [X]. In `Order8ClosingStatement`, each of the two hypotheses alone
  already generates the unit ideal over ℚ. The same holds for the first hypothesis of
  `Order9CaseA76Statement`. In `Order9CaseC67Statement` the first hypothesis alone does not, so both
  are needed there. This matters for the TeX at order 8 (lines 784–794): the reflected
  factorization is not needed. If (t−ξ)(t−ξ′)(t−(1+ξ′)/2) = π₃, then π₃ has simple roots, and
  ξ′ ≠ 1 makes ξ′ and (1+ξ′)/2 distinct, so both are roots of π₃. But
  res_x(π₃(x), π₃((1+x)/2)) = 25/9834496 ≠ 0 [X]. Numerically, the roots 0.173, 0.5 and 0.827
  are mapped by x ↦ (1+x)/2 to 0.586, 0.75 and 0.914, none of which is a root [N]. So TeX 784–794
  could be shortened. This is an option for the author, not an error. The Lean statements follow
  the TeX's route, which is correct.
* Docstrings: accurate. The `mu` docstring correctly says that `mu 0 = A`. The `Cut` header says
  "any field" for the spanning claims, which is true.
* Dead code: `Jstar` and `IsMinimal` are not used yet in round 1. They are intended for later
  items. `alg_q` is a helper `def` in `Orth.lean`, not part of the frozen interface.
* TeX wording (also noted in the base blueprint): TeX 83 and 157 say "b its row with row
  polynomials". This reads as garbled.
