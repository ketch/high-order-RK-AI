# Blueprint, part two (round 5; item 20, part): lem:onestep and lem:two

Files: `lean/RKShort/OneStep.lean` (lem:onestep and the row/column helpers), `lean/RKShort/TwoAlg.lean`
(the scalar algebra of lem:two), `lean/RKShort/Two.lean` (lem:two). Helper prefix `two_`. TeX: `writeup/proof/short_proofs.tex` 1151–1316 (working-tree version of 2026-12-16).
Imports: `RKShort.Situation` (frozen), `RKShort.Algebra.Differentiation`.

**Status (2026-12-16):** statements accepted and frozen by the supervisor; all proofs done, no `sorry`,
no forbidden constructs, no linter warnings in these files. `lake build RKShort.Two` EXIT=0.
`#print axioms` of `Sit.onestep` and `Sit.two`: `[propext, Classical.choice, Quot.sound]`. About
480 + 240 + 700 Lean lines. `RKShort.TwoAlg` (imported by `Two`) is new and not yet in the root
`lean/RKShort.lean`.

Changes to helper statements in the proof phase (public statements unchanged): `TwoSupp`,
`two_annih_A/D`, `two_supp_A/D` moved to `OneStep.lean` (used in `two_rows_zero`); new helpers
`twoRestr`, `two_restr_at/inj/surj`, `two_exists_of_inj`, `two_restrFrom_sub_smul`,
`two_vecMul_D(_apply)` (OneStep), `two_restrFrom_smul`, `two_mom_smul/add/succ` (Two);
`two_row_exists` now returns "nonzero at `e`, zero after `e`" instead of "entry 1, zeros between";
unused hypotheses dropped from `two_shift` (`r` relevant), `two_quad_alg` (`j + 1 - θ ≠ 0`) and
`two_step3` (`r_2 (D - ξ) = θ R_1`, `j + 1 - θ ≠ 0`; Step 3 only needs `eq:rec`).

## Conventions

* Everything is about an arbitrary `S : Sit K n`. Indices are 0-based; the relevant stages are the
  indices `i ≥ S.s0`; "the first `m` relevant stages" are the indices `s0, …, s0 + m - 1`.
* `RestrictsIso s0 m V` (OneStep.lean): every assignment of values at the indices
  `s0 ≤ i < s0 + m` is attained by exactly one column of `V`.
* `S.TwoSupp u t`: `u` is zero before `s0` (a row on the relevant stages) and at the indices `≥ t`.
  "Ends at `e`" = `TwoSupp u (e + 1)` and `∃ i, i = e ∧ u i ≠ 0`.
* `u A` on the relevant stages is `restrFrom s0 (u ᵥ* A)`; `u (D - χ)` is
  `u ᵥ* (diagonal d - χ • 1)`.
* Moments instead of `ν_j`: `S.twoMom r j = r ⬝ᵥ (diagonal d ^ j *ᵥ z)` (`= j! ν_j(r)`).
  With `s_j = twoMom r_1 j` (`= j! a_j`): `eq:shift` is `twoMom r (j+1) = (j+1) twoMom (rA) j`
  (`1 ≤ j ≤ k`, `r ⟂ F_{k+1}`); `eq:rec` is `(j + 1 - θ) s_j = ξ j s_{j-1}` (`2 ≤ j ≤ k`);
  `eq:quad` (moment form) is
  `(j+1) j λ s_{j-1} - χ j (j-1) λ s_{j-2} = β j s_{j-1} + γ s_j` (`j = 3, 4, 5`);
  `eq:three` is `s_j = c ξ^(j+2)/((j+1)(j+2))`, `twoMom r_2 j = c ξ^(j+1)/(j+1)`,
  `twoMom r_3 j = c ξ^j` (`1 ≤ j ≤ k`, `c ≠ 0`).
* `N = s0 + m`, `m = dim F_k`: the TeX's stage `m + i` (TeX's `m` = last of the first `dim F_k`
  relevant stages) is index `N + i - 1`.

## Public statements

1. `RestrictsIso` (def, above).
2. `Sit.OneStepStatement S` / `Sit.onestep S` (lem:onestep, TeX 1183–1197):
   `∀ k, 2 ≤ k → k + 1 ≤ S.p → finrank (F (k+1)) = finrank (F k) + 1 →`
   `RestrictsIso S.s0 (finrank (F k)) (F k) ∧ RestrictsIso S.s0 (finrank (F k) + 1) (F (k+1)) ∧`
   `S.s0 + finrank (F k) + 1 ≤ n`.
   Why this form: it is what lem:two uses (TeX 1203–1205, "determined by its entries … where it
   takes all values"): existence gives the columns `y_l` of Step 1 and the rows `r_i`, uniqueness
   gives "a column vanishing there is zero"; it avoids `Fin m` reindexing; with the index bound it is
   equivalent to bijectivity of `y ↦ (y_{s0}, …, y_{s0+m-1})`. No `CharZero` needed.
3. `Sit.TwoStatement S` / `Sit.two S` (lem:two, TeX 1199–1316), `[CharZero K]`:
   `∀ k, 5 ≤ k → k + 5 ≤ S.p → finrank (F k) + 2 ≤ finrank (F (k+1))`.

## Plan: lem:onestep (no pivots)

Let `d = dim F_k`. `T` = largest `t ≤ n` such that some `y* ∈ F_{k+1} \ F_k` vanishes at all indices
`< t` (`Nat.findGreatest`; `t = 0` works since the dimensions differ; `T < n`).

| lemma | content |
|---|---|
| `two_sup_span` | `F_{k+1} = F_k + K y*` (dimension count) |
| `two_rows_zero` | TeX's `W = 0` (1193–1195): rows on the relevant stages, zero at indices `≥ T`, orthogonal to `F_k`, are zero — induction on the end `t ≤ T`: `u A`, `u (D - d_t)` end earlier, then fact (b) (`F_2 ⊆ F_k`, `k ≥ 2`) |
| `two_surj_of_rows` | duality (copy of `six_surj_of_rows` for an arbitrary index set): `F_k` takes all values at `s0 ≤ i < T` |
| `two_le_finrank_of_surj` | so `T - s0 ≤ d` |
| `two_tail_zero` | TeX 1189–1191, 1196: no nonzero `y ∈ F_k` vanishes before `T` — take the largest `U ≥ T` with such a `y` (so `y_U ≠ 0`); `A y`, `(D - d_U) y ∈ F_{k+1}` vanish at indices `≤ U`, not both zero by fact (a) (`k + 1 ≤ p`); either one is in `F_k` (contradicts `U`) or not (contradicts `T`) |
| `two_finrank_le_of_inj` | so `d ≤ T - s0`; hence `T = s0 + d` |
| `two_restrictsIso_of` | `F_k`: existence + injectivity; `F_{k+1}` on `s0 ≤ i ≤ T`: injective (a column vanishing there is in `F_k` by maximality of `T`, then zero by `two_tail_zero`), surjective by counting (`d + 1` both sides) |

Small helpers: `two_restrictsIso_eq_zero`, `two_restrFrom_dot`, `two_restrFrom_of`, `Sit.two_F_le`,
`Sit.two_z_irrel` (`(D^j z)_i = 0` for `i < s0`, `j ≥ 1`: from `δ ∈ F_1`, `F_irrel` and row 0 of
`A` being zero, `d_0 z_0 = 0`), `Sit.two_vecMul_A`, `Sit.two_mulVec_A` (support under `A`).

## Plan: lem:two (one lemma per Step)

Suppose `dim F_{k+1} = dim F_k + 1` (growth gives `>`); `onestep` gives both `RestrictsIso`.

| lemma | TeX | content |
|---|---|---|
| `two_n_ge` | 1205–1206 | `N + 4 ≤ n` from fact (d): `relAnn s0 F_{k+1}` injects into the functions on the indices `> N` (`two_mem_relAnn`, `two_zero_below`, `two_finrank_le_of_inj`) |
| `two_row_exists` | 1207–1212 | rows `r_1` (ends at `N`, `⟂ F_k`), `r_2, r_3, r_4` (end at `N+1, N+2, N+3`, `⟂ F_{k+1}`), with entry 1 at the end and zeros between `N` and the end |
| `two_peel`, `two_zero_below`, `two_supp_A`, `two_supp_D`, `two_annih_A`, `two_annih_D` | eq:ladder 1213–1217 | `r_i A`, `r_i (D - d_e)` end earlier and are `⟂ F_k`; peeling off the rows that end at `N + j` and `two_zero_below` give the combinations |
| `two_shift`, `two_mom_sub` | eq:shift 1236–1240 | moment identities (uses `resid`, `two_z_irrel`) |
| `two_jordan`, `two_step1` | Step 1, 1242–1248 | `y_l = D^l z - f_l` (`f_l ∈ F_k` agreeing on `s0 ≤ i < N`); two columns in `F_{k+1}` vanishing up to `N` are zero; `two_jordan` gives `y_{l+1} = 0`, contradicting `pow_notMem` |
| `two_step2`, `two_rec_alg` | Step 2, 1250–1254 | `α ≠ 0` (else `θ s_2 = θ s_3 = 0`, `θ = 0`, fact (b) kills `r_2`); `R_1 := r_2 A`; eq:rec; `ξ ≠ 0`, `s_j ≠ 0` (`2 ≤ j ≤ k`), `j + 1 - θ ≠ 0` (`3 ≤ j ≤ k`) |
| `two_step3`, `two_quad_alg` | Step 3, 1256–1282 | eq:quad for `j = 3,4,5`; `λ ≠ 0` by fact (b); `χ = ξ`, `γ = 0`, `β = λ(1+θ)`; entry `N+1` gives `β = 0`, so `θ = -1`; `R_3 := (r_3 - μ r_2)/λ` |
| `two_three_alg` | Step 4, 1284–1290 | eq:three with `c = 6 s_1/ξ³ ≠ 0` |
| `two_step5`, `two_step5_alg`, `two_aeval_of_mom`, `two_eval_sum`, `two_deriv_sum` | Step 5, 1292–1315 | `R_4 := r_4 - μ R_3 - μ' r_2`, `R_4 A = λ R_3`, `R_4 (D - χ) = β R_3 + γ r_2 + ε R_1`; `γ = ε = 0`; `differentiation` with `u = c⁻¹ R_3`, `v = c⁻¹ R_4` gives `λ = β = 0`; fact (b) kills `R_4` |
| `Sit.two` | | assembles the above |

## Algebra checked [X] (sympy, 2026-12-16)

* eq:quad follows from the Step 3 identity and eq:rec (difference simplifies to 0). Coefficients of
  `ξ·(LHS - RHS)` in `j`: `j²: -λ(χ - ξ)`; `j: -βξ + 2χλθ - χλ - λθξ + 2λξ`; constant
  `βθξ - βξ - χλθ² + χλθ - γξ² - λθξ + λξ`. With `λ = 0`: `β = γ = 0`; with `χ = ξ`:
  `β = λ(1 + θ)` and then `γ = 0`. As in the TeX.
* eq:three values satisfy eq:rec with `θ = -1`, `r_2 A = r_1`, `r_2(D - ξ) = -r_1`, `r_3 A = r_2`,
  `r_3 D = ξ r_3` (moment form, `j = 1..6`).
* Step 5: with the eq:three moments, `E_4 - 2ξE_3 + ξ²E_2 = -c ξ⁵ (εξ + 2γ)/60` and
  `E_5 - 2ξE_4 + ξ²E_3 = -c ξ⁶ (3εξ + 7γ)/420`; determinant `7ξ - 6ξ = ξ ≠ 0`, so `γ = ε = 0`.
  So the weighted-pairing (Hankel) argument of the TeX is replaced by these two equations.

## Gaps in the TeX

None found. Remarks (no errors):

* lem:onestep: the hypotheses `F_k ≠ 0` and `k ≤ p - 2` are not needed (the proof uses fact (a),
  valid for `k ≤ p - 1`, and fact (b) through `F_2 ⊆ F_k`). With `F_k = 0` the TeX's `τ` does not
  exist, but the statement still holds; the pivot-free proof covers it.
* eq:shift (TeX 1236) uses `rA` as a functional on the relevant stages; in situations (i), (ii) this
  needs `(D^j z)_1 = 0` for `j ≥ 1`, which the TeX gets from `d_1 = 0` (TeX 1166). `Sit` does not
  record `d_1 = 0`; the Lean proof derives `d_1 z_1 = 0` from `δ ∈ F_1` (`two_z_irrel`).
