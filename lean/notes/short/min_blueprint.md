# Blueprint, part min: minimal generalized tableaux (item 9 of PLAN.md)

TeX: `writeup/proof/short_proofs.tex` (working-tree version of 2026-12-16), lines 318–414.
Files: `lean/RKShort/Delete.lean` (stage deletion, change of coordinates), `lean/RKShort/Minimal.lean`
(existence, minimality facts, `lem:min`, `cor:common-eigenvectors`, `eq:second-stage`).
Helper prefix `min_`. Imports only `RKShort.Defs` (frozen).

Status (2026-12-16): phase 2 done. Statements accepted by the supervisor and unchanged. Both modules
build (`lake build RKShort.Delete`, `lake build RKShort.Minimal`), no `sorry`; `#print axioms` of all 20
public theorems gives `[propext, Classical.choice, Quot.sound]`. Helpers added in `Delete.lean`:
`min_delete_letter`, `min_delete_word`, `min_word_row_zero`, `min_word_col_zero`,
`min_delete_dot_split`; in `Minimal.lean`: `min_A_mulVec_second`, `min_A_mulVec_first`.

Conventions as in `Defs.lean`: stages `Fin n`, 0-based (TeX stage 1 = `⟨0,_⟩`, stage 2 = `⟨1,_⟩`,
stage n = `⟨n-1,_⟩`); row times column `v ⬝ᵥ x`; `M *ᵥ x`, `v ᵥ* M`.

## 1. Design

### Stage deletion (`Delete.lean`)

`GTab.delete (T : GTab K (n+1)) (j : Fin (n+1)) (h : ∀ i : Fin n, T.A (j.succAbove i) j * T.η j = 0)
: GTab K n` keeps rows and columns `j.succAbove i`:
`A' = T.A.submatrix j.succAbove j.succAbove`, `c' = T.c ∘ j.succAbove`, `η' = T.η ∘ j.succAbove`,
`b' = T.b ∘ j.succAbove`.

* `strictLower`: `Fin.strictMono_succAbove` (monotone).
* `eta`: `(A' η')_i = (A η)_{sa i} − A_{sa i, j} η_j` (`Fin.sum_univ_succAbove`), and the hypothesis
  `h` kills the lost term. `h` holds in situation (i) `η j = 0` (`min_delete_h_of_eta`) and (ii)
  column `j` of `A` zero (`min_delete_h_of_col`). Both proof fields are proved in the skeleton.

Products (to prove):
* `min_delete_word`: if for every letter `Z`, word `w` and `i k : Fin n`,
  `letter Z (sa i) j * word w j (sa k) = 0`, then `(T.delete j h).word w = (T.word w).submatrix sa sa`
  (induction on `w`; `submatrix_one`, `submatrix_diagonal` with `Fin.succAbove_right_injective`;
  matrix product entry split at `j` by `Fin.sum_univ_succAbove`).
  In (i) the hypothesis holds because row `j` of every word is zero off the diagonal (row `j` of `A`
  is zero, `C` diagonal, induction); in (ii) because `letter Z (sa i) j = 0` (column `j` of `A` is
  zero; `C` diagonal and `sa i ≠ j`).
* `min_delete_dot_split`: for any `W`, `b`, `η`,
  `b ⬝ (W η) = b_j (W η)_j + (∑_i b_{sa i} W_{sa i, j}) η_j + (b∘sa) ⬝ (W.submatrix sa sa (η∘sa))`.
  In (i): `(W η)_j = 0` (row `j` of `W` off-diagonal zero, `η_j = 0`) and `η_j = 0`.
  In (ii): `b_j = 0` and `∑_i b_{sa i} W_{sa i, j} = (b W)_j − b_j W_{jj} = 0`, since row `b w` has
  entry `j` zero (column `j` of `A` zero, `C` diagonal, `b_j = 0`, induction).
* Public: `delete_dot_of_row` (i) and `delete_dot_of_col` (ii): `b' w η' = b w η` for all `w`.

### Change of coordinates (`Delete.lean`)

`GTab.conj T S (hS : IsUnit S.det) (hlow : S.IsLowerTriangular) (hC : S * T.C = T.C * S) : GTab K n`
with `A' = S * A * S⁻¹`, `c' = c`, `η' = S *ᵥ η`, `b' = b ᵥ* S⁻¹` (Mathlib `Matrix.inv`; lower
triangular is Mathlib's `Matrix.IsLowerTriangular` = `BlockTriangular · toDual`, i.e. `i < j → S i j = 0`).

* `strictLower`: `S⁻¹` is lower triangular (`blockTriangular_inv_of_blockTriangular`, via
  `invertibleOfIsUnitDet`); then entrywise, a term `S_ik A_kl S⁻¹_lj` with `i ≤ j` vanishes
  (`k > i`, or `k ≤ i ≤ l`, or `l < i ≤ j`). Proved in the skeleton.
* `eta`: `S A S⁻¹ S η = S A η = S C η = C S η`. Proved in the skeleton.
* `conj_word`: `word' w = S * word w * S⁻¹` (induction; `C = S C S⁻¹` from `hC`).
* `conj_dot_word`: `(b S⁻¹) ⬝ (S W S⁻¹ S η) = b ⬝ (W η)` (`dotProduct_mulVec`, `vecMul_vecMul`).
* The TeX's second form `(T⁻¹AT, C, T⁻¹η, bT)` (386–388) is `conj` applied to `S⁻¹`
  (`isUnit_nonsing_inv_det`, `min_inv_lower`, `S⁻¹` commutes with `C`, `nonsing_inv_nonsing_inv`).

`hasOrder_of_dot_eq` (proved): equal products for every word ⟹ same order conditions.

### Existence (`Minimal.lean`, proved)

`exists_isMinimal`: `Nat.find` on `∃ m, ∃ T' : GTab K m, T'.HasOrder p`.

### Minimality facts

* `IsMinimal.pos (hp : 1 ≤ p) : 0 < n`: for `n = 0`, `b ⬝ η = 0`, but the empty word needs
  `1/γ(τ_[]) = 1`.
* `IsMinimal.eta_first_ne`: write `n = m+1`; if `η 0 = 0`, delete stage 0 by (i) (row 0 of `A` is
  zero by `strictLower`); `hasOrder_of_dot_eq` gives a `GTab K m` of order `p`, contradicting
  `n ≤ m`.
* `IsMinimal.b_last_ne`: the same with stage `Fin.last m` and (ii) (column `last` of `A` zero).
* `c_first_mul_eta` (any tableau): component 0 of `A η = C η`, row 0 of `A` zero.
  `IsMinimal.c_first` (proved from the two above).

### `lem:min`

Orthogonality forms first (used by everything after):

* `eq_zero_of_orth_cols`: `u ⬝ (w η) = 0 ∀ w ⟹ u = 0`. By contradiction, as in the TeX:
  `P j := ∃ u ≠ 0, (∀ w, u ⬝ wη = 0) ∧ ∀ k : Fin n, j < k → u k = 0`; `j₀ := Nat.find`.
  Then `u_{j₀} ≠ 0` and `j₀ < n`. `u ᵥ* A` and `u ᵥ* C − c_{j₀} u` annihilate all `wη`
  (`A :: w`, `C :: w` are words) and vanish at `k ≥ j₀`, so by minimality of `j₀` both are zero.
  `S := updateRow 1 j₀ u`: lower triangular, `det S = u_{j₀}` (`det_of_isLowerTriangular`),
  `S C = C S` (from `u C = c_{j₀} u`). In `T.conj S …`: row `j₀` of `S A S⁻¹` is `(uA) S⁻¹ = 0`,
  entry `j₀` of `S η` is `u ⬝ η = 0`. Delete stage `j₀` by (i): a `GTab K (n−1)` of order `p`
  (`conj_dot_word`, `delete_dot_of_row`, `hasOrder_of_dot_eq`), contradicting minimality.
* `eq_zero_of_orth_rows`: dual. `Q j := ∃ x ≠ 0, (∀ w, (b w) ⬝ x = 0) ∧ ∀ k, k < j → x k = 0`,
  `j₀ := Nat.findGreatest Q n`; `A x = 0`, `C x = c_{j₀} x`; `S := updateCol 1 j₀ x`, conjugate by
  `S⁻¹`, so column `j₀` of `S⁻¹ A S` is `S⁻¹ A x = 0` and entry `j₀` of `b S` is `b ⬝ x = 0`;
  delete by (ii).
* `span_cols`, `span_rows` (the statements of `lem:min`): if the span is `< ⊤`,
  `Submodule.exists_le_ker_of_lt_top` gives a nonzero functional vanishing on it; its coefficient
  row `u i = f (Pi.single i 1)` contradicts the orthogonality form.

### `cor:common-eigenvectors`

`word w *ᵥ x = λ^r x` or `0` (induction), so `(b ᵥ* word w) ⬝ x = b ⬝ (word w x) = 0`; then
`eq_zero_of_orth_rows`. Rows: dual, `eq_zero_of_orth_cols`.

### `eq:second-stage`

* `two_le [CharZero K] (hp : 2 ≤ p) : 2 ≤ n`: `n ≥ 1` by `pos`; if `n = 1`, `c 0 = 0` so
  `C η = 0`, but `b C η = 1/γ(τ_[C]) = 1/2 ≠ 0`.
* `second_stage (hn : 2 ≤ n)`: component 1 of `A η = C η` with `A_{1k} = 0` for `k ≥ 1` gives
  `c₁ η₁ = A₁₀ η₀` (0-based). If `A₁₀ = 0`, then `c₁ η₁ = 0` and every nonempty word column
  vanishes at stages 0 and 1 (induction; `c₀ = 0`), so the row `u = η₁ e₀ − η₀ e₁` annihilates every
  `w η` (for `w = []`: `η₁ η₀ − η₀ η₁ = 0`); `eq_zero_of_orth_cols` gives `u = 0`, so `η₀ = 0`,
  contradicting `eta_first_ne`.
* `mu_two_second [CharZero K] (hn : 2 ≤ n)`: `(A C η)₁ = A₁₀ c₀ η₀ = 0`, so
  `(μ₂ η)₁ = −½ c₁² η₁`; nonzero because `c₁ η₁ ≠ 0` and `2 ≠ 0`.

## 2. Public statements

`Delete.lean` (any field):

| Lean | TeX |
|---|---|
| `delete T j h` (def) | 348–352, 382–389 |
| `delete_dot_of_row (hA : ∀ k, T.A j k = 0) (hη : T.η j = 0) w` | (i): 348–351, 382–384 |
| `delete_dot_of_col (hA : ∀ i, T.A i j = 0) (hb : T.b j = 0) w` | (ii): 351–352, 386–389 |
| `conj T S hS hlow hC` (def) | 373–378 |
| `conj_word`, `conj_dot_word` | 376–378 |
| `hasOrder_of_dot_eq` | 351, 377 |

`Minimal.lean`:

| Lean | TeX | char. |
|---|---|---|
| `exists_isMinimal (hT : T.HasOrder p) : ∃ m ≤ n, ∃ T' : GTab K m, T'.IsMinimal p` | 335–337 | any |
| `IsMinimal.pos (hp : 1 ≤ p) : 0 < n` | (implicit) | any |
| `IsMinimal.eta_first_ne (hn : 0 < n) : T.η ⟨0,hn⟩ ≠ 0` | 348–351 | any |
| `IsMinimal.b_last_ne (hn) : T.b ⟨n-1,_⟩ ≠ 0` | 351–352 | any |
| `c_first_mul_eta`, `IsMinimal.c_first : T.c ⟨0,hn⟩ = 0` | 353–354 | any |
| `IsMinimal.eq_zero_of_orth_cols`, `…_rows` | 356–390 (orthogonality form) | any |
| `IsMinimal.span_cols : span (range fun w => T.word w *ᵥ T.η) = ⊤`, `span_rows` | lem:min | any |
| `IsMinimal.col_eigen_eq_zero`, `row_eigen_eq_zero` | cor:common-eigenvectors | any |
| `IsMinimal.two_le (hp : 2 ≤ p) : 2 ≤ n` | (brief; not in TeX) | 0 |
| `IsMinimal.second_stage (hn : 2 ≤ n)` : `c₁η₁ = A₁₀η₀ ∧ A₁₀η₀ ≠ 0` | eq:second-stage | any |
| `IsMinimal.mu_two_second (hn : 2 ≤ n)` : `(μ₂η)₁ = −½c₁²η₁ ∧ ≠ 0` | eq:second-stage | 0 |

All use `T.IsMinimal p` as defined in `Defs.lean`.

### Weaker hypotheses that suffice (not used in the statements, by instruction)

* `eta_first_ne`, `b_last_ne`, `lem:min` and `cor:common-eigenvectors` use only `T.HasOrder p` and
  that no generalized tableau of order `p` has `n − 1` stages.
* `c_first` uses only `η₁ ≠ 0`; the identity `(μ₂η)₁ = −½c₁²η₁` holds for every generalized tableau
  with `n ≥ 2` (since `c₀ η₀ = 0` always); `two_le` and `mu_two_second` need only `(2 : K) ≠ 0`.
* `lem:min` needs no `CharZero`.

## 3. Gaps in the TeX

None found that affect correctness. Remarks:

* TeX 382–384 ("As for the first stage above, we can delete stage j"): the first-stage argument
  used that row 1 of `A` is zero and `η₁ = 0`; here the corresponding facts are row `j` of `TAT⁻¹`
  zero and `(Tη)_j = 0`, which the TeX states. Fine.
* TeX 371–375: strict lower triangularity of `TAT⁻¹` uses that `T⁻¹` is lower triangular (standard;
  stated implicitly).
* TeX 407–411 says `a₂₁ = 0` "would force every nonempty word column to vanish in its first two
  entries"; this also uses `c₂η₂ = a₂₁η₁ = 0` (for the column `Cη`) and `c₁ = 0`; then the columns
  span at most `n − 1` dimensions (`η` plus the vectors vanishing at stages 1, 2). Correct, slightly
  compressed.
* `n ≥ 2` (needed for eq:second-stage to say anything) is not derived in the TeX; it follows for
  `p ≥ 2` (`two_le`).
* In `lem:min` the TeX derives `uA = 0`; with the deletion of situation (i) this is needed (row `j` of
  `TAT⁻¹` is `uAT⁻¹`). (Deletion would also work from `u ⬝ wη = 0` for all `w` alone, without `uA = 0`,
  but only on the column side; on the row side `Ax = 0` is needed to keep `Aη = Cη`.)
