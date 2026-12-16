# Blueprint, part cnt: `lem:growth`, `lem:end`, the order-5 bound, `thm:count` (items 10–11 of PLAN.md)

TeX: `writeup/proof/short_proofs.tex` (working-tree version of 2026-12-16), lines 475–578 (context 154–578).
Files: `lean/RKShort/Growth.lean`, `lean/RKShort/End.lean`, `lean/RKShort/Count.lean`. Helper prefix `cnt_`.
Imports: round 1 (frozen) and the round-2 modules `RKShort.Sep` (with `RKShort.Pair`) and `RKShort.Minimal`
(with `RKShort.Delete`), whose statements are frozen and whose proofs may still contain `sorry`.

Status (2026-12-16): statements frozen after the supervisor's review; all proofs done. `lake build RKShort.Count`
succeeds with no `sorry`; `#print axioms` of all 26 theorems of the three files gives
[propext, Classical.choice, Quot.sound]. No new definitions.

Conventions as in `Defs.lean`: stages `Fin n`, 0-based (TeX stage 1 = `⟨0,_⟩`, stage 2 = `⟨1,_⟩`, stage n =
`⟨n-1,_⟩`); row times column `v ⬝ᵥ x`. The row `b μ̂₁` is `T.b ᵥ* T.muHat 1`; the indicator
`[b μ̂₁ ≠ 0]` is written `if T.b ᵥ* T.muHat 1 ≠ 0 then 1 else 0` (with `open Classical in`). The unit vector
`e_n` is `Pi.single ⟨n-1,_⟩ 1`.

## 1. Statements

### `Growth.lean` (`lem:growth`, TeX 475–498)

| Lean | TeX | hypotheses |
|---|---|---|
| `GTab.F_one : T.F 1 = ⊥` | 476, 483 | none |
| `GTab.Fhat_one : T.Fhat 1 = span {b μ̂₁}` | 476, 483 | none |
| `IsMinimal.F_ne_F_succ` : `F_j ≠ F_{j+1}` | 476, 485–489 | `IsMinimal p`, `CharZero`, `1 ≤ j`, `j + 2 ≤ p` |
| `IsMinimal.Fhat_ne_Fhat_succ` : `F̂_j ≠ F̂_{j+1}` | 476, 490–497 | same |
| `IsMinimal.finrank_F_ge` : `j ≤ dim F_j + 1` | 476–481 | `IsMinimal p`, `CharZero`, `1 ≤ j`, `j + 1 ≤ p` |
| `IsMinimal.finrank_Fhat_ge` : `j + [bμ̂₁≠0] ≤ dim F̂_j + 1` | 476–481 | same |

The dimension bounds are written `j ≤ dim F_j + 1` and `j + [·] ≤ dim F̂_j + 1` instead of `dim F_j ≥ j - 1`,
`dim F̂_j ≥ j - 1 + [·]`; for `j ≥ 1` they are equivalent and avoid natural subtraction.
(Round 3 cleanup: these two helpers were removed; Growth uses `pair_F_mono`, `pair_Fhat_mono`.)
Helpers: `cnt_F_mono`, `cnt_Fhat_mono` (`k ≤ ℓ → F_k ≤ F_ℓ`, `F̂_k ≤ F̂_ℓ`; `Submodule.span_mono` on the
generating sets); `cnt_muHat_identity` (`(1-C)(1-C) - 2(1-C)A = 2μ̂₂ - 2μ̂₁`, TeX 494).

### `End.lean` (`lem:end`, TeX 500–519)

| Lean | TeX | hypotheses |
|---|---|---|
| `IsMinimal.end_a` : `c_n = 1 ∧ A e_n = 0 ∧ C e_n = e_n` | 504, 509 | `IsMinimal p`, `0 < n`, `b μ̂₁ = 0` |
| `IsMinimal.end_b` : `x ∉ E_q ∧ ∀ v ∈ F̂_q, ∀ y ∈ E_q ⊔ span{x}, v y = 0` | 505, 511–519 | `IsMinimal p`, `CharZero`, `2q + 1 ≤ p`, `x ≠ 0`, `A x = 0`, `C x = x` |

Helpers: `cnt_finrank_sup_span` (`x ∉ U → dim (U ⊔ span{x}) = dim U + 1`), `cnt_C_pow_mulVec`
(`C x = x → C^i x = x`), `cnt_Fhat_orth_eigen` (every row of
`F̂_k` annihilates `x` when `A x = 0`, `C x = x`; any tableau, any `k`).
The TeX's `E_q ⊕ span{x}` is `E_q ⊔ span{x}` together with `x ∉ E_q`.

### `Count.lean` (order 5, `thm:count`, TeX 521–578)

| Lean | TeX | hypotheses |
|---|---|---|
| `IsMinimal.order5_dims` : `dim F_2 = 1 ∧ dim E_2 = 4` | 528–531 | `IsMinimal 5`, `CharZero` |
| `IsMinimal.order5` : `6 ≤ n` | 521–540 | `IsMinimal 5`, `CharZero` |
| `IsMinimal.count_even` : `p - 1 + dim F_q + [bμ̂₁≠0] ≤ n ∧ 3p ≤ 2n + 4` | 544–548, 556–558 | `IsMinimal p`, `CharZero`, `p = 2q`, `4 ≤ p` |
| `IsMinimal.count_odd` : `p + dim F_q ≤ n ∧ 3(p-1) ≤ 2n` | 549–552, 556–560 | `IsMinimal p`, `CharZero`, `p = 2q+1`, `4 ≤ p` |
| `IsMinimal.order6` : `7 ≤ n`; `IsMinimal.order7` : `9 ≤ n` | 553 | `IsMinimal 6` / `7`, `CharZero` |
| `HasOrder.count_even` : `3p ≤ 2s + 4`; `HasOrder.count_odd` : `3(p-1) ≤ 2s` | (corollary) | `T : GTab K s`, `HasOrder p`, `CharZero`, parity, `4 ≤ p` |
| `HasOrder.stages_567` | (corollary) | `T : GTab K s`, `CharZero` |
| `classical_count_even`, `classical_count_odd`, `classical_stages_567` | (corollary) | `M` strictly lower, `RK.MCaterpillarOrder M b p`, `CharZero` |

`p - 1` in `count_even` is exact since `p ≥ 4`. The bounds that involve `dim F_q` are stated only for the minimal
tableau (the TeX states them only there; `dim F_q` of a non-minimal tableau is not bounded by this argument); the
corollaries for arbitrary and classical tableaux are the stage-count bounds.

## 2. Proofs (plan)

Library facts used (frozen statements): `Cut`: `HasOrder.Ehat_orth_F`, `HasOrder.Fhat_orth_E`, `HasOrder.cut_E`,
`finrank_add_finrank_le_of_orth`, `A_mulVec_mem_F`, `C_mulVec_mem_F`, `vecMul_A_mem_Fhat`, `vecMul_C_mem_Fhat`,
`base_letter_mulVec_mem_F`, `base_vecMul_letter_mem_Fhat`; `Pair`: `mem_E_iff`, `HasOrder.eq_pair`, `col_apply_zero`,
`rpoly_replicate_C`, `single_mem_exprLE`, `row_single`, `natDegree_colPoly_le`; `Sep`: `orthTo_eq_zero`,
`HasOrder.finrank_E`; `Minimal`: `exists_isMinimal`, `IsMinimal.pos`, `IsMinimal.eta_first_ne`, `IsMinimal.b_last_ne`,
`IsMinimal.c_first`, `IsMinimal.eq_zero_of_orth_rows`, `IsMinimal.eq_zero_of_orth_cols`,
`IsMinimal.col_eigen_eq_zero`, `IsMinimal.two_le`, `IsMinimal.mu_two_second`; `Bridge`: `hasOrder_classicalTab_iff`;
`Algebra/Orth`: `alg_orthTo_iff`. Mathlib: `Submodule.finrank_lt_finrank_of_lt`, `Submodule.finrank_mono`,
`finrank_span_singleton`, `finrank_span_le_card` / `finrank_span_singleton_le`-type bound, `finrank_bot`,
`Submodule.finrank_sup_add_finrank_inf_eq`, `Submodule.mem_sup`, `Submodule.mem_span_singleton`,
`Matrix.mulVec_single_one`.

### Growth

* `F_one`: the generating set is empty (`2 ≤ j`, `|w| + j ≤ 1` is impossible); `Submodule.span_empty`.
* `Fhat_one`: `1 ≤ j`, `j + |w| ≤ 1` forces `j = 1`, `w = []`, and `muHat 1 * word [] = muHat 1`; so the
  generating set is `{b μ̂₁}`.
* `F_ne_F_succ`: suppose `F_j = F_{j+1}`. Then `A F_j ⊆ F_j`, `C F_j ⊆ F_j` (`A_mulVec_mem_F`, `C_mulVec_mem_F`),
  so by induction on `w`, `word w *ᵥ x ∈ F_j` for `x ∈ F_j`. `b ⬝ᵥ y = 0` for `y ∈ F_j` (`Ehat_orth_F` with
  `k = 0`, `ℓ = j`; needs `j + 1 ≤ p`, and `b ∈ Ê_0`). Hence `(b w) ⬝ᵥ x = b ⬝ᵥ (w x) = 0` for every word
  (`dotProduct_mulVec`/`vecMul_mulVec`), so `x = 0` by `eq_zero_of_orth_rows`; thus `F_j = ⊥`. But
  `μ₂ η = (word [] * mu 2) *ᵥ η ∈ F_2 ≤ F_{j+1}` (`j ≥ 1`) and its entry at stage 2 is nonzero
  (`two_le` with `p ≥ 2`, `mu_two_second`). Contradiction.
* `Fhat_ne_Fhat_succ`: suppose `F̂_j = F̂_{j+1}`. Then `F̂_j A ⊆ F̂_j`, `F̂_j C ⊆ F̂_j`, so `u w ∈ F̂_j` for `u ∈ F̂_j`.
  Each `v ∈ F̂_j` has `v ⬝ᵥ η = 0` (`Fhat_orth_E`, `k = j`, `ℓ = 0`, `η ∈ E_0`). Hence `u ⬝ᵥ (w η) = (u w) ⬝ᵥ η = 0`
  and `u = 0` by `eq_zero_of_orth_cols`: `F̂_j = ⊥`, so `F̂_2 = ⊥` (`2 ≤ j + 1`). With `z = b ᵥ* (1 - C)`:
  `z ᵥ* (1 - C) - 2 • (z ᵥ* A) = 2 • (b μ̂₂) - 2 • (b μ̂₁) ∈ F̂_2` (matrix identity: `μ̂₂ = C A - ½(1 - C²)`,
  `μ̂₁ = A - (1 - C)`; `muHat` unfolds with `j - 1` and `1 / (j : K)`), hence `= 0`.
  `z ⬝ᵥ η = b η - b C η = 1 - ½ = ½ ≠ 0` (order conditions for `[]` and `[C]`, `p ≥ 2`; `gamma` of `tau [C]` is
  2). So `z ≠ 0`; take the last index `i` with `z i ≠ 0` (`Finset.max'` of the support). `(z ᵥ* A) i =
  ∑_k z_k A_{k i} = 0` (`A_{k i} = 0` for `k ≤ i`, `z_k = 0` for `k > i`). `z i = b_i (1 - c_i) ≠ 0`, so
  `(z ᵥ* (1 - C)) i = z_i (1 - c_i) ≠ 0`, contradicting the identity at index `i`.
* `finrank_F_ge`: induction on `j` from `1`: `F_1 = ⊥` gives `1 ≤ 0 + 1`; for `j + 1 ≤ p - 1`,
  `F_j < F_{j+1}` (`cnt_F_mono` and `F_ne_F_succ`), so `dim F_{j+1} > dim F_j`
  (`Submodule.finrank_lt_finrank_of_lt`).
* `finrank_Fhat_ge`: same induction; base case `dim span{b μ̂₁} = [b μ̂₁ ≠ 0]` (`finrank_span_singleton` when
  nonzero; `span {0} = ⊥` otherwise).

### End

* `end_a`: `b_n ≠ 0` (`b_last_ne`). Entry `n` of `b μ̂₁ = b A - b (1 - C)` is
  `∑_k b_k A_{k n} - b_n (1 - c_n) = -b_n (1 - c_n)` (`A_{k n} = 0` for `k ≤ n - 1` = every `k`, strict lower
  triangularity with `k ≤ ⟨n-1,_⟩`). So `c_n = 1`. `A e_n = column n of A = 0` (`mulVec_single_one`, strict lower).
  `C e_n = c_n e_n = e_n` (`mulVec_diagonal`, `Pi.single_apply`).
* `cnt_Fhat_orth_eigen`: for `x` with `A x = 0`, `C x = x`: `C^i x = x`, `μ̂_j x = C^(j-1) A x - (1/j)(x - C^j x) = 0`;
  `word w *ᵥ x ∈ {0, x}` by induction (more simply: `word w *ᵥ x = a • x` for some `a`). So each generator
  `(b μ̂_j w) ⬝ᵥ x = b ⬝ᵥ (μ̂_j *ᵥ (w *ᵥ x)) = a · b ⬝ᵥ (μ̂_j *ᵥ x) = 0`; extend over the span
  (`base_orth_span` with `X = {x}`, or `Submodule.span_induction`). (The TeX proves the stronger
  `v x = ω(1) b x` for every word row; it is not needed.)
* `end_b`, orthogonality: for `y = e + a x` (`Submodule.mem_sup`, `mem_span_singleton`), `v ⬝ᵥ e = 0` by
  `Fhat_orth_E` (`k = ℓ = q`, `2q + 1 ≤ p`) and `v ⬝ᵥ x = 0` by `cnt_Fhat_orth_eigen`.
* `end_b`, `x ∉ E_q`: `n > 0` (`x ≠ 0`). `b ⬝ᵥ x ≠ 0` (`col_eigen_eq_zero` with `λ = 1`). Suppose `x ∈ E_q`; by
  `mem_E_iff`, `x = col y`, `y ∈ exprLE q`; `P = colPoly y`, `deg P ≤ q`. For `a ≤ q`: `b C^a x = b x`
  (`C x = x`), and `eq_pair` with the row expression `single (C^a) 1` (row `b C^a` by `row_single`,
  `word_replicate_C`; row polynomial `X^a` by `rpoly_replicate_C`; `a + q + 1 ≤ p`) gives `b C^a x = ⟨X^a P⟩`.
  `x_1 = c_1 x_1` (`Cx = x`) and `c_1 = 0` (`IsMinimal.c_first`), so `x_1 = 0`; `col_apply_zero` gives
  `P(0) η_1 = 0`, and `η_1 ≠ 0`, so `P(0) = 0`, i.e. `X ∣ P` (`Polynomial.X_dvd_iff`): `P = X Q`.
  If `q = 0`: `deg P ≤ 0` and `P(0) = 0` give `P = 0`, so `b x = ⟨P⟩ = 0`: contradiction.
  If `q ≥ 1`: `deg Q ≤ q - 1`; for `a ≤ q - 1`, `⟨X(1-X) Q X^a⟩ = ⟨X^a P⟩ - ⟨X^(a+1) P⟩ = bx - bx = 0`
  (`ang` linear; `ring_nf` on the polynomial identity `X (1 - X) Q X^a = X^a (X Q) - X^(a+1) (X Q)`). So
  `OrthTo (X^1 (1-X)^1) (q-1) Q` (`alg_orthTo_iff`), hence `Q = 0` (`orthTo_eq_zero 1 1 (q-1)`), `P = 0`,
  `b x = ⟨P⟩ = 0` (`eq_pair` with `a = 0`): contradiction.
* `cnt_finrank_sup_span`: `U ⊓ span{x} = ⊥` (if `a x ∈ U` with `a ≠ 0` then `x ∈ U`), `x ≠ 0` (since `0 ∈ U`),
  `Submodule.finrank_sup_add_finrank_inf_eq` and `finrank_span_singleton`.

### Count

* `count_even` (`p = 2q`, `q ≥ 2`): `n > 0` (`IsMinimal.pos`), `η_1 ≠ 0`. `cut_E` with `ℓ = q`, `k = q - 1`
  (`k + ℓ + 1 = p`): `dim E_q + dim F̂_{q-1} ≤ n`. `finrank_E` (`2q ≤ p`): `dim E_q = q + 1 + dim F_q`.
  `finrank_Fhat_ge` with `j = q - 1` (`1 ≤ q - 1`, `q ≤ p`): `q - 1 + [·] ≤ dim F̂_{q-1} + 1`. Sum:
  `2q - 1 + dim F_q + [·] ≤ n`. Second part: `finrank_F_ge` with `j = q` (`q + 1 ≤ p`): `q ≤ dim F_q + 1`;
  `omega`.
* `count_odd` (`p = 2q + 1`, `q ≥ 2`): `dim E_q = q + 1 + dim F_q` (`2q ≤ p`).
  Case `b μ̂₁ ≠ 0`: `finrank_Fhat_ge` with `j = q` gives `q ≤ dim F̂_q`; `cut_E` with `k = ℓ = q`.
  Case `b μ̂₁ = 0`: `finrank_Fhat_ge` gives `q - 1 ≤ dim F̂_q`; `end_a` gives `e_n` with `A e_n = 0`, `C e_n = e_n`,
  `e_n ≠ 0`; `end_b` (`2q + 1 ≤ p`) gives `e_n ∉ E_q` and the orthogonality; `cnt_finrank_sup_span` and
  `finrank_add_finrank_le_of_orth` give `dim E_q + 1 + dim F̂_q ≤ n`. Both cases: `p + dim F_q ≤ n`. Second part:
  `finrank_F_ge` with `j = q`; `omega`.
* `order5_dims`: `F_2 = span {μ₂ η}` (the only generator has `w = []`, `j = 2`), so `dim F_2 ≤ 1`
  (`finrank_span_singleton`-type bound); `finrank_F_ge` with `j = 2` (`3 ≤ 5`) gives `dim F_2 ≥ 1`.
  `dim E_2 = 3 + dim F_2 = 4` (`finrank_E`, `4 ≤ 5`, `η_1 ≠ 0`).
* `order5`: `count_odd` with `q = 2`: `12 ≤ 2n`. (The TeX's separate argument at 532–539 is the case split of
  `count_odd` at `q = 2`; `order5_dims` records its dimension facts.) `order6`: `count_even`, `q = 3`: `18 ≤ 2n + 4`.
  `order7`: `count_odd`, `q = 3`: `18 ≤ 2n`.
* `HasOrder.*`: `exists_isMinimal` gives `m ≤ s` and a minimal `T'` with `m` stages; apply the `IsMinimal`
  versions; `omega`.
* `classical_*`: `hasOrder_classicalTab_iff` turns `RK.MCaterpillarOrder M b p` into
  `(classicalTab M hM b).HasOrder p`; apply the `HasOrder` versions.

## 3. Hypotheses on `p` (what the TeX uses tacitly)

* `lem:growth` (strict growth) uses `n ≥ 2` and `(μ₂ η)_2 ≠ 0` (eq:second-stage, needs `p ≥ 2`), and
  `z η = b η - b C η = ½` (needs `p ≥ 2`). Both follow from the stated range `1 ≤ j ≤ p - 2` (so `p ≥ 3`); no extra
  hypothesis is needed. The proof itself only uses `j ≤ p - 1` (for `b ⟂ F_j` and `F̂_j ⟂ η`) and `p ≥ 2`, so strict
  growth holds for `1 ≤ j ≤ p - 1`; the TeX's range `j ≤ p - 2` is what the dimension bound needs, and the Lean
  statement keeps it.
* `lem:end` (a) needs `n ≥ 1` (for `b_n ≠ 0` and for `e_n` to exist); stated with `0 < n`
  (any minimal tableau of order `p ≥ 1` has it, `IsMinimal.pos`). No characteristic assumption is needed.
* `lem:end` (b): the annihilation of `x` by `F̂_q` needs no hypothesis on `q`; `2q + 1 ≤ p` is used for `F̂_q ⟂ E_q`
  and for the pairings `b C^a x = ⟨t^a P⟩`, `a ≤ q`.
* `thm:count`: `p ≥ 4` is used in the even case to have `q - 1 ≥ 1` (growth of `F̂` is stated from `F̂_1`). The odd
  case works for `p ≥ 3`. The Lean statements keep the TeX's `p ≥ 4`.
* `lem:sep` (columns) needs `η_1 ≠ 0` and `n > 0`, supplied by minimality for `p ≥ 1`.

## 4. Gaps in the TeX

None that affects the statements. Remarks (not errors):

* TeX 483 proves `F̂_1 = span{b μ̂₁}` through row polynomials; it is immediate from the definition of `F̂_1`
  (its only generator is `b μ̂₁`). The polynomial argument shows instead that `b μ̂₁` spans the kernel of the row
  polynomial map on `Ê_1`.
* TeX 497: "`(zA)_i = 0` and `z_i(1 - c_i) ≠ 0`": the second claim holds because `z_i = b_i (1 - c_i)`, so
  `z_i ≠ 0` forces `1 - c_i ≠ 0`. The TeX does not say this; the Lean proof uses it.
* TeX 532–539 (order 5, case `b μ̂₁ = 0`) appeals to Table `tab:rows` for "`b μ̂₂` spans `F̂_2` and is nonzero"; the
  Lean proof does not need it (it uses `dim F̂_2 ≥ 1` from `lem:growth` and the general count).
