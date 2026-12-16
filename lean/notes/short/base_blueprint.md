# Blueprint, part base: definitions and first identities of `short_proofs.tex`

TeX: `writeup/proof/short_proofs.tex` (working-tree version of 2026-12-16), lines 154–346.
Files: `lean/RKShort/Defs.lean` (interface), `Normalize.lean`, `Residual.lean`, `Cut.lean`,
`Bridge.lean`. Helper prefix `base_`. Status (2026-12-16): phase 2 done. All five modules build
(`lake build`), no `sorry`; `#print axioms` of every public theorem gives only `propext`,
`Classical.choice`, `Quot.sound` (or a subset). In `Bridge.lean` the field is `{K : Type u}` (named
universe, needed to instantiate `RK.RTree.IsCat.exists_word.{u}`); the statements are unchanged.

## 1. Definitions (`Defs.lean`)

Conventions: stages `Fin n`, 0-based (TeX stage 1 = index `0`). Columns and rows are both
`Fin n → K`; the TeX's `v x` is `v ⬝ᵥ x`; `M` acts on columns by `M *ᵥ x`, on rows by `v ᵥ* M`.
`K` is any field; `[CharZero K]` only on theorems that need it.

| Lean | TeX | definition |
|---|---|---|
| `tau : Word → RTree` | 162–166 | `tau [] = RK.leaf`, `tau (A :: w) = node [tau w]` (new root above), `tau (C :: w) = RK.addLeaf (tau w)` (leaf at the old root); density `RK.RTree.gamma` (167, recursive definition in `RKBound/Order.lean`) |
| `GTab K n` | 320–324 minus the order conditions | fields `A`, `c`, `η`, `b`; `strictLower : RK.StrictLower A`; `eta : A *ᵥ η = diagonal c *ᵥ η` |
| `T.C` | 322 | `diagonal T.c` |
| `T.letter`, `T.word` | 159, 162 | `A ↦ T.A`, `C ↦ T.C`; `word [] = 1`, `word (Z :: w) = letter Z * word w` (so `Z₁⋯Zₗ` acts as the product) |
| `T.HasOrder p` | 323, eq:cat 169–172 | `∀ w, w.length + 1 ≤ p → T.b ⬝ᵥ (T.word w *ᵥ T.η) = 1 / ((tau w).gamma : K)` |
| `T.mu j` | 186–188 | `T.A * T.C ^ (j - 1) - (1 / (j : K)) • T.C ^ j` |
| `T.muHat j` | 216–217 | `T.C ^ (j - 1) * T.A - (1 / (j : K)) • (1 - T.C ^ j)` |
| `T.E ℓ` | 254 (with η, 339–341) | `span {T.word w *ᵥ T.η : w.length ≤ ℓ}` |
| `T.F ℓ` | 255 | `span {(T.word w * T.mu j) *ᵥ T.η : 2 ≤ j, w.length + j ≤ ℓ}` |
| `T.Ehat k` | 281 | `span {T.b ᵥ* T.word w : w.length ≤ k}` |
| `T.Fhat k` | 282 | `span {T.b ᵥ* (T.muHat j * T.word w) : 1 ≤ j, j + w.length ≤ k}` |
| `T.IsMinimal p` | 335–337 | `T.HasOrder p ∧ ∀ m (T' : GTab K m), T'.HasOrder p → n ≤ m` |
| `classicalTab M hM b` | 156–158, 326 | `A = M`, `c = M *ᵥ 1`, `η = 1`, the given `b` |

API lemmas in `Defs.lean` (all proved): `word_nil`, `word_cons`, `letter_A`, `letter_C`,
`word_append` (`word (u ++ w) = word u * word w`), `word_replicate_C` (`word (C^r) = C ^ r`),
`C_mulVec`, `vecMul_C`, `A_mulVec_eta`, `order_tau` (`|τ_w| = |w| + 1`), `gamma_tau_A`
(`γ(τ_{Aw}) = (|w|+2) γ(τ_w)`), `gamma_tau_C` (`γ(τ_{Cw}) (|w|+1) = (|w|+2) γ(τ_w)`),
`gamma_tau_pos`.

### Design choices

* **`GTab` without order conditions**, `HasOrder p` separate (as in the brief): lem:min and the
  reflection lemma change coordinates or delete stages and must say separately that the order
  conditions are preserved.
* **`c` is a field and `C = diagonal c`** (TeX 322); `c = A 1` is not required (it holds only for
  `η = 𝟙`). `eta` is written `A *ᵥ η = diagonal c *ᵥ η`, literally `Aη = Cη`.
* **`RK.StrictLower`** is reused for strict lower triangularity, so `RKBound/Matrix.lean` lemmas
  apply to `T.A` directly.
* **Words as matrix products** (`T.word`), not as a recursive action on vectors: concatenation
  is `word_append`, and conjugation `T ↦ (S A S⁻¹, …)` (lem:min, TeX 371–389) acts on `word w` by
  conjugation when `S` commutes with `C`.
* **`w.length + 1 ≤ p`** for `|w| ≤ p - 1` (docstring of `HasOrder`): avoids natural subtraction;
  identical for `p ≥ 1`, and for `p = 0` it imposes nothing. Likewise `|w| + j ≤ p - 1` is
  `w.length + j + 1 ≤ p` and `k + ℓ ≤ p - 1` is `k + ℓ + 1 ≤ p`.
* **`1 / (j : K)`** in `mu`, `muHat` matches the TeX's `1/j`; the definitions are used for `j ≥ 1`
  only (for `j = 0` Lean's `1/0 = 0` gives `mu 0 = A`, which no statement uses).
* **Spaces as `Submodule.span` of set-builder sets** `{x | ∃ w, … ∧ expr = x}`, so a checker can
  compare the index conditions with TeX 254–255, 281–282 directly. Columns `w μ_j η` are written
  `(word w * mu j) *ᵥ η` and rows `b μ̂_j w` as `b ᵥ* (muHat j * word w)`, as in the TeX's
  left-to-right products.
* **`IsMinimal`** quantifies over all `m` and all `GTab K m` over the same field `K` (TeX 336:
  "among all generalized tableaux of order `p` over `K`").
* No polynomial maps (`Q_w`, row polynomials, eq:pair) here: they belong to part 8 and can be
  added in a new file on top of `Defs.lean` without changing it.

## 2. Targets

Estimated lengths are of the proofs to be written in phase 2.

### Normalize.lean (TeX 177–182), about 60 lines

* `classicalTab_word_first M hM b w (hw : w ≠ []) (hs : 0 < s) :
  ((classicalTab M hM b).word w *ᵥ (classicalTab M hM b).η) ⟨0, hs⟩ = 0`.
  Proof: `w = Z :: w'`; `word_cons`, `← mulVec_mulVec`; the first row of `M` is zero
  (`hM ⟨0,_⟩ j (Fin.zero_le _)`), and `c₀ = (M *ᵥ 1) 0 = 0` for the same reason (`mulVec`,
  `dotProduct`, `Finset.sum_eq_zero`).
* `normB b hs := Function.update b ⟨0, hs⟩ (b ⟨0, hs⟩ + (1 - b ⬝ᵥ 1))`.
* `normB_dot_one : normB b hs ⬝ᵥ 1 = 1` and `normB_dot_word (hw : w ≠ []) : normB b hs ⬝ᵥ (word w *ᵥ 1)
  = b ⬝ᵥ (word w *ᵥ 1)`. Proof: `normB b hs = b + Pi.single ⟨0,hs⟩ (1 - b ⬝ᵥ 1)`
  (`Function.update_eq_self`, `Pi.single`), `add_dotProduct`, `single_dotProduct`, then
  `classicalTab_word_first`.
* `classicalTab_normB_hasOrder` (the w.l.o.g. statement): if `b ⬝ᵥ (word w *ᵥ 1) = 1/γ(τ_w)` for all
  nonempty `w` with `|w| ≤ p-1`, then `(classicalTab M hM (normB b hs)).HasOrder p`. Proof: case
  `w = []` from `normB_dot_one` and `γ(τ_[]) = 1` (`RK.gamma_leaf`); otherwise `normB_dot_word`.
  The word matrices of `classicalTab M hM b'` do not depend on `b'` (`rfl`).

### Residual.lean (TeX 184–231), about 250 lines

* `base_gamma_ratio u j (1 ≤ j) : γ(τ_{u ++ A :: C^(j-1)}) = j · γ(τ_{u ++ C^j})` (ℕ). Proof:
  induction on `u`. Base: `γ(τ_{C^r}) = r + 1` (induction with `gamma_tau_C`), then `gamma_tau_A`.
  Step: both trees have the same order (`order_tau`, lengths equal); letter `A` multiplies both by
  `|·|+2` (`gamma_tau_A`); letter `C`: `gamma_tau_C` for both and cancel the positive factor
  `|·|+1` (`Nat.eq_of_mul_eq_mul_right`).
* `base_gamma_rowpair w j (1 ≤ j)`: with `r = |w| + 1`, `γ(τ_{C^(j-1) A w}) = (r+j) γ(τ_w)` and
  `γ(τ_{C^j w}) · r = (r+j) γ(τ_w)`. Proof: induction on `j` with `gamma_tau_A`, `gamma_tau_C`.
* `GTab.mu_one_eta : T.mu 1 *ᵥ T.η = 0`: `mu 1 = A - C` (`pow_one`, `pow_zero`, `one_smul`),
  `sub_mulVec`, `A_mulVec_eta`.
* `GTab.hasOrder_iff_rewrite [CharZero K] p : T.HasOrder p ↔ (∀ r, r + 1 ≤ p → b ⬝ᵥ (C^r *ᵥ η) =
  1/(r+1)) ∧ (∀ w j, 2 ≤ j → |w| + j + 1 ≤ p → b ⬝ᵥ ((word w * mu j) *ᵥ η) = 0)`.
  (⇒) bushy: `HasOrder` at `replicate r C`, `word_replicate_C`, `γ(τ_{C^r}) = r+1`, `order_tau`.
  Residual: expand `word w * mu j` (`Matrix.mul_sub`, `Matrix.mul_smul`, `sub_mulVec`,
  `smul_mulVec_assoc`, `dotProduct_sub`, `dotProduct_smul`); `word w * A * C^(j-1) =
  word (w ++ A :: C^(j-1))` and `word w * C^j = word (w ++ C^j)` (`word_append`,
  `word_replicate_C`); the two conditions and `base_gamma_ratio` give
  `1/(jγ) - (1/j)(1/γ) = 0` (`field_simp`; `γ ≠ 0` from `gamma_tau_pos`, `Nat.cast_ne_zero`).
  (⇐) strong induction on the number of `A`s in `w` (`w.count Letter.A`). No `A`:
  `w = replicate |w| C` (`List.eq_replicate_iff`), bushy. Otherwise split at the rightmost `A`:
  `w = u ++ A :: replicate (j-1) C` (helper `base_split_last_A`, by induction on `w` reversed or
  `List.reverse`-free recursion on the suffix of `C`s). Then
  `word w *ᵥ η = (word u * mu j) *ᵥ η + (1/j) • word (u ++ C^j) *ᵥ η` (definition of `mu`). For
  `j ≥ 2` the first term pairs to 0 by hypothesis (`|u| + j = |w|`); for `j = 1` it is
  `word u *ᵥ (mu 1 *ᵥ η) = 0` (`mu_one_eta`). The word `u ++ C^j` has one `A` fewer and the same
  length; induction and `base_gamma_ratio` finish.
* `GTab.HasOrder.col_residual`: projection of the forward direction (already proved from the iff).
* `GTab.HasOrder.row_residual [CharZero K] (hT : T.HasOrder p) j w (1 ≤ j) (j + |w| + 1 ≤ p) :
  b ⬝ᵥ ((muHat j * word w) *ᵥ η) = 0`. Proof: expand `muHat`; `C^(j-1) * A * word w =
  word (C^(j-1) ++ A :: w)`, `C^j * word w = word (C^j ++ w)`; three conditions of `hT`
  (lengths `j + |w|`, `j + |w|`, `|w|`), `base_gamma_rowpair`, and
  `1/((r+j)γ) = (1/j)(1/γ - r/((r+j)γ))` (TeX 224–225) by `field_simp; ring`.

### Cut.lean (TeX 245–316), about 300 lines

* `finrank_add_finrank_le_of_orth U V (h : ∀ v ∈ V, ∀ x ∈ U, v ⬝ᵥ x = 0) :
  finrank U + finrank V ≤ n`. Proof: `e := Matrix.dotProductEquiv K (Fin n)`
  (`LinearAlgebra/Matrix/Dual.lean`, `(Fin n → K) ≃ₗ Module.Dual K (Fin n → K)`);
  `V.map e ≤ U.dualAnnihilator` (`Submodule.mem_dualAnnihilator`); `LinearEquiv.finrank_map_eq`;
  `Submodule.finrank_mono`; `Subspace.finrank_add_finrank_dualAnnihilator_eq`;
  `Module.finrank_fintype_fun_eq_card`, `Fintype.card_fin`.
* `GTab.E_eq_F_sup ℓ : T.E ℓ = T.F ℓ ⊔ span {C^i η : i ≤ ℓ}` (TeX 258–259). (≥): generators of `F`
  are `word (w ++ A :: C^(j-1)) η - (1/j) word (w ++ C^j) η` (lengths `|w|+j ≤ ℓ`), and
  `C^i η = word (C^i) η`; `Submodule.span_le`, `sub_mem`, `smul_mem`, `subset_span`. (≤):
  `Submodule.span_le`, then strong induction on the number of `A`s as in the rewrite (⇐), using
  `mu_one_eta` for `j = 1`; no order conditions and no `CharZero` are needed.
* `GTab.A_mulVec_mem_F`, `GTab.C_mulVec_mem_F` (TeX 260): `Submodule.span_induction`; on a generator
  `Z * (word w * mu j) = word (Z :: w) * mu j` (`mulVec_mulVec`, `Matrix.mul_assoc`).
* `GTab.Ehat_eq_Fhat_sup k`, `GTab.vecMul_A_mem_Fhat`, `GTab.vecMul_C_mem_Fhat`: the row versions;
  reduction at the leftmost `A`, `b C^(j-1) A u = b μ̂_j u + (1/j)(b u - b C^j u)` (TeX 285);
  `vecMul_vecMul`, `word_append`.
* `GTab.F_le_E`, `GTab.Fhat_le_Ehat`: from the two equalities (proved in the skeleton).
* `GTab.HasOrder.Ehat_orth_F [CharZero K] (hT) (k + ℓ + 1 ≤ p) : ∀ v ∈ Ehat k, ∀ x ∈ F ℓ, v ⬝ᵥ x = 0`
  and `GTab.HasOrder.Fhat_orth_E` likewise (TeX 305–307). Proof: helper
  `base_orth_of_span`: orthogonality of spanning sets gives orthogonality of spans
  (`Submodule.span_induction` twice, `dotProduct_add`, `add_dotProduct`, `dotProduct_smul`,
  `smul_dotProduct`). On generators: `(b ᵥ* word u) ⬝ᵥ ((word w * mu j) *ᵥ η) =
  b ⬝ᵥ ((word (u ++ w) * mu j) *ᵥ η)` (`dotProduct_mulVec`, `vecMul_vecMul`, `mulVec_mulVec`,
  `word_append`) = 0 by `col_residual`; rows: `row_residual` with `word (u ++ w)`.
* `GTab.HasOrder.cut_E`, `GTab.HasOrder.cut_F` (eq:cut-bounds, 313–314): from the two previous items
  (already assembled in the skeleton).

### Bridge.lean (stretch goal), about 150 lines

* `tau_isCat w`: induction; `RK.RTree.IsCat.addRoot` (`node [t] = RK.addRoot t`, `rfl`),
  `RK.RTree.IsCat.addLeaf`, `RK.RTree.isCat_leaf`.
* `spine_eq_tau w : RK.spine w = tau (w ++ [A])`: induction on `w`.
* `classicalTab_word_mulVec_one : (classicalTab M hM b).word w *ᵥ 1 = RK.mEw M (tau w)`: induction;
  `RK.mEw M (node [t]) = M *ᵥ RK.mEw M t` (unfold `mEw`, `mEwL`, `mul_one`),
  `RK.mEw M (addLeaf t) i = (M *ᵥ 1) i * RK.mEw M t i` (case on `t = node ts`), `mulVec_mulVec`.
* `hasOrder_classicalTab_iff : (classicalTab M hM b).HasOrder p ↔ RK.MCaterpillarOrder M b p`.
  (⇐) apply `MCaterpillarOrder` to `tau w` (`tau_isCat`, `order_tau`). (⇒) for a caterpillar `t`:
  `t = leaf` is `tau []`; otherwise `RK.RTree.IsCat.exists_word` gives `w` with
  `Same (spine w) t`, i.e. equal order, density and `RK.RTree.ew a` for every `a : Tab L`; transfer
  `ew (toTab M)` to `mEw M` by `RK.mEw_eq'` (needs `hM`), and `spine w = tau (w ++ [A])`.
  **The converse holds** (no `CharZero` needed in either direction), so the statement is an iff.
  Universe: `Same.{u}` must be taken at the universe of `K`.

## 3. Risks

* The strong induction on the number of `A`s with the split at the rightmost `A` (Residual (⇐) and
  `E_eq_F_sup`) is the longest part; a shared helper (`base_split_last_A` plus a measure lemma)
  serves both.
* `Submodule.span_induction` signature in this Mathlib (dependent predicate `p x hx`,
  `LinearAlgebra/Span/Defs.lean:136`); checked by grep, not yet used.
* `IsCat.exists_word` is stated with `Same.{u}` over `Tab L` (natural-index tableaux); the transfer
  to matrices goes through `toTab M` and `mEw_eq'`.

## 4. Fidelity notes and doubts about the TeX

* TeX 321 calls `(A, C, η, b)` "a generalized tableau of order `p`" including the order conditions;
  Lean splits this into `GTab` + `HasOrder p`. `IsMinimal p` is the TeX's 335–337.
* The TeX's spanning claim (258–259) "adjoining the columns `C^i 𝟙` to `F_ℓ` spans `E_ℓ`" also uses
  `F_ℓ ⊆ E_ℓ` implicitly; the Lean statement is the equality `E_ℓ = F_ℓ ⊔ span{C^i η}`, which
  contains both.
* `A F_ℓ + C F_ℓ ⊆ F_{ℓ+1}` is stated pointwise (`A *ᵥ x ∈ F (ℓ+1)` for `x ∈ F ℓ`), which is
  equivalent.
* The row analogue `F̂_k A, F̂_k C ⊆ F̂_{k+1}` is not stated in the TeX's text but is used in
  Table `tab:rows` (line 299); included.
* Orthogonality (305–307) and the cut bounds are proved for every generalized tableau of order `p`
  (minimality is not needed), as TeX 339–341 says.
* Wording (not a mathematical gap): TeX 157 "`b` its row with row polynomials" and 83–84 "`b` is the
  row with row polynomials" look like a garbled phrase (presumably "its row of weights").

No mathematical gap found in TeX 154–346 so far [J: by reading; the proofs of phase 2 will check it].
