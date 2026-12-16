# Blueprint, part open (round 3; item 15): lem:opening, cor:g, cor:five-stage-orthogonality

Files: `lean/RKShort/Opening.lean` (lem:opening and its helpers), `lean/RKShort/OpeningCor.lean`
(cor:g, cor:five-stage-orthogonality). Helper prefix `open_`. TeX: `writeup/proof/short_proofs.tex`
627–754 (working-tree version of 2026-12-16). Imports: `RKShort.Prefix` (part pre), `RKShort.Sep`,
`RKShort.Count`.

**Status (2026-12-16):** statements accepted and frozen by the supervisor; all proofs done, no
`sorry`. `lake build RKShort.OpeningCor` passes (with the final, proved `Prefix.lean`); one linter
warning: the hypothesis `hx : x ∈ T.E 3` of `cor_g` is not used (it is implied by `hP` and `hxP`;
kept because the statement is frozen). `#print axioms` of `IsMinimal.opening`, `IsMinimal.cor_g`,
`IsMinimal.five_stage_orth`: `[propext, Classical.choice, Quot.sound]`. About 730 + 320 Lean lines.

Helpers added in the proof phase (all `open_`): `open_restrH_smul`, `open_restrH_dot`,
`open_supp_mono`, `open_supp_smul`, `open_annih_smul`, `open_annih_mono`,
`IsMinimal.open_pow_eta_zero`, `open_stage4`, `open_exists_expr` (Opening.lean), `open_dot_zero`
(OpeningCor.lean).

## Conventions

* TeX stage `i` is index `i - 1`: `c₄ = T.c ⟨3,_⟩`, `c₅ = T.c ⟨4,_⟩`. Supports via `SupportedOn`
  (1-based), rows on `H` via `restrH`, orthogonality via `Annihilates` (`Support.lean`).
* `dim F_j = j - 1` is `finrank K (T.F j) + 1 = j`.
* "Vanishes on stages 1, …, 5" is `∀ i : Fin n, (i : ℕ) + 1 ≤ 5 → x i = 0`.
* `ϑ = X * (X - Polynomial.C ξ)`, `g = derivative (ϑ ^ 2)`.
* Moments instead of `ν_k`: the proof uses `m_k(u) = u ⬝ᵥ (T.C ^ k *ᵥ T.η)` (= `k! ν_k(u)`), so no
  factorials appear. With `s_k = m_k(u₃)`, `q_k = m_k(u₄)`:
  `eq:nu` is `m_{k+1}(u_j) = (k+1) α_j m_k(u_{j-1})` (1 ≤ k ≤ j-1) and
  `m_{k+1}(u_j) - c_{j+1} m_k(u_j) = β_j m_k(u_{j-1})` (all k);
  `eq:two` is `(k+2-θ) s_{k+1} = (k+1) c₅ s_k`, `(k+1-θ') s_{k+1} = (k+1) c₄ s_k` (k = 1, 2).

## Public statements

`T : GTab K n`, `[CharZero K]`, `hT : T.IsMinimal p`, `hp : 8 ≤ p`,
`hdim : ∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.F j) + 1 = j`.

1. `IsMinimal.opening` (lem:opening, TeX 666–720):
   `5 ≤ n ∧ ∃ ξ, ξ ≠ 0 ∧ (∀ i : Fin n, i = 3 ∨ i = 4 → T.c i = ξ) ∧ ∃ u₄ u₃,`
   `SupportedOn u₄ 2 5 ∧ Annihilates u₄ (T.F 4) ∧ (every such row is a • u₄) ∧`
   `SupportedOn u₃ 2 4 ∧ Annihilates u₃ (T.F 3) ∧ (every such row is a • u₃) ∧`
   `(∀ P, P(0) = 0 → deg P ≤ 4 → u₄ ⬝ᵥ (aeval T.C P *ᵥ T.η) = P.eval ξ) ∧`
   `(∀ P, P(0) = 0 → deg P ≤ 3 → u₃ ⬝ᵥ (aeval T.C P *ᵥ T.η) = (RK.polyJ P).eval ξ) ∧`
   `u₄ ᵥ* T.C = ξ • u₄`.
   Nonzeroness of `u₄`, `u₃` is not stated separately: it follows from `u₄ C η = ξ ≠ 0` and
   `u₃ C η = ξ²/2`.
2. `IsMinimal.cor_g` (cor:g, TeX 722–734): with `hξ : ∀ i : Fin n, i = 3 → T.c i = ξ`,
   `x ∈ T.E 3`, `x ≠ 0`, `x` vanishing on stages 1..5, `deg P ≤ 3`, `x - P(C) η ∈ F₃`:
   `∃ a ≠ 0, P = a • g`.
3. `IsMinimal.five_stage_orth` (cor:five-stage-orthogonality, TeX 736–754): with `hξ` as above,
   `k + 5 ≤ p`, `SupportedOn v 1 5`, `deg ω ≤ k`, `v - b ω(C) ∈ F̂_k`:
   `OrthTo (X * (X - C ξ)) 2 ω` (`⟨ϑ ω r⟩ = 0` for `deg r ≤ 2`; the TeX's `⟨ω ϑ r⟩` up to
   commutativity; this is the form `Order8ClosingStatement` consumes).

**Packaging of ξ.** lem:opening returns `ξ` with `c₄ = c₅ = ξ`; the corollaries take the hypotheses
of lem:opening plus `hξ : c₄ = ξ`. Since `n ≥ 10` (`open_ten_le`), `hξ` determines `ξ`, and it is the
`ξ` of lem:opening. Reason: `ξ` is intrinsic (a node), while `u₃`, `u₄` are only determined up to a
factor, so the corollaries need not carry them; downstream (thm:eight, nine, ten applied to the
reflected tableau) also names `ξ'` as a node.

**Differences from the TeX.** (a) `5 ≤ n` is stated as part of the conclusion (needed for the stage
indices to exist; the TeX quotes `n ≥ 10` from thm:count). (b) In cor:five-stage-orthogonality the
hypothesis `v ∈ Ê_k` is dropped: it follows from `v - b ω(C) ∈ F̂_k` and `deg ω ≤ k`; conversely this
pair of conditions is equivalent to "ω is the row polynomial of an expression of `v` of lengths
≤ k" (`row_sub_aeval_mem_Fhat`, `mem_Fhat_iff`). (c) `k + 4 ≤ p - 1` is written `k + 5 ≤ p`.
(d) For `u₄` the TeX's bound `deg P ≤ 4` is kept although `u₄ C = ξ u₄` makes it unnecessary.

## Proof plan (helpers, all `open_`)

Opening.lean:

* `open_derivative_polyJ` (`(JP)' = P`), `open_polyJ_derivative` (`J(Q') = Q - Q(0)`),
  `open_dot_aeval` (agreement on `C^k η`, `1 ≤ k ≤ m`, extends to `P(C) η`, `P(0) = 0`, `deg P ≤ m`;
  by `pair_poly_induction`-style linearity).
* `open_step3_alg`: the scalar algebra of Step 3 in moments. Checked [X]: with `(c₄ - c₅) w = 1` and
  either `s₁ z = 1` or `s₂ z = 1`, the system of the four `eq:two` equations has Gröbner basis [1]
  over ℚ (sympy, scratch).
* `IsMinimal.open_ten_le`: `count_even`/`count_odd`.
* `open_restrH_of_supp`, `open_exists_row` (dimension count: the map from rows on stages
  `2..r+1` (dim `r`) to the dual of `F_r` (dim `< r`) has a nonzero kernel element),
  `IsMinimal.open_multiple` (from `prefix_next`).
* `IsMinimal.open_ab` (eq:ab): `restrH (u A)` and `u (C - c_{r+2})` are supported on stages
  `2..r+1` (strict lower triangularity; diagonal `C`) and annihilate `F_r` (since `A F_r, C F_r ⊆
  F_{r+1}` and columns of `F_r` vanish at stage 1); then `open_multiple`.
* `open_diag` (eq:diag): entry at index `r`.
* `IsMinimal.open_nu_A`, `open_nu_C` (eq:nu in moments): `(k+1) A C^k η - C^(k+1) η = (k+1) μ_{k+1} η ∈
  F_{k+1}`; `C^k η` has first entry 0 for `k ≥ 1` (`c₁ = 0`), so `restrH` does not change the product.
* Step 1: `open_A_vanish`, `open_jordan` (induction over the stages instead of "first nonzero
  entry"; at index `j`, `(A y)_j = 0` by the induction hypothesis, so `c_j y_j = 0`, and
  `y_j = c_j z_j` gives `c_j² z_j = 0`, hence `y_j = 0`), `IsMinimal.open_aeval_mem_F` (lem:sep:
  `P(C) η ∈ F_ℓ`, `2ℓ ≤ p` ⟹ `P = 0`), `IsMinimal.open_step1` (columns `y_i = C^i η - f_i` with
  `f_i ∈ F₃` from `prefix_surj 3`; `Cy_i - y_{i+1}`, `Cy_{i+1} - (i+2) A y_{i+1}` are in `F₄` and vanish
  on stages 2..4, so they are zero by `prefix_col_eq_zero` (r = 4); `y_{i+1} ≠ 0` by
  `open_aeval_mem_F`; contradiction by `open_jordan`).
* `IsMinimal.opening`: obtain `u₂, u₃, u₄` (`open_exists_row`), stage entries nonzero
  (`prefix_next_ne`), `α₃, β₃, α₄, β₄` (`open_ab`), moments relations (`open_nu_A`, `open_nu_C`);
  Step 2 (`α₃ ≠ 0` from Step 1 with i = 2; `α₄ ≠ 0` else `β₄ s₂ = β₄ s₃ = 0`, so `β₄ = 0` and
  `prefix_eigen` kills `u₄`); Step 3 (`open_step3_alg` with `θ = β₄/α₄`, `θ' = β₃/α₃`); Step 4
  (`β₄ = 0` by `open_diag`; `u₄ C = ξ u₄`; `3 s₂ = 2ξ s₁`, `4 s₃ = 3ξ s₂`; `ξ ≠ 0`, `s₁ ≠ 0` from
  Step 1; `q₂ = 2 α₄ s₁ ≠ 0`, `q_k = ξ^(k-1) q₁`; scale `u₄' = (ξ/q₁) u₄`, `u₃' = (ξ²/(2 s₁)) u₃`;
  formulas by `open_dot_aeval`; uniqueness by `open_multiple`).

OpeningCor.lean:

* `open_double_roots` (coefficient comparison: `q₀ = q₁ = 0`, then `q₃ = -2ξ q₄`, `q₂ = ξ² q₄`),
  `open_span_P2` (explicit `α = -r₀/(2ξ)`, `β = (r₁ + ξ r₂ - 4α)/(2ξ)`, `γ = r₂ - 4β`).
* `open_aeval_mem_E`, `open_vecMul_aeval_mem_Ehat`, `HasOrder.open_pair_poly` (bushy-tree
  conditions `b C^m η = 1/(m+1)`, `base_gamma_bush`), `HasOrder.open_row_pair` (split
  `v z = (v - bω(C)) z + bω(C)(z - Q(C)η) + bω(C) Q(C)η`; `Fhat_orth_E`, `Ehat_orth_F`,
  `open_pair_poly`), `IsMinimal.open_eval_zero` (`col_apply_zero`-style: `(P(C)η)₁ = P(0) η₁`,
  `F_apply_zero`), `IsMinimal.open_exists_col` (`finrank_E`: `dim E₃ = 6 > 5`).
* `cor_g`: `P(0) = 0`; `u₃ x = u₄ x = 0` (supports), so `(JP)(ξ) = 0`, `P(ξ) = 0`; `open_double_roots`
  on `JP` with `open_derivative_polyJ`; `a ≠ 0` since `P = 0` would put `x ∈ F₃` with zero entries at
  stages 2, 3, so `x = 0` (`prefix_col_eq_zero`, r = 3).
* `five_stage_orth`: `open_exists_col`, `cor_g` (scale to `a = 1`); `x, Cx, Ax` vanish on stages
  1..5 and have polynomials `g, t g, J g = ϑ²` modulo `F₄` (`C_mulVec_mem_F`, `A_mulVec_mem_F`,
  `pair_A_aeval_sub_mem_F`); `open_row_pair` with `ℓ = 4`; `open_span_P2`.

## Gaps in the TeX

None found so far. Remarks: (i) Step 1's "index of the first nonzero entry" is replaced by an
induction over the stages (same content). (ii) eq:diag is used only for `j = 4`. (iii) In Step 4 the
TeX's `u₄ C^k η = ξ^(k-1) u₄ C η` holds for every `k ≥ 1`, so the `deg P ≤ 4` bound for `u₄` is not
needed.
