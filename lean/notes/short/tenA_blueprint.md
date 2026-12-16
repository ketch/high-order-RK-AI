# Blueprint, part tenA (round 5; item 22 of PLAN.md): thm:ten, Steps 1–4 and the theorem

Files: `lean/RKShort/TenSetup.lean` (Steps 1–4, any field of characteristic 0) and
`lean/RKShort/Ten.lean` (thm:ten over `ℝ`, corollaries). Helper prefix `tenA_`. TeX:
`writeup/proof/short_proofs.tex` 936–1066 (working tree of 2026-12-16).

Imports: rounds 1–4 (`NineSetup`, `NineCases` for `ninea_*`/`nineb_*` helpers, `Six`,
`EndOpening`, `OpeningCor`, `Reflect`, `Count`), `TenDefs` (frozen), part tenX's
`Algebra/TenExceptional.lean` (`tenE_pos`, `ten_exceptional`) and part tenG's
`Algebra/TenGeneric.lean` (`ten_generic`).

**Status (2026-12-16):** statements accepted and frozen (unchanged in the proofs); all proofs done,
no `sorry`. `lake build RKShort.Ten` (with the finished TenExceptional and TenGeneric) passes with
no warnings. `#print axioms` of all 20 public theorems, including `IsMinimal.ten`, `HasOrder.ten`,
`classical_ten`: `[propext, Classical.choice, Quot.sound]`. About 820 Lean lines.

Helpers (all `tenA_`): `tenA_A_step`, `tenA_comm_mem_F`, `tenA_row_shift`, `tenA_A_entry`,
`tenA_e1`, `tenA_rowpoly_zero`, `tenA_indep`, `tenA_dims_of_F4`, `tenA_V0`. The stand-in
`tenA_stand_generic` of the skeleton phase was removed.

## Conventions

* `T : GTab K 14` (as `NineCases` uses `GTab K 12`), so entries are literal: TeX stage `i` is
  index `i - 1`; `ξ = c₄ = T.c 3`, `ξ' = c₁₀ = T.c 9`, `a₇₆ = T.A 6 5`, `c₆…c₉ = T.c 5 … T.c 8`,
  `x₆ = x 5`, `v₉ = v 8`. Supports with `SupportedOn` (1-based).
* `ϑ = tenTheta ξ`, `σ = tenSigma ξ'`, `N = tenN ξ ξ'`, `E = tenE ξ ξ'`, `M = tenM α β ξ ξ'`.
* `V = v (C - β I)` is `v ᵥ* T.C - β • v`; `X = (C - α I) x` is `T.C *ᵥ x - α • x`.

## Public statements (TenSetup.lean)

1. `tenA_tenE_refl : tenE (1 - ξ') (1 - ξ) = tenE ξ ξ'` (needed for "by reflection c₈ = c₉" when
   only `E ≠ 0` is assumed; sympy check: identity holds [X]).
2. `IsMinimal.ten_D1`: `b μ̂₁ = 0`. `IsMinimal.ten_dims`: `dim F_j = dim F̂_j = j - 1`, `1 ≤ j ≤ 4`.
3. `structure TenSetup T ξ ξ' x v` (fields `c4 c5 xi_ne c10 c11 xi'_ne x_mem x_ne x_supp x_poly
   v_mem v_ne v_supp v_poly`; `x` on stages 6..14 with polynomial `(ϑ²)'`, `v` on stages 1..9
   with row polynomial `(σ²)'`); `IsMinimal.ten_setup : ∃ ξ ξ' x v, TenSetup …`.
4. `HasOrder.ten_vA2x : v A² x = -N`; `HasOrder.ten_vA3x : v A³ x = -E`.
5. `IsMinimal.ten_noshort` (eq:noshort, rows of `Ê₄` on stages 1..6 vanish);
   `IsMinimal.ten_noshort_col` (columns of `E₄` on stages 9..14 vanish).
6. `ten_path : v A³ x = v₉ a₉₈ a₈₇ a₇₆ x₆` (supports only).
7. `IsMinimal.ten_c67`, `IsMinimal.ten_c89` (hypothesis `tenE ξ ξ' ≠ 0`).
8. `ten_V_supp : SupportedOn V 1 7`, `ten_X_supp : SupportedOn X 8 14`.
9. `IsMinimal.ten_quintic_half` (first quintic), `IsMinimal.ten_quintics` (both), with
   hypotheses `c₆ = c₇ = α`, `c₈ = c₉ = β` (no `E` needed).
10. `HasOrder.ten_ba : (β - α) N = 2 E` (same hypotheses).
11. `IsMinimal.ten_steps`: `∃ ξ ξ', c₄ = ξ ∧ c₁₀ = ξ' ∧ (E ≠ 0 → ∃ α β, c₆ = c₇ = α ∧ c₈ = c₉ = β ∧
    quintic₁ ∧ quintic₂ ∧ eq:ba)`.

## Public statements (Ten.lean)

* `IsMinimal.ten {T : GTab ℝ n} : T.IsMinimal 10 → 15 ≤ n`; `HasOrder.ten`; `classical_ten`
  (`RK.MCaterpillarOrder M b 10 → 15 ≤ s` over `ℝ`).

## Proof plan

* `ten_D1`, `ten_dims`: `fourteen_count` at `n = 14` gives `dim F₅ = 5`, `dim F̂₄ = 3`, `b μ̂₁ = 0`.
  For `S = T.refl hD` (minimal, `refl_isMinimal`): `dim S.F₄ = dim F̂₄ = 3` (`finrank_refl_F`);
  `fourteen_count` for `S` gives `dim S.F̂₄ ≤ 3`, and `S.F̂₄ ≅ T.F₄` (`finrank_refl_F` for `S`,
  `ninea_refl_refl`), so `dim F₄ = 3`. From `dim F₄ = 3`: `dim F_j = j - 1` by strict growth
  (`F_ne_F_succ`) and `finrank_F_ge`, as in `ninea_dimsF` (helper `tenA_dims_of_F4`, applied to
  `T` and to `S`).
* `ten_setup`: as `nine_setup`: `opening`, `end_opening` (indices `n - 4, n - 5 = 10, 9`),
  `open_exists_col` + `cor_g`, `end_exists_row` + `end_row_poly`, rescaling.
* `ten_vA2x`, `ten_vA3x`: `pair_A_aeval_sub_mem_F` two or three times, `open_row_pair`
  (`k = 3`, `ℓ = 5` resp. `6`), `J (ϑ²)' = ϑ²` (`open_polyJ_derivative`, `ϑ(0) = 0`), integration
  by parts `ninea_ibp` with `σ(1) = 0`, `(J^m ϑ²)(0) = 0`.
* `ten_noshort`: `restrH u` is on stages 2..6 and annihilates `F₅` (`Ehat_orth_F`, `4 + 5 + 1 ≤ 10`),
  so `restrH u = 0` (`six_eq_zero`); then `tenA_e1` (the `Ê₄`, order-10 version of `ninea_e1`:
  `⟨ω t r⟩ = 0` for `deg r ≤ 4` by `open_row_pair` with `k = 4`, `ℓ = 5`; `orthTo_eq_zero 1 0 4`).
  `ten_noshort_col`: reflect (`ninea_reflVec_mem_Ehat`), as `ninea_col7`.
* `ten_path`: helper `tenA_A_entry` (`y` zero below index `m` ⇒ `(A y)_{m+1} = a_{m+1,m} y_m`),
  `open_A_vanish`, and `v` zero from index 9 on.
* `ten_c67`: `ten_path` and `ten_vA3x` with `E ≠ 0` give `a₇₆ ≠ 0`, `x₆ ≠ 0`. Rows `R₁ = v A`
  (row polynomial `J^*(σ²)' = -σ²`, `nineb_Jstar_derivative`) and `R₂ = v C - c₉ v` (row polynomial
  `(t - c₉)(σ²)'`), both in `Ê₄` and on stages 1..8. They are linearly independent (helper
  `tenA_rowpoly_zero`: a zero row of `Ê₄` has zero row polynomial, by `open_row_pair` with
  `ℓ = 5` and `orthTo_eq_zero 0 0 4`; then `-a σ² + b (t - c₉)(σ²)' = 0` forces `a = b = 0`
  because `ξ' ≠ 1`: divide by `σ`, evaluate at `1` and `ξ'`). `V₀ = (R₂)₈ R₁ - (R₁)₈ R₂`, or `R₁`
  if both entries are zero, is nonzero, in `Ê₄`, on stages 1..7; `(V₀)₇ ≠ 0` by `ten_noshort`.
  `V₀ (CA - AC - A²) x = 0` (`ninea_comm_mem_F`, `Ehat_orth_F` with `4 + 5 + 1 ≤ 10`),
  `V₀ A² x = 0` (supports), and `ninea_comm_entry` leaves `(c₇ - c₆)(V₀)₇ a₇₆ x₆ = 0`.
* `ten_c89`: `ten_c67` for `S = T.refl hD`, whose nodes are `1 - ξ'`, `1 - ξ`
  (`refl_c_apply`; `Fin.rev` maps 3, 9 to 10, 4), with `tenA_tenE_refl`; `S.c 5 = 1 - T.c 8`,
  `S.c 6 = 1 - T.c 7`.
* `tenA_tenE_refl`: `refl_ang_comp`, `refl_Jstar_comp`, `σ_{1-ξ}∘(1-t) = -ϑ_ξ`,
  `ϑ_{1-ξ'}∘(1-t) = -σ_{ξ'}`, and `ang_mul_polyJ` (`⟨P J Q⟩ = ⟨(J^* P) Q⟩`).
* `ten_quintic_half`: row `V (C - α)` (helper `tenA_row_shift`: `u - b P(C) ∈ F̂_k` ⇒
  `(u C - z u) - b ((t - z) P)(C) ∈ F̂_{k+1}`, used twice) on stages 1..5 with row polynomial
  `(t - α)(t - β)(σ²)'` of degree 5; `five_stage_orth` (`k = 5`, `5 + 5 ≤ 10`); transfer with
  `κ = -4` (`nineb_orthTo_transfer`, `nineb_omega_eq`):
  `t (t - ξ) (t - α)(t - β)(σ²)' = -4 · t (1 - t) · M · (t - (1 + ξ')/2)`.
* `ten_quintics`: the half for `S`, with `α_S = 1 - β`, `β_S = 1 - α`, `ξ_S = 1 - ξ'`,
  `ξ'_S = 1 - ξ`; `M_S ∘ (1 - t) = M`, `(t - (1 + ξ'_S)/2) ∘ (1 - t) = -(t - ξ/2)`;
  `orthTo_wt01_comp`, `orthTo_smul_iff`.
* `ten_ba`: helper `tenA_comm_mem_F` (degree-`m` version of `ninea_comm_mem_F`: `(CA - AC - A²) y
  ∈ F_{m+2}` for `y - P(C) η ∈ F_m`, `deg P ≤ m`); `(CA² - A²C - 2A³) x = D(Ax) + A(Dx)` with
  `D = CA - AC - A²`, so it lies in `F₆`; `Ehat_orth_F` (`3 + 6 + 1 ≤ 10`) gives
  `v (CA² - A²C) x = 2 v A³ x`. Supports: `V A (A x) = 0`, `v A (A X) = 0`, so
  `v C A² x = β v A² x` and `v A² C x = α v A² x`; then `ten_vA2x`, `ten_vA3x`.
* `ten_steps`: `ten_setup`; under `E ≠ 0`: `ten_c67`, `ten_c89`, `ten_quintics`, `ten_ba` with
  `α = c₆`, `β = c₈`.
* `IsMinimal.ten`: `fourteen` gives `n ≥ 14`; at `n = 14`, `ten_steps` with `tenE_pos`; case
  `ξ = 1 + ξ'`: `ten_exceptional` (after `subst`); otherwise `tenA_stand_generic` (later
  `ten_generic`). `HasOrder.ten`, `classical_ten` as `HasOrder.nine`, `classical_nine`.

## Checks of the TeX

* Constant factor (TeX 1022–1025): `(t - α)(t - β)(σ²)' ϑ = 2 (t - α)(t - β) σ σ' ϑ` and
  `σ ϑ = t (1 - t)(t - ξ)(t - ξ')`, `σ' = -2 (t - (1 + ξ')/2)`, so the product is
  `-4 · t(1 - t) · M · (t - (1 + ξ')/2)`; orthogonality is unaffected by the factor. Correct.
* Reflection (TeX 1013, 1026): `ξ̃ = c̃₄ = 1 - c₁₁ = 1 - ξ'`, `ξ̃' = c̃₁₀ = 1 - c₅ = 1 - ξ`,
  `c̃₆ = 1 - c₉`, `c̃₇ = 1 - c₈`, `c̃₈ = 1 - c₇`, `c̃₉ = 1 - c₆`; so `α̃ = 1 - β`, `β̃ = 1 - α`,
  `M̃(1 - t) = M(t)` and `(t - (1 + ξ̃')/2)(1 - t) = -(t - ξ/2)`. Matches eq:quintics.

## Gaps in the TeX

None that changes a statement. Remarks:
* TeX 1013 ("By reflection `c₈ = c₉`") applies the `E ≠ 0` argument to the reflected tableau,
  whose `E` is `E(1 - ξ', 1 - ξ)`. Over `ℝ` this is positive anyway; over a general field one needs
  `E(1 - ξ', 1 - ξ) = E(ξ, ξ')`, which holds (`tenA_tenE_refl`, proved in Lean [P]; also checked with sympy [X]) but is not
  stated in the TeX.
* TeX 1001–1002: the linear independence of `v A` and `v (C - c₉)` uses that a row of `Ê₄` with
  zero entries has zero row polynomial (pairing with `ℙ₅`) and `ξ' ≠ 1`; both are available but
  not spelled out.
