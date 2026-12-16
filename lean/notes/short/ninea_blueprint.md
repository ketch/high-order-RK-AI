# Blueprint, part ninea (round 4; item 18, first half): thm:nine, Steps 1–3 to the case split

File: `lean/RKShort/NineSetup.lean`. Helper prefix `ninea_`. TeX: `writeup/proof/short_proofs.tex`
845–889 (working-tree version of 2026-12-16). Imports: rounds 1–3, `RKShort.Six` (part six) and
`RKShort.EndOpening` (part eight), both with accepted statements and proofs in progress. No stand-ins.

**Status (2026-12-16):** statements accepted and frozen; all proofs done, no `sorry`.
`lake build RKShort.NineSetup` passes with no warnings (with the proved `Six.lean` and
`EndOpening.lean`). `#print axioms` of `nine_D1`, `nine_dims`, `nine_setup`, `nine_square`:
`[propext, Classical.choice, Quot.sound]`. About 500 Lean lines.

Helpers (all `ninea_`): `ninea_refl_refl`, `ninea_reflVec_mem_Ehat`, `ninea_dimsF`, `ninea_e1`,
`ninea_row6`, `ninea_col7`, `ninea_comm_mem_F`, `ninea_comm_entry`, `ninea_polyJ_eval_zero`,
`ninea_ibp`, `ninea_deg_g`, `ninea_deg_sq`, `ninea_deg_omega`. The identity `tJ - Jt = J²` is
`RK.polyJ_X_mul` (RKBound); `nine_dims` uses `finrank_refl_F` from EndOpening.

## Conventions

* TeX stage `i` is index `i - 1`. Entries at fixed stages are stated as
  `∀ i : Fin n, (i : ℕ) = 3 → …` (as in `IsMinimal.opening`), so no proof of `3 < n` appears in a
  statement. Supports via `SupportedOn` (1-based).
* `ϑ = X * (X - C ξ)`, `g = derivative (ϑ ^ 2)`; `σ = (1 - X) * (X - C ξ')`, `ω = derivative (σ ^ 2)`.
* `T : GTab K n`, `[CharZero K]`, `hT : T.IsMinimal 9`, `hn : n = 12`.

## Public statements

1. `IsMinimal.nine_D1` (Step 1, TeX 851–857): `T.b ᵥ* T.muHat 1 = 0`.
2. `IsMinimal.nine_dims` (TeX 847–849, 859–860):
   `(∀ j, 1 ≤ j → j ≤ 4 → finrank K (T.F j) + 1 = j) ∧ (∀ j, … finrank K (T.Fhat j) + 1 = j)`.
3. `structure NineSetup T ξ ξ' x v : Prop` with fields `c45` (`c₄ = c₅ = ξ`), `xi_ne` (`ξ ≠ 0`),
   `c89` (`c₈ = c₉ = ξ'`), `xi'_ne` (`ξ' ≠ 1`), `x_mem` (`x ∈ E₃`), `x_supp` (`SupportedOn x 6 12`),
   `x_poly` (`x - g(C) η ∈ F₃`), `x6` (`x₆ ≠ 0`), `v_mem` (`v ∈ Ê₃`), `v_supp` (`SupportedOn v 1 7`),
   `v_poly` (`v - b ω(C) ∈ F̂₃`), `v7` (`v₇ ≠ 0`), `split`
   (`(∀ i j, i = 6 → j = 5 → T.A i j = 0) ∨ (∀ i j, i = 5 → j = 6 → T.c i = T.c j)`).
   `IsMinimal.nine_setup`: `∃ ξ ξ' x v, T.NineSetup ξ ξ' x v`.
   Why a structure: thirteen named fields are easier to use in part nineb (`h.v_supp`, `h.split`)
   than a conjunction chain, and adding a field later would not renumber the others.
4. Optional eq:square (TeX 877–881), `HasOrder.nine_square` (needs only `T.HasOrder 9` and
   `NineSetup`): `v ⬝ᵥ (A *ᵥ (A *ᵥ x)) = -ang (σ ^ 2 * ϑ ^ 2)`. The real-field negativity is not
   stated (part nineb's theorem does not need it).

## Proof plan

* `ninea_dimsF`: `count_odd` (q = 4) gives `9 + dim F₄ ≤ 12`; `finrank_F_ge` gives `j ≤ dim F_j + 1`;
  strict growth `F_j < F_{j+1}` (`F_ne_F_succ`, `pair_F_mono`) gives `dim F_j + (4 - j) ≤ dim F₄`.
* `ninea_e1` (Step 1, first part): a row of `Ê₃` with all entries but the first zero is zero.
  Expression `y` (`mem_Ehat_iff`), `ω = rowPoly y`, `deg ω ≤ 3`; `open_row_pair` with
  `Q = X^k` (`k ≤ 4`) and `c₁ = 0` give `⟨ω t^k⟩ = 0`, so `OrthTo X 3 ω`, `ω = 0`
  (`orthTo_eq_zero 1 0 3`); then `v η = ⟨ω⟩ = 0` and `η₁ ≠ 0`.
* `nine_D1`: `V = Ê₃ ⊔ span{e₁}` annihilates `F₅` (`Ehat_orth_F`, `F_apply_zero`);
  `dim V = dim Ê₃ + 1` by `ninea_e1`; `finrank_add_finrank_le_of_orth` and `six_finrank` give
  `dim Ê₃ ≤ 6`; `finrank_Ehat` (k = 3) and `finrank_Fhat_ge` (j = 3) give
  `dim Ê₃ ≥ 6 + [b μ̂₁ ≠ 0]`.
* `nine_dims`, `F̂` part: `T.refl hD` is minimal of order 9 (`refl_isMinimal`), so `ninea_dimsF`
  applies to it; `finrank_refl_F` (EndOpening) transfers the dimensions.
* `ninea_row_v7` (TeX 883–884): `v ∈ Ê₃`, `SupportedOn v 1 6` ⇒ `v = 0`: `restrH v` is on stages
  2..6 and annihilates `F₅` (`open_restrH_dot`, `F_apply_zero`, `Ehat_orth_F` with 3 + 5 + 1 ≤ 9),
  so it is zero by `six_eq_zero`; then `ninea_e1`.
* `ninea_col_x6` ("by reflection", TeX 884): `x ∈ E₃`, `SupportedOn x 7 12` ⇒ `x = 0`: apply
  `ninea_row_v7` to `S = T.refl hD` and `reflVec x ∈ S.Ehat 3` (from `map_Ehat_refl` for `S` and
  `ninea_refl_refl : (T.refl hD).refl _ = T`, to be proved by `cases` and `Fin.rev_rev`).
  Chosen over a direct column argument, which would need a reflected `lem:six`.
* Column `x`: `open_exists_col` + `cor_g` give `x` with polynomial `a • g`, `a ≠ 0`; take `a⁻¹ • x`.
  Row `v`: `end_exists_row` + `end_row_poly`, scaled the same way. `ξ` from `opening`, `ξ'` from
  `end_opening` (indices `n - 4`, `n - 5` = 8, 7).
* `split` (TeX 885–887): `tJ - Jt = J²` on polynomials (`X * J P - J (X * P) = J (J P)`, by
  monomials); with `pair_A_aeval_sub_mem_F`, `A_mulVec_mem_F`, `C_mulVec_mem_F`:
  `(CA - AC - A²) x ∈ F₅`, so `v` annihilates it (`Ehat_orth_F`). `v A² x = 0` by supports
  (`open_A_vanish` twice). `v (CA - AC) x = Σ v_i (c_i - c_j) a_ij x_j` has the single term
  `(i, j) = (6, 5)` (0-based) by supports and strict lower triangularity.
* `nine_square`: `A² x - (J² g)(C) η ∈ F₅`, `open_row_pair` (k = 3, ℓ = 5), `J g = ϑ²`
  (`open_polyJ_derivative`), integration by parts
  `⟨P' Q⟩ + ⟨P Q'⟩ = (PQ)(1) - (PQ)(0)` (`refl_eval_one_polyJ`, `open_polyJ_derivative`) with
  `σ(1) = 0`, `(J ϑ²)(0) = 0`.

## Gaps in the TeX

None found so far. Remarks: Step 1's "counting this additional row" needs `e₁ ∉ Ê₃`, which the TeX
proves; the `v₇ ≠ 0` argument uses `lem:six` for `restrH v` and Step 1's `e₁ ∉ Ê₃`, not
`b μ̂₁ = 0`.
