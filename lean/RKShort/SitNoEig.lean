import RKShort.SitTr

/-!
# Situation (iii): `b μ̂₁ ≠ 0` and `ker A ∩ ker (I - C) = 0` (TeX 1158, 1100–1104, 1151–1179)

`IsMinimal.exists_sit_noEig`: for a minimal generalized tableau `T` of order `p` with no nonzero `x`
satisfying `A x = 0`, `C x = x`, transpose and reverse the stages (TeX 1100–1102):
`A' = Π Aᵀ Π`, `D = Π (I - C) Π`, `z = Π bᵀ`, `F_k = Π F̂_kᵀ` (`trA`, `trD`, `trZ`, `trF` of
`RKShort/SitTr.lean`), with all stages relevant (`s0 = 0`). These data satisfy the facts of
TeX 1159–1179 collected in `Sit` (`RKShort/Situation.lean`), and `dim F_k = dim F̂_k`.

The facts common to situations (ii) and (iii) (`strictLower`, `F_mono`, `A_mem`, `D_mem`, `resid`,
`delta`, (a) `col_eig`, (c) `pow_notMem`, `growth`, the dimension) come from `SitTr.lean`. This file
proves the rest:

* `F_irrel`: vacuous (`s0 = 0`).
* (b) `row_eig` (`sit_row_eig_noEig`): with `x = Π uᵀ` (a column of `T`): `A x = 0`,
  `C x = (1 - λ) x`, and `0 = u δ = -λ (u z) = -λ (b x)`. If `λ = 0`, then `C x = x` and `x = 0` by
  `hker`; if `b x = 0`, then `x = 0` by `col_eigen_eq_zero` (part (a) of the proof of
  `lem:typezero`, TeX 1104). Only `u δ = 0` is used, i.e. orthogonality to `F_1 ⊆ F_2`.
* (d) `annih` (`sit_annih_noEig`): the rows `Π (C^a η)ᵀ`, `a ≤ 3`, are linearly independent and
  annihilate `F_{k+1}`; all stages are relevant, so they give four dimensions (TeX 1178).

The hypothesis `hb : b μ̂₁ ≠ 0` belongs to the TeX's situation (iii) but is not used in the proof.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

namespace GTab

variable {n p : ℕ}

/-! ## Helpers -/

/-- `restrFrom 0 = id`. -/
theorem sit_restrFrom_zero (v : Fin n → K) : restrFrom 0 v = v := by
  funext i
  simp [restrFrom]

/-- `Π Aᵀ Π = refl_tr A`. -/
theorem sit_trA_eq (T : GTab K n) : T.trA = refl_tr T.A := rfl

/-- `D = Π (I - C) Π = refl_tr (1 - C)`. -/
theorem sit_diag_trD (T : GTab K n) : diagonal T.trD = refl_tr (1 - T.C) := by
  ext i j
  rw [refl_tr_apply]
  by_cases h : i = j
  · subst h
    simp [trD, GTab.C]
  · have h' : j.rev ≠ i.rev := fun e => h (Fin.rev_injective e).symm
    simp [GTab.C, diagonal_apply_ne _ h, one_apply_ne h', diagonal_apply_ne _ h']

/-- Fact (b) in situation (iii) (TeX 1176, by part (a) of the proof of `lem:typezero`, TeX 1104):
a row `u` with `u δ = 0`, `u A' = 0` and `u D = λ u` is zero, when no `x ≠ 0` has `A x = 0` and
`C x = x`. With `x = Π uᵀ`: `A x = 0`, `C x = (1 - λ) x`, and `0 = u δ = -λ (b x)`; if `λ = 0`,
`hker` applies, and if `b x = 0`, `cor:common-eigenvectors`. -/
theorem IsMinimal.sit_row_eig_noEig {T : GTab K n} (hT : T.IsMinimal p)
    (hker : ∀ x, T.A *ᵥ x = 0 → T.C *ᵥ x = x → x = 0) (u : Fin n → K) (lam : K)
    (hδ : u ⬝ᵥ (T.trA *ᵥ T.trZ - diagonal T.trD *ᵥ T.trZ) = 0) (hA : u ᵥ* T.trA = 0)
    (hD : u ᵥ* diagonal T.trD = lam • u) : u = 0 := by
  -- `u δ = -λ (u z)`
  have e1 : lam * (u ⬝ᵥ T.trZ) = 0 := by
    rw [dotProduct_sub, dotProduct_mulVec, dotProduct_mulVec, hA, hD, zero_dotProduct,
      smul_dotProduct, smul_eq_mul, zero_sub, neg_eq_zero] at hδ
    exact hδ
  set x : Fin n → K := reflVec n u with hx
  have hux : u = reflVec n x := (refl_reflVec_reflVec u).symm
  have hAx : T.A *ᵥ x = 0 := by
    rw [hux, sit_trA_eq, refl_vecMul_tr] at hA
    exact (reflVec n).map_eq_zero_iff.mp hA
  have hDx : (1 - T.C) *ᵥ x = lam • x := by
    rw [hux, sit_diag_trD, refl_vecMul_tr, ← map_smul] at hD
    exact (reflVec n).injective hD
  have hCx : T.C *ᵥ x = (1 - lam) • x := by
    rw [sub_mulVec, one_mulVec] at hDx
    rw [sub_smul, one_smul, ← hDx, sub_sub_cancel]
  have hxz : u ⬝ᵥ T.trZ = x ⬝ᵥ T.b := by
    rw [hux]
    exact refl_dot_reflVec x T.b
  rw [hxz] at e1
  have hx0 : x = 0 := by
    rcases mul_eq_zero.mp e1 with h | h
    · rw [h, sub_zero, one_smul] at hCx
      exact hker x hAx hCx
    · exact hT.col_eigen_eq_zero hAx hCx (by rw [dotProduct_comm]; exact h)
  rw [hux, hx0, map_zero]

/-- Fact (d) in situation (iii) (TeX 1178): all stages are relevant, and the four independent rows
`Π (C^a η)ᵀ`, `a ≤ 3`, annihilate `F_{k+1}`; so the space has dimension at least four. -/
theorem IsMinimal.sit_annih_noEig [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) {k : ℕ}
    (hk : 5 ≤ k) (hkp : k + 5 ≤ p) : 3 ≤ finrank K (relAnn 0 (T.trF (k + 1))) := by
  have hli := hT.linearIndependent_trRow (by omega)
  have hle : Submodule.span K (Set.range fun a : Fin 4 => T.trRow a) ≤
      relAnn 0 (T.trF (k + 1)) := by
    refine Submodule.span_mono ?_
    rintro _ ⟨a, rfl⟩
    exact ⟨fun i hi => absurd hi (Nat.not_lt_zero _),
      hT.1.trRow_annihilates (by have := a.isLt; omega) hkp⟩
  have h4 := finrank_span_eq_card hli
  rw [Fintype.card_fin] at h4
  have := Submodule.finrank_mono hle
  omega

/-! ## Situation (iii) -/

/-- **Situation (iii)** (TeX 1158, with the coordinates of TeX 1100–1102 and the facts of
TeX 1159–1179): if `b μ̂₁ ≠ 0` and `ker A ∩ ker (I - C) = 0`, the reversed transpose
`A' = Π Aᵀ Π`, `D = Π (I - C) Π`, `z = Π bᵀ`, `F_k = Π F̂_kᵀ` (`trA`, `trD`, `trZ`, `trF` of
`SitTr.lean`) gives a `Sit` with all stages relevant (`s0 = 0`), these data, and
`dim F_k = dim F̂_k`.

The hypothesis `hb` (`b μ̂₁ ≠ 0`) is part of the TeX's situation (iii) but is not used in the
proof. -/
theorem IsMinimal.exists_sit_noEig [CharZero K] {T : GTab K n} (hT : T.IsMinimal p)
    (_hb : T.b ᵥ* T.muHat 1 ≠ 0) (hker : ∀ x, T.A *ᵥ x = 0 → T.C *ᵥ x = x → x = 0) :
    ∃ S : Sit K n, S.p = p ∧ S.s0 = 0 ∧ S.A = T.trA ∧ S.d = T.trD ∧ S.z = T.trZ ∧
      (∀ k, S.F k = T.trF k) ∧ ∀ k, finrank K (S.F k) = finrank K (T.Fhat k) := by
  refine ⟨
    { A := T.trA, d := T.trD, z := T.trZ, F := T.trF, p := p, s0 := 0, s0_le := Nat.zero_le 1,
      strictLower := T.strictLower_trA, F_mono := T.trF_mono, A_mem := T.trA_mem_trF,
      D_mem := T.trD_mem_trF, resid := T.resid_mem_trF, delta := T.delta_mem_trF,
      F_irrel := ?_, col_eig := hT.col_eig_trF, row_eig := ?_,
      pow_notMem := hT.1.pow_notMem_trF, annih := ?_, growth := hT.growth_trF },
    rfl, rfl, rfl, rfl, rfl, fun _ => rfl, T.finrank_trF⟩
  · -- F_irrel: no irrelevant stages
    intro k y hy i hi
    exact absurd hi (Nat.not_lt_zero _)
  · -- (b) row_eig
    intro u lam _ hF hA hD
    rw [sit_restrFrom_zero] at hA hD
    exact hT.sit_row_eig_noEig hker u lam (hF _ (T.trF_mono 1 T.delta_mem_trF)) hA hD
  · -- (d) annih
    intro k hk hkp
    exact hT.sit_annih_noEig hk hkp

end GTab

end RKShort

end
