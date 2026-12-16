import RKShort.Situation
import RKShort.End
import RKShort.Reflect
import RKShort.Sep

/-!
# The transposed and reversed data of a minimal tableau (TeX 1098–1100, 1157–1178)

Blueprint: `lean/notes/short/sit2_blueprint.md` (Section 5). Helper prefix `tr_`.

Shared by situations (ii) (`SitEig.lean`) and (iii) (`SitNoEig.lean`). For a generalized tableau
`T`, transpose and reverse the stages as in the proof of `lem:typezero` (TeX 1098–1100):

* `T.trA = Π Aᵀ Π` (`T.Aᵀ.submatrix Fin.rev Fin.rev`, the same matrix as `refl_tr T.A`),
* `T.trD = 1 - c ∘ rev` (the diagonal of `Π (I - C) Π`),
* `T.trZ = b ∘ rev` (`Π bᵀ`),
* `T.trF k = Π F̂_kᵀ` (`(T.Fhat k).map (reflVec n)`),
* `T.trRow a = Π (C^a η)ᵀ` (the rows of fact (d), TeX 1178).

This file proves the facts of TeX 1158–1179 that hold in both situations (ii) and (iii), with no
hypothesis on `b μ̂₁` or on `ker A ∩ ker (I - C)`: the fields `strictLower`, `F_mono`, `A_mem`,
`D_mem`, `resid`, `delta`, `col_eig`, `pow_notMem`, `growth` of `Sit`, and for fact (d) the linear
independence of the rows `trRow a`, `a ≤ 3`, and their orthogonality to `trF (k + 1)` for
`k + 5 ≤ p`. Also `dim (trF k) = dim F̂_k`.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

open RK (Word Letter)

variable {K : Type*} [Field K]

namespace GTab

variable {n p : ℕ}

/-! ## The data -/

/-- `Π Aᵀ Π` (TeX 1098–1099): the stage matrix in transposed and reversed coordinates. -/
def trA (T : GTab K n) : Matrix (Fin n) (Fin n) K := T.Aᵀ.submatrix Fin.rev Fin.rev

/-- The diagonal of `D = Π (I - C) Π` (TeX 1098): `d_i = 1 - c_(rev i)`. -/
def trD (T : GTab K n) : Fin n → K := fun i => 1 - T.c i.rev

/-- `z = Π bᵀ` (TeX 1098): `z_i = b_(rev i)`. -/
def trZ (T : GTab K n) : Fin n → K := fun i => T.b i.rev

/-- `F_k = Π F̂_kᵀ` (TeX 1099–1100, 1158): the image of `F̂_k` under `v ↦ v ∘ rev`. -/
def trF (T : GTab K n) (k : ℕ) : Submodule K (Fin n → K) :=
  (T.Fhat k).map (reflVec (K := K) n).toLinearMap

/-- The row `Π (C^a η)ᵀ` of fact (d) (TeX 1178), as a row in the new coordinates. -/
def trRow (T : GTab K n) (a : ℕ) : Fin n → K := reflVec n (T.C ^ a *ᵥ T.η)

/-! ## Translation to rows of `T` -/

theorem tr_trA_eq (T : GTab K n) : T.trA = refl_tr T.A := rfl

theorem tr_trZ_eq (T : GTab K n) : T.trZ = reflVec n T.b := rfl

theorem tr_diag_eq (T : GTab K n) : diagonal T.trD = refl_tr (1 - T.C) := by
  ext i j
  rw [refl_tr_apply, diagonal_apply]
  by_cases h : i = j
  · subst h
    simp [trD, GTab.C]
  · have h' : j.rev ≠ i.rev := fun e => h (Fin.rev_injective e).symm
    simp [h, GTab.C, Matrix.sub_apply, Matrix.one_apply_ne h', diagonal_apply_ne _ h']

theorem tr_refl_tr_pow (M : Matrix (Fin n) (Fin n) K) (j : ℕ) :
    refl_tr (M ^ j) = refl_tr M ^ j := by
  induction j with
  | zero => rw [pow_zero, pow_zero, refl_tr_one]
  | succ j ih => rw [pow_succ, refl_tr_mul, ih, ← pow_succ']

theorem tr_pow_mulVec (M : Matrix (Fin n) (Fin n) K) (j : ℕ) (v : Fin n → K) :
    refl_tr M ^ j *ᵥ reflVec n v = reflVec n (v ᵥ* M ^ j) := by
  rw [← tr_refl_tr_pow, refl_tr_mulVec]

theorem tr_mem_iff (T : GTab K n) {k : ℕ} {y : Fin n → K} :
    y ∈ T.trF k ↔ reflVec n y ∈ T.Fhat k := by
  constructor
  · rintro ⟨v, hv, rfl⟩
    rw [LinearEquiv.coe_coe, refl_reflVec_reflVec]
    exact hv
  · intro h
    exact ⟨reflVec n y, h, by rw [LinearEquiv.coe_coe, refl_reflVec_reflVec]⟩

theorem tr_reflVec_mem_iff (T : GTab K n) {k : ℕ} {v : Fin n → K} :
    reflVec n v ∈ T.trF k ↔ v ∈ T.Fhat k := by
  rw [tr_mem_iff, refl_reflVec_reflVec]

theorem tr_reflVec_injective {u v : Fin n → K} (h : reflVec (K := K) n u = reflVec n v) :
    u = v := (reflVec (K := K) n).injective h

theorem tr_muHat_one (T : GTab K n) : T.muHat 1 = T.A - (1 - T.C) := by
  simp [muHat]

/-- `b P(C) η = ⟨P⟩` for `deg P ≤ p - 1` (the bushy order conditions). -/
theorem tr_dot_aeval [CharZero K] {T : GTab K n} (hT : T.HasOrder p) {P : K[X]}
    (hP : P.natDegree + 1 ≤ p) : (T.b ᵥ* Polynomial.aeval T.C P) ⬝ᵥ T.η = ang P := by
  have hm : P.natDegree ≤ p - 1 := by omega
  refine pair_poly_induction (m := p - 1)
    (fun P : K[X] => (T.b ᵥ* Polynomial.aeval T.C P) ⬝ᵥ T.η = ang P) ?_ ?_ ?_ ?_ hm
  · simp
  · intro P Q hP hQ
    rw [map_add, vecMul_add, add_dotProduct, hP, hQ, map_add]
  · intro a P hP
    rw [map_smul, vecMul_smul, smul_dotProduct, hP, map_smul]
  · intro i hi
    rw [Polynomial.aeval_X_pow, ← dotProduct_mulVec, ← T.word_replicate_C,
      hT (List.replicate i Letter.C) (by simp; omega), base_gamma_bush, alg_ang_X_pow]
    push_cast
    rw [one_div]

/-! ## Facts common to situations (ii) and (iii) -/

/-- `Π Aᵀ Π` is strictly lower triangular (TeX 1099). -/
theorem strictLower_trA (T : GTab K n) : RK.StrictLower T.trA := by
  intro i j hij
  simp only [trA, submatrix_apply, transpose_apply]
  exact T.strictLower _ _ (Fin.rev_le_rev.mpr hij)

/-- `F_k ⊆ F_{k+1}`. -/
theorem trF_mono (T : GTab K n) (k : ℕ) : T.trF k ≤ T.trF (k + 1) := by
  exact Submodule.map_mono (T.pair_Fhat_mono (Nat.le_succ k))

/-- `A F_k ⊆ F_{k+1}` (TeX 1160): from `F̂_k A ⊆ F̂_{k+1}`. -/
theorem trA_mem_trF (T : GTab K n) (k : ℕ) : ∀ y ∈ T.trF k, T.trA *ᵥ y ∈ T.trF (k + 1) := by
  rintro _ ⟨v, hv, rfl⟩
  rw [LinearEquiv.coe_coe, tr_trA_eq, refl_tr_mulVec, tr_reflVec_mem_iff]
  exact T.vecMul_A_mem_Fhat hv

/-- `D F_k ⊆ F_{k+1}` (TeX 1160): from `F̂_k C ⊆ F̂_{k+1}` and `F̂_k ⊆ F̂_{k+1}`. -/
theorem trD_mem_trF (T : GTab K n) (k : ℕ) :
    ∀ y ∈ T.trF k, diagonal T.trD *ᵥ y ∈ T.trF (k + 1) := by
  rintro _ ⟨v, hv, rfl⟩
  rw [LinearEquiv.coe_coe, tr_diag_eq, refl_tr_mulVec, tr_reflVec_mem_iff, vecMul_sub, vecMul_one]
  exact sub_mem (T.pair_Fhat_mono (Nat.le_succ k) hv) (T.vecMul_C_mem_Fhat hv)

/-- `eq:resid` for `j ≥ 1` (TeX 1161–1164): `(j+1) A D^j z - D^(j+1) z ∈ F_{j+1}`, the image of
the row `(j+1) b (I-C)^j A - b (I-C)^(j+1)`, whose row polynomial is zero. The identity also holds for `j = 0` (it is then `delta_mem_trF`);
the hypothesis `j ≥ 1` matches the field `Sit.resid` and the TeX. -/
theorem resid_mem_trF [CharZero K] (T : GTab K n) (j : ℕ) (_hj : 1 ≤ j) :
    ((j : K) + 1) • ((T.trA * diagonal T.trD ^ j) *ᵥ T.trZ) - diagonal T.trD ^ (j + 1) *ᵥ T.trZ ∈
      T.trF (j + 1) := by
  have hj1 : ((j : K) + 1) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero j
  have hdeg : ((1 - X : K[X]) ^ j).natDegree ≤ j := by
    have h1 : (1 - X : K[X]).natDegree ≤ 1 := by
      rw [show (1 - X : K[X]) = -X + 1 by ring]
      exact (natDegree_add_le _ _).trans (by simp)
    exact (natDegree_pow_le).trans (by nlinarith)
  have h := T.pair_aeval_A_sub_mem_Fhat hdeg
  have hJ : Jstar ((1 - X : K[X]) ^ j) = Polynomial.C (((j : K) + 1)⁻¹) * (1 - X) ^ (j + 1) := by
    have e := refl_Jstar_comp (X ^ j : K[X])
    rw [X_pow_comp, RK.polyJ_X_pow] at e
    rw [e, mul_comp, C_comp, X_pow_comp]
  have hA : Polynomial.aeval T.C ((1 - X : K[X]) ^ j) = (1 - T.C) ^ j := by simp
  have hA' : Polynomial.aeval T.C ((1 - X : K[X]) ^ (j + 1)) = (1 - T.C) ^ (j + 1) := by simp
  rw [hJ, hA, map_mul, aeval_C, hA', Algebra.algebraMap_eq_smul_one, smul_mul_assoc, one_mul,
    vecMul_smul] at h
  have h2 := Submodule.smul_mem _ ((j : K) + 1) h
  rw [smul_sub, smul_smul, mul_inv_cancel₀ hj1, one_smul] at h2
  rw [tr_mem_iff, ← mulVec_mulVec, tr_diag_eq, tr_trZ_eq, tr_trA_eq, tr_pow_mulVec, tr_pow_mulVec,
    refl_tr_mulVec, ← map_smul, ← map_sub, refl_reflVec_reflVec]
  exact h2

/-- `eq:resid`, `δ = A z - D z ∈ F_1` (TeX 1162): `δ` is the image of the row `b μ̂₁`. -/
theorem delta_mem_trF (T : GTab K n) :
    T.trA *ᵥ T.trZ - diagonal T.trD *ᵥ T.trZ ∈ T.trF 1 := by
  rw [tr_trZ_eq, tr_trA_eq, tr_diag_eq, refl_tr_mulVec, refl_tr_mulVec, ← map_sub,
    tr_reflVec_mem_iff, ← vecMul_sub, ← tr_muHat_one, Fhat_one]
  exact Submodule.mem_span_singleton_self _

/-- Fact (a) in situations (ii) and (iii) (TeX 1171–1174): `y ∈ F_k`, `k ≤ p - 1`, `A y = 0`,
`D y = λ y` imply `y = 0` (the row `Π yᵀ` lies in `F̂_k`, so it annihilates `η`; then the row
assertion of `cor:common-eigenvectors` with eigenvalue `1 - λ`). -/
theorem IsMinimal.col_eig_trF [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (k : ℕ)
    (hk : k + 1 ≤ p) : ∀ y ∈ T.trF k, ∀ lam : K,
      T.trA *ᵥ y = 0 → diagonal T.trD *ᵥ y = lam • y → y = 0 := by
  rintro _ ⟨v, hv, rfl⟩ lam hA hD
  rw [LinearEquiv.coe_coe] at hA hD ⊢
  rw [tr_trA_eq, refl_tr_mulVec, LinearEquiv.map_eq_zero_iff] at hA
  rw [tr_diag_eq, refl_tr_mulVec, ← map_smul] at hD
  have hD' := tr_reflVec_injective hD
  rw [vecMul_sub, vecMul_one] at hD'
  have hC : v ᵥ* T.C = (1 - lam) • v := by
    rw [sub_smul, one_smul, ← hD']; abel
  have hη : v ⬝ᵥ T.η = 0 :=
    hT.1.Fhat_orth_E (k := k) (ℓ := 0) (by omega) v hv T.η
      (Submodule.subset_span ⟨[], le_rfl, by simp⟩)
  rw [hT.row_eigen_eq_zero hA hC hη, map_zero]

/-- Fact (c) in situations (ii) and (iii) (TeX 1177): `D^l z ∉ F_k` for `l ≤ k ≤ p - 1` (pairing
the row `b (I-C)^l` with `η` gives `⟨(1-t)^l⟩ = 1/(l+1) ≠ 0`). -/
theorem HasOrder.pow_notMem_trF [CharZero K] {T : GTab K n} (hT : T.HasOrder p) (l k : ℕ)
    (hlk : l ≤ k) (hk : k + 1 ≤ p) : diagonal T.trD ^ l *ᵥ T.trZ ∉ T.trF k := by
  intro hmem
  rw [tr_trZ_eq, tr_diag_eq, tr_pow_mulVec, tr_reflVec_mem_iff] at hmem
  have h0 := hT.Fhat_orth_E (k := k) (ℓ := 0) (by omega) _ hmem T.η
    (Submodule.subset_span ⟨[], le_rfl, by simp⟩)
  have hdeg : ((X : K[X]) ^ l).comp (1 - X) = (1 - X) ^ l := X_pow_comp
  have hd : ((1 - X : K[X]) ^ l).natDegree + 1 ≤ p := by
    have h1 : (1 - X : K[X]).natDegree ≤ 1 := by
      rw [show (1 - X : K[X]) = -X + 1 by ring]
      exact (natDegree_add_le _ _).trans (by simp)
    have := (natDegree_pow_le (p := (1 - X : K[X])) (n := l)).trans (by nlinarith : l * _ ≤ l)
    omega
  have h1 := tr_dot_aeval hT hd
  have hA : Polynomial.aeval T.C ((1 - X : K[X]) ^ l) = (1 - T.C) ^ l := by simp
  rw [hA, h0, ← hdeg, refl_ang_comp, alg_ang_X_pow] at h1
  exact inv_ne_zero (by exact_mod_cast Nat.succ_ne_zero l) h1.symm

/-- `lem:growth` in situations (ii) and (iii) (TeX 1203): `F_k ≠ F_{k+1}` for `1 ≤ k ≤ p - 2`
(from `Fhat_ne_Fhat_succ`). -/
theorem IsMinimal.growth_trF [CharZero K] {T : GTab K n} (hT : T.IsMinimal p) (k : ℕ)
    (hk1 : 1 ≤ k) (hk : k + 2 ≤ p) : T.trF k ≠ T.trF (k + 1) := by
  intro h
  apply hT.Fhat_ne_Fhat_succ hk1 hk
  exact Submodule.map_injective_of_injective (reflVec (K := K) n).injective h

/-- `dim F_k = dim F̂_k` (TeX 1158: `v ↦ Π vᵀ` maps `F̂_k` onto `F_k`). -/
theorem finrank_trF (T : GTab K n) (k : ℕ) : finrank K (T.trF k) = finrank K (T.Fhat k) := by
  exact LinearEquiv.finrank_map_eq (reflVec (K := K) n) (T.Fhat k)

/-- Fact (d), independence (TeX 1178, `lem:sep` for the columns `C^a η`, `2·3 ≤ p`): the rows
`Π (C^a η)ᵀ`, `a ≤ 3`, are linearly independent. -/
theorem IsMinimal.linearIndependent_trRow [CharZero K] {T : GTab K n} (hT : T.IsMinimal p)
    (hp : 6 ≤ p) : LinearIndependent K (fun a : Fin 4 => T.trRow a) := by
  have hn : 0 < n := hT.pos (by omega)
  have hη := hT.eta_first_ne hn
  have hli : LinearIndependent K (fun a : Fin 4 => T.C ^ (a : ℕ) *ᵥ T.η) := by
    rw [Fintype.linearIndependent_iff]
    intro g hg
    let y : Word →₀ K := ∑ a : Fin 4, g a • Finsupp.single (List.replicate a Letter.C) 1
    have hy : y ∈ exprLE K 3 := Submodule.sum_mem _ fun a _ =>
      Submodule.smul_mem _ _ (single_mem_exprLE (by simp; omega) 1)
    have hcol : T.col y = T.col 0 := by
      simp only [y, map_sum, map_smul, col_single, one_smul, word_replicate_C, map_zero]
      exact hg
    have hpoly := hT.1.colPoly_unique hn hη (ℓ := 3) (by omega) hy (zero_mem _) hcol
    simp only [y, map_sum, map_smul, colPoly_single, one_smul, wpoly_replicate_C_one,
      map_zero] at hpoly
    intro a
    have hc := congrArg (fun P : K[X] => P.coeff a) hpoly
    simp only [finsetSum_coeff, coeff_zero] at hc
    rw [Finset.sum_eq_single a (fun b _ hb => by
        have hb' : (a : ℕ) ≠ b := fun e => hb (Fin.ext e.symm)
        simp [coeff_X_pow, hb'])
      (fun h => absurd (Finset.mem_univ a) h)] at hc
    simpa [coeff_X_pow] using hc
  exact hli.map' (reflVec (K := K) n).toLinearMap (LinearEquiv.ker _)

/-- Fact (d), orthogonality (TeX 1178): for `a ≤ 3` and `k + 5 ≤ p`, the row `Π (C^a η)ᵀ`
annihilates `F_{k+1}` (`F̂_{k+1} E_a = 0` since `(k+1) + a ≤ p - 1`). -/
theorem HasOrder.trRow_annihilates [CharZero K] {T : GTab K n} (hT : T.HasOrder p) {k a : ℕ}
    (ha : a ≤ 3) (hk : k + 5 ≤ p) : Annihilates (T.trRow a) (T.trF (k + 1)) := by
  rintro _ ⟨v, hv, rfl⟩
  rw [LinearEquiv.coe_coe, trRow, refl_dot_reflVec, dotProduct_comm]
  exact hT.Fhat_orth_E (k := k + 1) (ℓ := a) (by omega) v hv _
    (Submodule.subset_span ⟨List.replicate a Letter.C,
      by simp only [List.length_replicate]; omega,
      by rw [word_replicate_C]⟩)

end GTab

end RKShort

end
