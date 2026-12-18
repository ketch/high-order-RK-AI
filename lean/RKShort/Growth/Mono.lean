import RKShort.Growth.Rows

/-!
# Growth bounds: spaces with `J W ⊆ t W` are spanned by monomials

The last step of [G10] Lemma 1 (iii) (`realization/growth10/NOTES.md`): if `JW = tW`, the map
`w ↦ (J w)/t` sends `W` into itself and multiplies `t^i` by `1/(i+1)`; these numbers are distinct, so
`W` is spanned by monomials. Used for Lemma 1 (iii), Lemma 3 and Lemma 4 (i) (blueprint Section 5.2).
Helper prefix `grH_`.
-/

open Polynomial Module

noncomputable section

namespace RKShort

variable {K : Type*} [Field K]

/-- `T p = ∑ p_i/(i+1) t^i`, so that `J p = t · T p`. -/
def grH_T : K[X] →ₗ[K] K[X] :=
  Polynomial.lsum (fun k => ((k : K) + 1)⁻¹ • Polynomial.monomial k)

theorem grH_T_coeff (p : K[X]) (i : ℕ) : (grH_T p).coeff i = ((i : K) + 1)⁻¹ * p.coeff i := by
  induction p using Polynomial.induction_on' with
  | add p q hp hq => rw [map_add, coeff_add, hp, hq, coeff_add, mul_add]
  | monomial k a =>
    have hm : grH_T (Polynomial.monomial k a) = ((k : K) + 1)⁻¹ • Polynomial.monomial k a := by
      simp only [grH_T, lsum_apply]
      rw [sum_monomial_index]
      · rfl
      · simp
    rw [hm, smul_eq_C_mul, coeff_C_mul, coeff_monomial, Finsupp.single_apply]
    split_ifs with h
    · subst h; ring
    · ring

theorem grH_J_eq (p : K[X]) : RK.polyJ p = X * grH_T p := by
  ext i
  rcases i with _ | i
  · rw [coeff_X_mul_zero]
    simpa [RK.polyJ, lsum_apply] using grA_coeff_polyJ_zero (K := K) p
  · rw [coeff_X_mul, grH_T_coeff, grA_coeff_polyJ_succ]

/-- If `J W ⊆ t W` (and `W ⊆ V_k`), then every monomial component of an element of `W` lies in `W`. -/
theorem grH_monomial_of_JX [CharZero K] {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k)
    (hJ : W.map RK.polyJ ≤ W.map (LinearMap.mulLeft K (X : K[X]))) {w : K[X]} (hw : w ∈ W)
    (m : ℕ) : Polynomial.monomial m (w.coeff m) ∈ W := by
  classical
  -- `T` maps `W` into itself
  have hT : ∀ q ∈ W, grH_T q ∈ W := by
    intro q hq
    obtain ⟨q', hq', he⟩ := hJ ⟨q, hq, rfl⟩
    have he' : X * q' = X * grH_T q := by
      rw [← grH_J_eq]; simpa using he
    rwa [← mul_left_cancel₀ X_ne_zero he']
  -- products of `(T - (i+1)⁻¹)` over a finite set
  have hprod : ∀ s : Finset ℕ, ∃ q ∈ W, ∀ j, q.coeff j =
      (∏ i ∈ s, (((j : K) + 1)⁻¹ - ((i : K) + 1)⁻¹)) * w.coeff j := by
    intro s
    induction s using Finset.induction_on with
    | empty => exact ⟨w, hw, fun j => by simp⟩
    | insert a s ha ih =>
      obtain ⟨q, hq, hqc⟩ := ih
      refine ⟨grH_T q - ((a : K) + 1)⁻¹ • q, sub_mem (hT q hq) (W.smul_mem _ hq), fun j => ?_⟩
      rw [coeff_sub, smul_eq_C_mul, coeff_C_mul, grH_T_coeff, hqc, Finset.prod_insert ha]
      ring
  have hdeg : w.natDegree ≤ k := (grA_mem_grV (hW hw)).1
  by_cases hmk : k < m
  · rw [coeff_eq_zero_of_natDegree_lt (by omega), map_zero]
    exact W.zero_mem
  obtain ⟨q, hq, hqc⟩ := hprod ((Finset.range (k + 1)).erase m)
  set c : K := ∏ i ∈ (Finset.range (k + 1)).erase m, (((m : K) + 1)⁻¹ - ((i : K) + 1)⁻¹) with hc
  have hc0 : c ≠ 0 := by
    rw [hc, Finset.prod_ne_zero_iff]
    intro i hi h
    have hne : i ≠ m := Finset.ne_of_mem_erase hi
    have h1 : ((m : K) + 1) = ((i : K) + 1) := by
      have := sub_eq_zero.1 h
      exact inv_injective this
    have h2 : (m : K) = i := by linear_combination h1
    exact hne (Nat.cast_injective h2).symm
  have hqeq : q = c • Polynomial.monomial m (w.coeff m) := by
    ext j
    rw [hqc, smul_eq_C_mul, coeff_C_mul, coeff_monomial, Finsupp.single_apply]
    by_cases hjm : m = j
    · subst hjm; simp [hc]
    · rw [if_neg hjm, mul_zero]
      by_cases hjk : j ≤ k
      · rw [Finset.prod_eq_zero (i := j) (Finset.mem_erase.2 ⟨fun h => hjm h.symm,
          Finset.mem_range.2 (by omega)⟩) (sub_self _), zero_mul]
      · rw [coeff_eq_zero_of_natDegree_lt (by omega), mul_zero]
  have := W.smul_mem c⁻¹ hq
  rwa [hqeq, smul_smul, inv_mul_cancel₀ hc0, one_smul] at this

/-- If `dim (JW + tW) ≤ dim W` (the case `dim Φ_0(W) = 2` of [G10] Lemma 1 (iii)), then `JW ⊆ tW`. -/
theorem grH_JX_of_finrank [CharZero K] {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k)
    (h : finrank K ↥(W.map RK.polyJ ⊔ W.map (LinearMap.mulLeft K (X : K[X]))) ≤ finrank K W) :
    W.map RK.polyJ ≤ W.map (LinearMap.mulLeft K (X : K[X])) := by
  have := grA_W_fd hW
  have e1 := (Submodule.equivMapOfInjective _ grA_polyJ_injective W).finrank_eq
  have e2 := (Submodule.equivMapOfInjective _ (grA_X_injective (K := K)) W).finrank_eq
  have hle : W.map (LinearMap.mulLeft K (X : K[X])) ≤
      W.map RK.polyJ ⊔ W.map (LinearMap.mulLeft K (X : K[X])) := le_sup_right
  have heq := Submodule.eq_of_le_of_finrank_le hle (by omega)
  rw [heq]
  exact le_sup_left

/-- [G10] Lemma 1 (iii), in the form used later: if `dim (JW + tW) ≤ dim W` for `W ⊆ V_k`, then `W`
contains the monomial components of its elements (it is spanned by monomials). -/
theorem grH_L1iii [CharZero K] {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k)
    (h : finrank K ↥(W.map RK.polyJ ⊔ W.map (LinearMap.mulLeft K (X : K[X]))) ≤ finrank K W)
    {w : K[X]} (hw : w ∈ W) (m : ℕ) : Polynomial.monomial m (w.coeff m) ∈ W :=
  grH_monomial_of_JX hW (grH_JX_of_finrank hW h) hw m

/-- [G10] Lemma 1 (ii)/(iii) combined, the form used for Lemma 4 (i): if `W ⊆ V_k` is regular and
not spanned by monomials, every `f ∈ Φ_0(W)` is, on `Q₁(W)`, a multiple of the coefficient of the
lowest order `o` of `W`. -/
theorem grH_phi0_coeff [CharZero K] {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k)
    (hreg : finrank K ↥(grQ1 W) = finrank K W + 2)
    (hnm : ¬ ∀ w ∈ W, ∀ m, Polynomial.monomial m (w.coeff m) ∈ W)
    {o : ℕ} (hlow : ∀ w ∈ W, ∀ i < o, w.coeff i = 0) {w₀ : K[X]} (hw₀ : w₀ ∈ W)
    (ho : w₀.coeff o ≠ 0) {f : K[X] →ₗ[K] K} (hf : f ∈ grPhi W 0) :
    ∃ c : K, ∀ v ∈ grQ1 W, f v = c * v.coeff o := by
  have hWfd := grA_W_fd hW
  set H := W.map RK.polyJ ⊔ W.map (LinearMap.mulLeft K (X : K[X])) with hH
  -- `H` has dimension at least `dim W + 1`
  have hHge : finrank K W + 1 ≤ finrank K H := by
    by_contra hlt
    have hle : finrank K H ≤ finrank K W := by omega
    exact hnm fun w hw m => grH_L1iii hW hle hw m
  have hHQ : H ≤ grQ1 W := sup_le
    (fun v ⟨w, hw, hv⟩ => hv ▸ grA_Q1_J hw) (fun v ⟨w, hw, hv⟩ => hv ▸ grA_Q1_X hw)
  have hQfd : FiniteDimensional K (grQ1 W) := grA_fd (k + 1) (fun q hq => by
    have hle : grQ1 W ≤ grV (k + 1) := by
      refine sup_le (sup_le (fun v hv => ?_) ?_) ?_
      · exact Sit.grC_mem_grV ((grA_mem_grV (hW hv)).1.trans (by omega)) (grA_mem_grV (hW hv)).2
      · rintro v ⟨w, hw, rfl⟩
        exact Sit.grC_grV_X (hW hw)
      · rintro v ⟨w, hw, rfl⟩
        exact Sit.grC_grV_J (hW hw)
    exact (grA_mem_grV (hle hq)).1)
  have hHfd : FiniteDimensional K H := Submodule.finiteDimensional_of_le hHQ
  -- the coefficient of `t^o` vanishes on `H`
  have hφH : ∀ v ∈ H, v.coeff o = 0 := by
    intro v hv
    obtain ⟨y, ⟨w, hw, rfl⟩, z, ⟨w', hw', rfl⟩, rfl⟩ := Submodule.mem_sup.1 hv
    rw [coeff_add]
    have h1 : (RK.polyJ w).coeff o = 0 := by
      rcases o with _ | o
      · exact grA_coeff_polyJ_zero w
      · rw [grA_coeff_polyJ_succ, hlow w hw o (by omega), mul_zero]
    have h2 : (LinearMap.mulLeft K (X : K[X]) w').coeff o = 0 := by
      rcases o with _ | o
      · simp
      · simp only [LinearMap.mulLeft_apply]
        rw [coeff_X_mul, hlow w' hw' o (by omega)]
    rw [h1, h2, add_zero]
  have hw₀H : w₀ ∉ H := fun h => ho (hφH w₀ h)
  have hsup : H ⊔ K ∙ w₀ = grQ1 W := by
    refine Submodule.eq_of_le_of_finrank_le (sup_le hHQ ?_) ?_
    · rw [Submodule.span_singleton_le_iff_mem]; exact grA_Q1_left hw₀
    · rw [grA_finrank_sup_singleton hw₀H]; omega
  -- `f` vanishes on `H`
  have hfH : ∀ v ∈ H, f v = 0 := by
    intro v hv
    obtain ⟨y, ⟨w, hw, rfl⟩, z, ⟨w', hw', rfl⟩, rfl⟩ := Submodule.mem_sup.1 hv
    have h2 := (hf w' hw').2
    simp only [map_zero, sub_zero] at h2
    simp only [map_add, (hf w hw).1, LinearMap.mulLeft_apply, h2, add_zero]
  refine ⟨f w₀ / w₀.coeff o, fun v hv => ?_⟩
  rw [← hsup] at hv
  obtain ⟨h, hh, y, hy, rfl⟩ := Submodule.mem_sup.1 hv
  obtain ⟨a, rfl⟩ := Submodule.mem_span_singleton.1 hy
  rw [map_add, hfH h hh, coeff_add, hφH h hh, map_smul, smul_eq_mul, zero_add, zero_add,
    smul_eq_C_mul, coeff_C_mul]
  field_simp

end RKShort

end
