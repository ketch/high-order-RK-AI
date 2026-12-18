import RKShort.Growth.Mono
import RKShort.Growth.Tail4

/-!
# Growth bounds: [G10] Lemma 4 (i) (two node-0 stages)

[G10] Lemma 4 (i) (`realization/growth10/NOTES.md`): in a block without alpha and down stages, two new
stages with node `0` at regular states that are not spanned by monomials are impossible. Helper prefix
`grH_` (as `Mono.lean`). Blueprint Section 12 (resume plan for `Tail4.lean`).
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K] {n : ℕ}

/-- If the elements of `W` have no coefficients below `o`, neither do those of `Q₁(W)`. -/
theorem grH_Q1_low [CharZero K] {W : Submodule K K[X]} {o : ℕ}
    (hlow : ∀ w ∈ W, ∀ i < o, w.coeff i = 0) : ∀ v ∈ grQ1 W, ∀ i < o, v.coeff i = 0 := by
  intro v hv i hi
  obtain ⟨y, hy, z, ⟨w, hw, rfl⟩, rfl⟩ := Submodule.mem_sup.1 hv
  obtain ⟨y1, hy1, y2, ⟨w', hw', rfl⟩, rfl⟩ := Submodule.mem_sup.1 hy
  rw [coeff_add, coeff_add, hlow y1 hy1 i hi]
  have h2 : (LinearMap.mulLeft K (X : K[X]) w').coeff i = 0 := by
    rcases i with _ | i
    · simp
    · simp only [LinearMap.mulLeft_apply]
      rw [coeff_X_mul, hlow w' hw' i (by omega)]
  have h3 : (RK.polyJ w).coeff i = 0 := by
    rcases i with _ | i
    · exact grA_coeff_polyJ_zero w
    · rw [grA_coeff_polyJ_succ, hlow w hw i (by omega), mul_zero]
  rw [h2, h3, add_zero, add_zero]

/-- If `(t - λ) w` has no coefficients up to `o₂`, then `w` has none up to `o₂ - 1`. -/
theorem grH_low_of_mul (lam : K) {w : K[X]} {o₂ : ℕ}
    (h : ∀ i ≤ o₂, ((X - Polynomial.C lam) * w).coeff i = 0) : ∀ i < o₂, w.coeff i = 0 := by
  have hc : ∀ i, ((X - Polynomial.C lam) * w).coeff (i + 1) = w.coeff i - lam * w.coeff (i + 1) := by
    intro i; rw [sub_mul, coeff_sub, coeff_X_mul, coeff_C_mul]
  by_cases hl : lam = 0
  · subst hl
    intro i hi
    have := h (i + 1) (by omega)
    rw [hc, zero_mul, sub_zero] at this
    exact this
  · have hall : ∀ i ≤ o₂, w.coeff i = 0 := by
      intro i hi
      induction i with
      | zero =>
        have := h 0 (Nat.zero_le _)
        rw [sub_mul, coeff_sub, coeff_X_mul_zero, coeff_C_mul, zero_sub, neg_eq_zero] at this
        exact (mul_eq_zero.1 this).resolve_left hl
      | succ i ih =>
        have := h (i + 1) hi
        rw [hc, ih (by omega), zero_sub, neg_eq_zero] at this
        exact (mul_eq_zero.1 this).resolve_left hl
    exact fun i hi => hall i (by omega)

namespace Sit

variable (S : Sit K n)

/-- One node-0 stage: if stage `i` adds the row `r` to `R_(k+1)`, has node `0`, is new, and the state
`U_k(i)` is regular (`U_(k+1)(i) = Q₁(U_k(i))`) and not spanned by monomials, then the elements of
`U_(k+1)(i+1)` have no coefficients up to the lowest order `o` of `U_k(i)`. -/
theorem grH_zero_stage [CharZero K] {k i : ℕ} (hi : i < n) (hJ : S.grJump (k + 1) i)
    (hd : S.d ⟨i, hi⟩ = 0)
    (hnew : finrank K (S.grU k (i + 1)) + 1 = finrank K (S.grU k i))
    (hreg : finrank K ↥(grQ1 (S.grU k i)) = finrank K (S.grU k i) + 2)
    (hb : finrank K (S.grU (k + 1) i) = finrank K (S.grU k i) + 2)
    (hnm : ¬ ∀ w ∈ S.grU k i, ∀ m, Polynomial.monomial m (w.coeff m) ∈ S.grU k i)
    {o : ℕ} (hlow : ∀ w ∈ S.grU k i, ∀ j < o, w.coeff j = 0) {w₀ : K[X]} (hw₀ : w₀ ∈ S.grU k i)
    (ho : w₀.coeff o ≠ 0) : ∀ v ∈ S.grU (k + 1) (i + 1), ∀ j ≤ o, v.coeff j = 0 := by
  obtain ⟨r, -, hφ, hUk, hUk1⟩ := S.grG_bridge hi hJ
  rw [hd] at hφ
  have hW : S.grU k i ≤ grV k := fun f hf => hf.1
  obtain ⟨c, hc⟩ := grH_phi0_coeff hW hreg hnm hlow hw₀ ho hφ
  -- `U_(k+1)(i) = Q₁(U_k(i))`
  have hQ : grQ1 (S.grU k i) = S.grU (k + 1) i := by
    have : FiniteDimensional K (S.grU (k + 1) i) := grA_W_fd (W := S.grU (k + 1) i) (k := k + 1)
      (fun f hf => hf.1)
    exact Submodule.eq_of_le_of_finrank_eq (S.grD_Q1_le k i) (by omega)
  -- `c ≠ 0`, because the stage is new
  have hc0 : c ≠ 0 := by
    rintro rfl
    have hall : S.grU k (i + 1) = S.grU k i := by
      rw [hUk]
      exact inf_eq_left.2 fun f hf => by
        rw [LinearMap.mem_ker, hc f (grA_Q1_left hf), zero_mul]
    rw [hall] at hnew; omega
  intro v hv j hj
  rw [hUk1] at hv
  have hvQ : v ∈ grQ1 (S.grU k i) := by rw [hQ]; exact hv.1
  rcases Nat.lt_or_ge j o with hjo | hjo
  · exact grH_Q1_low hlow v hvQ j hjo
  · have hjo' : j = o := by omega
    subst hjo'
    have := hc v hvQ
    rw [LinearMap.mem_ker.1 hv.2] at this
    exact (mul_eq_zero.1 this.symm).resolve_left hc0

/-- The lowest order of a nonzero subspace of `K[X]`. -/
theorem grH_lowest {W : Submodule K K[X]} (hW : W ≠ ⊥) :
    ∃ o : ℕ, ∃ w₀ ∈ W, w₀.coeff o ≠ 0 ∧ ∀ w ∈ W, ∀ j < o, w.coeff j = 0 := by
  classical
  have hex : ∃ o, ∃ w ∈ W, w.coeff o ≠ 0 := by
    obtain ⟨w, hw, hw0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hW
    obtain ⟨o, ho⟩ : ∃ o, w.coeff o ≠ 0 := by
      by_contra h
      push Not at h
      exact hw0 (Polynomial.ext fun o => by simpa using h o)
    exact ⟨o, w, hw, ho⟩
  obtain ⟨w₀, hw₀, ho⟩ := Nat.find_spec hex
  refine ⟨Nat.find hex, w₀, hw₀, ho, fun w hw j hj => ?_⟩
  by_contra h
  exact Nat.find_min hex hj ⟨w, hw, h⟩

/-- **[G10] Lemma 4 (i)**: in a block `[i, j]` without alpha and down stages, the new stages `i < j`
cannot both have node `0` if both states are regular (`b = 2`, `U_(k+1) = Q₁(U_k)`) and not spanned by
monomials. -/
theorem grH_L4i [CharZero K] {k i j : ℕ} (hij : i < j) (hj : j < n)
    (hblock : ∀ l : ℕ, i ≤ l → l < j + 1 → ¬ S.grAlpha k l ∧ ¬ S.grDown k l)
    (hJi : S.grJump (k + 1) i) (hJj : S.grJump (k + 1) j)
    (hdi : S.d ⟨i, by omega⟩ = 0) (hdj : S.d ⟨j, hj⟩ = 0)
    (hnewi : finrank K (S.grU k (i + 1)) + 1 = finrank K (S.grU k i))
    (hnewj : finrank K (S.grU k (j + 1)) + 1 = finrank K (S.grU k j))
    (hregi : finrank K ↥(grQ1 (S.grU k i)) = finrank K (S.grU k i) + 2)
    (hregj : finrank K ↥(grQ1 (S.grU k j)) = finrank K (S.grU k j) + 2)
    (hbi : finrank K (S.grU (k + 1) i) = finrank K (S.grU k i) + 2)
    (hbj : finrank K (S.grU (k + 1) j) = finrank K (S.grU k j) + 2)
    (hnmi : ¬ ∀ w ∈ S.grU k i, ∀ m, Polynomial.monomial m (w.coeff m) ∈ S.grU k i)
    (hnmj : ¬ ∀ w ∈ S.grU k j, ∀ m, Polynomial.monomial m (w.coeff m) ∈ S.grU k j) : False := by
  have hne : ∀ l, finrank K (S.grU k (l + 1)) + 1 = finrank K (S.grU k l) → S.grU k l ≠ ⊥ := by
    intro l hl h0
    rw [h0, finrank_bot] at hl; omega
  obtain ⟨o₁, w₁, hw₁, ho₁, hlow₁⟩ := grH_lowest (hne i hnewi)
  obtain ⟨o₂, w₂, hw₂, ho₂, hlow₂⟩ := grH_lowest (hne j hnewj)
  have hA := S.grH_zero_stage (by omega) hJi hdi hnewi hregi hbi hnmi hlow₁ hw₁ ho₁
  have hB := S.grH_zero_stage hj hJj hdj hnewj hregj hbj hnmj hlow₂ hw₂ ho₂
  -- `o₁ < o₂`
  have h12 : o₁ < o₂ := by
    by_contra hle
    have hw₂' : w₂ ∈ S.grU (k + 1) (i + 1) :=
      S.grD_U_mono_j k (i + 1) (S.grD_U_mono_s k (show i + 1 ≤ j by omega) hw₂)
    exact ho₂ (hA w₂ hw₂' o₂ (by omega))
  -- decompose `w₁` over the block `[i, j+1)`
  obtain ⟨N, v, w, hv, hlm, heq⟩ :=
    S.gr_block_decomp (s₁ := i) (s₂ := j + 1) (by omega) (by omega) hblock hw₁
  apply ho₁
  rw [heq, coeff_add, finsetSum_coeff]
  have hv0 : v.coeff o₁ = 0 :=
    hB v (S.grD_U_mono_j k (j + 1) hv) o₁ (by omega)
  rw [hv0, zero_add]
  refine Finset.sum_eq_zero fun lam hlam => ?_
  obtain ⟨-, -, hmul⟩ := hlm lam hlam
  exact grH_low_of_mul lam (fun m hm => hB _ hmul m hm) o₁ h12

end Sit

end RKShort

end
