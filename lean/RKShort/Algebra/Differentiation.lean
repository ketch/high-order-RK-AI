import RKShort.Poly

/-!
# `lem:differentiation` (short_proofs.tex, lines 803–820)

Evaluation and differentiation: if `u D = ξ u` (`ξ ≠ 0`) with `D` diagonal, and for every
`P ∈ t²ℙ₂` (`natDegree P ≤ 4`, `X² ∣ P`) the row `u` reads `P(ξ)` from `P(D) z` and the row `v`
reads `κ P'(ξ)`, then `v (D - χ I) = ρ u` forces `κ = ρ = 0`.

Blueprint: `lean/notes/short/alg_blueprint.md`, target 1.
-/

open Polynomial Matrix

noncomputable section

namespace RKShort

/-- `lem:differentiation` (TeX 803–820), over any field `K`, with `D = diagonal d` on `Fin n`.
`P(D)` is `aeval D P`; `u P(D) z` is `u ⬝ᵥ (aeval D P *ᵥ z)`. -/
def DifferentiationStatement (K : Type*) [Field K] : Prop :=
  ∀ (n : ℕ) (d z u v : Fin n → K) (ξ κ χ ρ : K),
    u ᵥ* Matrix.diagonal d = ξ • u →
    ξ ≠ 0 →
    (∀ P : K[X], P.natDegree ≤ 4 → X ^ 2 ∣ P →
      u ⬝ᵥ (aeval (Matrix.diagonal d) P *ᵥ z) = P.eval ξ ∧
      v ⬝ᵥ (aeval (Matrix.diagonal d) P *ᵥ z) = κ * (derivative P).eval ξ) →
    v ᵥ* (Matrix.diagonal d - χ • (1 : Matrix (Fin n) (Fin n) K)) = ρ • u →
    κ = 0 ∧ ρ = 0

/-- `lem:differentiation` (TeX 803–820). -/
theorem differentiation (K : Type*) [Field K] : DifferentiationStatement K := by
  intro n d z u v ξ κ χ ρ hu hξ hP hv
  -- TeX 812: for `P ∈ t²ℙ₁`, apply the row identity to `P(D) z`
  have key : ∀ P : K[X], P.natDegree ≤ 3 → X ^ 2 ∣ P →
      ρ * P.eval ξ = κ * (P.eval ξ + (ξ - χ) * (derivative P).eval ξ) := by
    intro P hP3 hP2
    have hdeg : ((X - C χ) * P).natDegree ≤ 4 :=
      natDegree_mul_le.trans (by rw [natDegree_X_sub_C]; omega)
    obtain ⟨-, h2⟩ := hP _ hdeg (dvd_mul_of_dvd_right hP2 _)
    obtain ⟨h1, -⟩ := hP P (by omega) hP2
    have e : aeval (Matrix.diagonal d) ((X - C χ) * P) =
        (Matrix.diagonal d - χ • (1 : Matrix (Fin n) (Fin n) K)) * aeval (Matrix.diagonal d) P := by
      rw [map_mul, map_sub, aeval_X, aeval_C, Algebra.algebraMap_eq_smul_one]
    rw [e, ← mulVec_mulVec, dotProduct_mulVec, hv, smul_dotProduct, h1, smul_eq_mul] at h2
    rw [h2]
    simp only [derivative_mul, derivative_sub, derivative_X, derivative_C, sub_zero, one_mul,
      eval_add, eval_mul, eval_sub, eval_X, eval_C]
  have hA := key (X ^ 2 * (X - C ξ)) (by compute_degree!) (dvd_mul_right _ _)
  have hB := key (X ^ 2) (by compute_degree!) dvd_rfl
  have eA : (X ^ 2 * (X - C ξ) : K[X]).eval ξ = 0 := by simp
  have eA' : (derivative (X ^ 2 * (X - C ξ) : K[X])).eval ξ = ξ ^ 2 := by
    simp [derivative_mul]
  have eB : (X ^ 2 : K[X]).eval ξ = ξ ^ 2 := by simp
  have eB' : (derivative (X ^ 2 : K[X])).eval ξ = 2 * ξ := by
    rw [derivative_X_pow]
    simp only [eval_mul, eval_C, eval_pow, eval_X]
    norm_num
  rw [eA, eA'] at hA
  rw [eB, eB'] at hB
  have hξ2 : ξ ^ 2 ≠ 0 := pow_ne_zero 2 hξ
  -- `P = t²(t - ξ)` gives `κ(ξ - χ) = 0`; `P = t²` then gives `ρ = κ`
  have h1 : κ * (ξ - χ) = 0 := by
    have : κ * (ξ - χ) * ξ ^ 2 = 0 := by linear_combination -hA
    exact (mul_eq_zero.mp this).resolve_right hξ2
  have h2 : ρ = κ := by
    have : (ρ - κ) * ξ ^ 2 = 0 := by linear_combination hB + 2 * ξ * h1
    exact sub_eq_zero.mp ((mul_eq_zero.mp this).resolve_right hξ2)
  by_contra hne
  have hκ : κ ≠ 0 := fun hκ => hne ⟨hκ, h2.trans hκ⟩
  have hρ : ρ ≠ 0 := by rw [h2]; exact hκ
  -- then `χ = ξ`, and `v (D - ξ I) = κ u` with `u (D - ξ I) = 0` (a Jordan chain for diagonal `D`)
  have hχ : χ = ξ := by
    have := (mul_eq_zero.mp h1).resolve_left hκ
    linear_combination -this
  rw [hχ] at hv
  have hD : Matrix.diagonal d - ξ • (1 : Matrix (Fin n) (Fin n) K) =
      Matrix.diagonal (fun i => d i - ξ) := by
    rw [smul_one_eq_diagonal, diagonal_sub]
  have hu0 : u = 0 := by
    funext i
    show u i = 0
    have hui : u i * d i = ξ * u i := by
      have := congrFun hu i
      simpa [vecMul_diagonal] using this
    have hvi : v i * (d i - ξ) = ρ * u i := by
      have := congrFun hv i
      rw [hD] at this
      simpa [vecMul_diagonal] using this
    have hsq : v i * (d i - ξ) ^ 2 = 0 := by linear_combination (d i - ξ) * hvi + ρ * hui
    have hρu : ρ * u i = 0 := by
      rcases mul_eq_zero.mp hsq with h | h
      · rw [← hvi, h, zero_mul]
      · rw [← hvi, pow_eq_zero_iff two_ne_zero |>.mp h, mul_zero]
    exact (mul_eq_zero.mp hρu).resolve_left hρ
  -- but `u (D²) z = ξ² ≠ 0`
  have := (hP (X ^ 2) (by compute_degree!) dvd_rfl).1
  rw [hu0, zero_dotProduct, eB] at this
  exact hξ2 this.symm

end RKShort
