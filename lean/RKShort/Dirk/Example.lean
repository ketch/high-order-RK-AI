import RKShort.Dirk.Main

/-!
# Non-vacuity: the implicit midpoint rule is a DIRK tableau of order 2

`A = (1/2)`, `b = (1)`, `c = A 𝟙 = (1/2)`, over `ℚ`: a DIRK method with a nonzero diagonal entry
satisfying the hypotheses of `DTab.HasOrder.low_small` at `p = 2` (CHECK-blueprint, remark M4).
-/

open Matrix

namespace RKShort

open RK (Word Letter)

theorem dk_example_lowerTri : RK.LowerTri (!![1 / 2] : Matrix (Fin 1) (Fin 1) ℚ) :=
  fun i j h => absurd h (by fin_cases i; fin_cases j; decide)

/-- The implicit midpoint rule satisfies the order conditions of order 2. -/
theorem dk_example_midpoint :
    (dirkTab (!![1 / 2] : Matrix (Fin 1) (Fin 1) ℚ) dk_example_lowerTri ![1]).HasOrder 2 := by
  intro w hw
  match w, hw with
  | [], _ => simp [dirkTab, tau, RK.gamma_leaf, dotProduct]
  | [Letter.A], _ =>
    have hg : ((tau [Letter.A]).gamma : ℚ) = 2 := by
      have := gamma_tau_A ([] : Word)
      simp only [List.length_nil] at this
      rw [this]; simp [tau, RK.gamma_leaf]
    rw [hg]
    simp [dirkTab, DTab.word, DTab.letter, dotProduct, mulVec]
  | [Letter.C], _ =>
    have hg : ((tau [Letter.C]).gamma : ℚ) = 2 := by
      have h := gamma_tau_C ([] : Word)
      simp only [List.length_nil] at h
      have h0 : (tau ([] : Word)).gamma = 1 := by simp [tau, RK.gamma_leaf]
      rw [h0] at h
      exact_mod_cast (by omega : (tau [Letter.C]).gamma = 2)
    rw [hg]
    simp [dirkTab, DTab.word, DTab.letter, DTab.C, dotProduct, mulVec, mulVec_diagonal]
  | _ :: _ :: _, hw => simp at hw

end RKShort
