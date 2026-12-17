import RKShort.Attain.Spec10
import RKShort.Attain.CertStepanov10
import RKShort.Attain.Sound
import RKShort.Ten

/-!
# Attainment of the stage bound of order 10 (part att10)

Stepanov's 15-stage method (`Spec10.lean`) has order 10, and 15 is the fewest stages of an explicit real method of
order 10.

* The evaluation map `att10_ev` of the arithmetic of `cert_stepanov10` (three nested quadratic extensions
  `ℚ(√3)(√7)(α)`, with `α² = 1/3 + (2/21) √7`) at `√3`, `√7`, `stepAlpha`.
* `att10_toTower`: Stepanov's coefficients `(x₁, …, x₈)/d` in the basis `(1, √3, √7, √21, α, β, √7α, √7β)`,
  rewritten in the tower with `√21 = √3 √7` and `β = √3 √7 α (7 − 2√7)/21`; `att10_entry`: `stepEntry` is the
  evaluation of this element.
* Bridges `att10_mat`, `att10_wts`: the real tableau is the evaluated certificate tableau.
* `stepanov10_order` from `check_sound`, `checkLower_sound` and the kernel checks of `CertStepanov10.lean`;
  `least10` with the lower bound `classical_ten`.
-/

namespace RKShort.Attain

/-! ## The square roots -/

theorem att10_sqrt21 : Real.sqrt 21 = Real.sqrt 3 * Real.sqrt 7 := by
  rw [← Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 3)]; norm_num

theorem att10_sqrt7_sq : Real.sqrt 7 ^ 2 = 7 := Real.sq_sqrt (by norm_num)

theorem att10_sqrt3_sq : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)

theorem att10_sqrt7_lt : Real.sqrt 7 < 7 / 2 := by
  rw [Real.sqrt_lt' (by norm_num)]; norm_num

theorem att10_alpha_sq : stepAlpha ^ 2 = 1 / 3 + 2 / 21 * Real.sqrt 7 := by
  unfold stepAlpha
  rw [Real.sq_sqrt (by positivity)]; ring

theorem att10_beta : stepBeta = Real.sqrt 3 * Real.sqrt 7 * stepAlpha * (7 - 2 * Real.sqrt 7) / 21 := by
  have hlt := att10_sqrt7_lt
  have h0 : 0 ≤ Real.sqrt 3 * Real.sqrt 7 * stepAlpha * (7 - 2 * Real.sqrt 7) / 21 :=
    div_nonneg (mul_nonneg (by unfold stepAlpha; positivity) (by linarith)) (by norm_num)
  have hsq : (7 - 2 * Real.sqrt 7) / 21 = (Real.sqrt 3 * Real.sqrt 7 * stepAlpha * (7 - 2 * Real.sqrt 7) / 21) ^ 2 := by
    linear_combination (-(Real.sqrt 7 ^ 2 * stepAlpha ^ 2 * (7 - 2 * Real.sqrt 7) ^ 2 / 441)) * att10_sqrt3_sq
      + (-(3 * Real.sqrt 7 ^ 2 * (7 - 2 * Real.sqrt 7) ^ 2 / 441)) * att10_alpha_sq
      + (-(7 + 2 * Real.sqrt 7) * (7 - 2 * Real.sqrt 7) ^ 2 / 3087 + 4 * (7 - 2 * Real.sqrt 7) / 441) * att10_sqrt7_sq
  unfold stepBeta
  rw [hsq, Real.sqrt_sq h0]

/-! ## The evaluation map of `arith_stepanov10` at `√3`, `√7`, `stepAlpha` -/

theorem att10_h1 :
    Real.sqrt 3 ^ 2 = (ratEval ℝ).ψ (qp 3 1) + (ratEval ℝ).ψ (qp 0 1) * Real.sqrt 3 := by
  simp [ratEval, qp, Rat.mkRat_eq_div]

/-- Evaluation of `arith_stepanov10_1 = ℚ(r3)` at `√3`. -/
noncomputable def att10_ev1 : arith_stepanov10_1.Eval ℝ :=
  quadEval (ratEval ℝ) (qp 3 1) (qp 0 1) (Real.sqrt 3) att10_h1

theorem att10_h2 :
    Real.sqrt 7 ^ 2 = att10_ev1.ψ (qp 7 1, qp 0 1) + att10_ev1.ψ (qp 0 1, qp 0 1) * Real.sqrt 7 := by
  simp [att10_ev1, quadEval, ratEval, qp, Rat.mkRat_eq_div]

/-- Evaluation of `arith_stepanov10_2 = ℚ(r3)(r7)` at `√3`, `√7`. -/
noncomputable def att10_ev2 : arith_stepanov10_2.Eval ℝ :=
  quadEval att10_ev1 (qp 7 1, qp 0 1) (qp 0 1, qp 0 1) (Real.sqrt 7) att10_h2

theorem att10_h3 :
    stepAlpha ^ 2 = att10_ev2.ψ ((qp 1 3, qp 0 1), (qp 2 21, qp 0 1))
      + att10_ev2.ψ ((qp 0 1, qp 0 1), (qp 0 1, qp 0 1)) * stepAlpha := by
  rw [att10_alpha_sq]
  simp [att10_ev2, att10_ev1, quadEval, ratEval, qp, Rat.mkRat_eq_div]

/-- Evaluation of `arith_stepanov10 = ℚ(r3)(r7)(al)` at `√3`, `√7`, `stepAlpha`. -/
noncomputable def att10_ev : arith_stepanov10.Eval ℝ :=
  quadEval att10_ev2 ((qp 1 3, qp 0 1), (qp 2 21, qp 0 1)) ((qp 0 1, qp 0 1), (qp 0 1, qp 0 1)) stepAlpha att10_h3

/-! ## Stepanov's basis in the tower -/

/-- Stepanov's element `(x₁ + x₂ √3 + x₃ √7 + x₄ √21 + x₅ α + x₆ β + x₇ √7 α + x₈ √7 β) / d` in the tower:
`((a + b r3) + (c + d r3) r7) + ((e + f r3) + (g + h r3) r7) al`, using `√21 = r3 r7`,
`β = r3 al (r7 − 2)/3` and `√7 β = r3 al (7 − 2 r7)/3`. Mirror: `step_tower` in `attain/gen_spec.py`. -/
def att10_toTower (x₁ x₂ x₃ x₄ x₅ x₆ x₇ x₈ : ℤ) (d : ℕ) : ((ℚ × ℚ) × (ℚ × ℚ)) × ((ℚ × ℚ) × (ℚ × ℚ)) :=
  (((mkRat x₁ d, mkRat x₂ d), (mkRat x₃ d, mkRat x₄ d)),
    ((mkRat x₅ d, mkRat (7 * x₈ - 2 * x₆) (3 * d)), (mkRat x₇ d, mkRat (x₆ - 2 * x₈) (3 * d))))

theorem att10_entry (x₁ x₂ x₃ x₄ x₅ x₆ x₇ x₈ : ℤ) (d : ℕ) :
    stepEntry x₁ x₂ x₃ x₄ x₅ x₆ x₇ x₈ d = att10_ev.ψ (att10_toTower x₁ x₂ x₃ x₄ x₅ x₆ x₇ x₈ d) := by
  simp only [stepEntry, att10_toTower, att10_ev, att10_ev2, att10_ev1, quadEval, ratEval, Rat.mkRat_eq_div]
  push_cast
  rw [att10_sqrt21, att10_beta]
  linear_combination (Real.sqrt 3 * stepAlpha * (-2 * (x₆ : ℝ) + x₈ * (7 - 2 * Real.sqrt 7)) / (21 * d))
    * att10_sqrt7_sq

/-! ## Bridges: the real tableau is the evaluated certificate tableau -/

set_option maxHeartbeats 4000000 in
theorem att10_mat : stepanov10A = cert_stepanov10.mat att10_ev := by
  ext i j
  by_cases hij : j < i
  · fin_cases i <;> fin_cases j <;>
      first
      | exact absurd hij (by decide)
      | exact (att10_entry _ _ _ _ _ _ _ _ _).trans (congrArg att10_ev.ψ (by decide +kernel))
  · fin_cases i <;> fin_cases j <;>
      first
      | exact absurd hij (by decide)
      | exact (att10_ev.map_isZero _ (by decide +kernel)).symm

set_option maxHeartbeats 1000000 in
theorem att10_wts : stepanov10b = cert_stepanov10.wts att10_ev := by
  ext i
  fin_cases i <;> exact (att10_entry _ _ _ _ _ _ _ _ _).trans (congrArg att10_ev.ψ (by decide +kernel))

/-! ## Order statement and fewest stages -/

theorem stepanov10_order : stepanov10Statement := by
  refine ⟨?_, ?_⟩
  · rw [att10_mat]; exact checkLower_sound _ _ cert_stepanov10_lower
  · rw [att10_mat, att10_wts]; exact check_sound _ _ cert_stepanov10_check

theorem least10 : Least10Statement :=
  ⟨⟨stepanov10A, stepanov10b, stepanov10_order⟩, fun _ ⟨_, _, hM, h⟩ =>
    classical_ten hM h.mCaterpillarOrder⟩

end RKShort.Attain
