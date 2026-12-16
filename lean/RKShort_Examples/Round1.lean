import RKShort.Cut
import RKShort.Normalize
import RKShort.Bridge
import RKShort.Algebra.Order8
import RKShort.Algebra.Order9
import RKShort.Algebra.Differentiation

/-!
# Round 1 non-vacuity examples (independent checker; not imported by the library root)

* The classical 4-stage method of order 4 (`rk4`) over `ℚ` is a generalized tableau with
  `HasOrder 4`, proved here by direct computation on all 15 words of length `≤ 3`; it does not
  have `HasOrder 5` (the bushy condition `b c⁴ = 1/5` fails), so `HasOrder` is not trivially true.
* The cut bounds, the caterpillar rewrite and the bridge apply to it.
* The nonzero cubic `14 t³ - 21 t² + 9 t - 1 = 14 π₃` satisfies `OrthTo wt01 2`, proved here
  directly from the definition of `ang` (independent of `pi3_orth`).
-/

open Matrix Polynomial Module RK

noncomputable section

namespace RKShort.Round1Ex

/-- The stage matrix of the classical method. -/
def M4 : Matrix (Fin 4) (Fin 4) ℚ :=
  !![0, 0, 0, 0; 1/2, 0, 0, 0; 0, 1/2, 0, 0; 0, 0, 1, 0]

theorem M4_strictLower : RK.StrictLower M4 := by
  intro i j h
  fin_cases i <;> fin_cases j <;> simp_all [M4]

/-- The weights of the classical method. -/
def b4 : Fin 4 → ℚ := ![1/6, 1/3, 1/3, 1/6]

/-- The classical 4-stage method as a generalized tableau. -/
def rk4 : GTab ℚ 4 := classicalTab M4 M4_strictLower b4

theorem rk4_hasOrder : rk4.HasOrder 4 := by
  intro w hw
  rcases w with _ | ⟨Z1, _ | ⟨Z2, _ | ⟨Z3, _ | ⟨Z4, w⟩⟩⟩⟩
  rotate_right
  · simp at hw; omega
  all_goals
    (try cases Z1) <;> (try cases Z2) <;> (try cases Z3) <;>
    simp [rk4, classicalTab, GTab.word, GTab.letter, GTab.C, M4, b4, Matrix.vecMul,
      Matrix.mul_apply, Matrix.mulVec, dotProduct, Fin.sum_univ_four, Matrix.diagonal_apply,
      tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf] <;>
    norm_num

theorem rk4_not_hasOrder5 : ¬ rk4.HasOrder 5 := by
  intro h
  have := h [Letter.C, Letter.C, Letter.C, Letter.C] (by simp)
  simp [rk4, classicalTab, GTab.word, GTab.letter, GTab.C, M4, b4, Matrix.mul_apply,
      Matrix.mul_apply, Matrix.mulVec, dotProduct, Fin.sum_univ_four, Matrix.diagonal_apply,
      tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf] at this
  norm_num at this

/-- Direct computation of one column residual condition, `b C μ₂ 𝟙 = 0` (`|w| + j = 3 ≤ p - 1`). -/
theorem rk4_col_residual_direct :
    rk4.b ⬝ᵥ ((rk4.word [Letter.C] * rk4.mu 2) *ᵥ rk4.η) = 0 := by
  simp [rk4, classicalTab, GTab.word, GTab.letter, GTab.C, GTab.mu, M4, b4, Matrix.vecMul,
    Matrix.mul_apply, Matrix.sub_apply, Matrix.smul_apply, Matrix.mulVec, dotProduct,
    Fin.sum_univ_four, Matrix.diagonal_apply, pow_two]
  norm_num

/-! ## The general theorems applied to `rk4` -/

example : rk4.b ⬝ᵥ ((rk4.word [Letter.C] * rk4.mu 2) *ᵥ rk4.η) = 0 :=
  rk4_hasOrder.col_residual [Letter.C] 2 le_rfl (by norm_num)

example : rk4.b ⬝ᵥ (rk4.C ^ 3 *ᵥ rk4.η) = 1 / ((3 : ℚ) + 1) :=
  ((rk4.hasOrder_iff_rewrite 4).mp rk4_hasOrder).1 3 (by norm_num)

example : rk4.b ⬝ᵥ ((rk4.muHat 1 * rk4.word [Letter.A, Letter.C]) *ᵥ rk4.η) = 0 :=
  rk4_hasOrder.row_residual 1 [Letter.A, Letter.C] le_rfl (by norm_num)

example : finrank ℚ (rk4.E 2) + finrank ℚ (rk4.Fhat 1) ≤ 4 :=
  rk4_hasOrder.cut_E (k := 1) (ℓ := 2) (by norm_num)

example : finrank ℚ (rk4.F 2) + finrank ℚ (rk4.Ehat 1) ≤ 4 :=
  rk4_hasOrder.cut_F (k := 1) (ℓ := 2) (by norm_num)

example : RK.MCaterpillarOrder M4 b4 4 :=
  (hasOrder_classicalTab_iff M4 M4_strictLower b4 4).mp rk4_hasOrder

/-- A row with `b 𝟙 = 2` that satisfies every other caterpillar condition of order 4. -/
def b7 : Fin 4 → ℚ := ![7/6, 1/3, 1/3, 1/6]

theorem b7_not_hasOrder : ¬ (classicalTab M4 M4_strictLower b7).HasOrder 1 := by
  intro h
  have := h [] (by simp)
  simp [classicalTab, GTab.word, b7, dotProduct, Fin.sum_univ_four, tau, RTree.gamma,
    RTree.gammaL, RTree.order, RTree.orderL, RK.leaf] at this
  norm_num at this

theorem b7_nonempty (w : Word) (hne : w ≠ []) (hw : w.length + 1 ≤ 4) :
    b7 ⬝ᵥ ((classicalTab M4 M4_strictLower b7).word w *ᵥ (fun _ => 1)) =
      1 / ((tau w).gamma : ℚ) := by
  rcases w with _ | ⟨Z1, _ | ⟨Z2, _ | ⟨Z3, _ | ⟨Z4, w⟩⟩⟩⟩
  · exact absurd rfl hne
  rotate_right
  · simp at hw; omega
  all_goals
    cases Z1 <;> (try cases Z2) <;> (try cases Z3) <;>
    simp [classicalTab, GTab.word, GTab.letter, GTab.C, M4, b7, Matrix.vecMul,
      Matrix.mul_apply, Matrix.mulVec, dotProduct, Fin.sum_univ_four, Matrix.diagonal_apply,
      tau, RTree.gamma, RTree.gammaL, RTree.order, RTree.orderL, RK.leaf, RK.addLeaf] <;>
    norm_num

/-- Order-one normalization applied to `b7` (TeX 177–182). -/
example : (classicalTab M4 M4_strictLower (normB b7 (by norm_num))).HasOrder 4 :=
  classicalTab_normB_hasOrder M4 M4_strictLower b7 (by norm_num) 4 b7_nonempty

/-! ## `OrthTo` is satisfiable by a nonzero cubic -/

theorem ex_ang_eq_sum (p : ℚ[X]) (N : ℕ) (hN : p.natDegree < N) :
    ang p = ∑ i ∈ Finset.range N, ((i : ℚ) + 1)⁻¹ * p.coeff i := by
  simp only [ang, Polynomial.lsum_apply, LinearMap.smul_apply, LinearMap.id_apply, smul_eq_mul]
  exact Polynomial.sum_over_range' p (fun n => by simp) N hN

/-- `14 π₃` written out. -/
def g3 : ℚ[X] := 14 * X ^ 3 - 21 * X ^ 2 + 9 * X - 1

theorem g3_ne_zero : g3 ≠ 0 := by
  intro h
  have := congrArg (Polynomial.eval 0) h
  simp [g3] at this

theorem g3_eq_pi3 : g3 = C 14 * (pi3 : ℚ[X]) := by
  apply Polynomial.funext
  intro x
  simp [g3, pi3]
  ring

theorem g3_orth : OrthTo wt01 2 g3 := by
  intro r hr
  rw [Polynomial.as_sum_range_C_mul_X_pow' r (n := 3) (by omega)]
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, zero_add, mul_add]
  have e0 : wt01 * g3 * (C (r.coeff 0) * X ^ 0) =
      C (r.coeff 0) * (-14 * X ^ 5 + 35 * X ^ 4 - 30 * X ^ 3 + 10 * X ^ 2 - X) := by
    simp only [wt01, g3]; ring
  have e1 : wt01 * g3 * (C (r.coeff 1) * X ^ 1) =
      C (r.coeff 1) * (-14 * X ^ 6 + 35 * X ^ 5 - 30 * X ^ 4 + 10 * X ^ 3 - X ^ 2) := by
    simp only [wt01, g3]; ring
  have e2 : wt01 * g3 * (C (r.coeff 2) * X ^ 2) =
      C (r.coeff 2) * (-14 * X ^ 7 + 35 * X ^ 6 - 30 * X ^ 5 + 10 * X ^ 4 - X ^ 3) := by
    simp only [wt01, g3]; ring
  rw [e0, e1, e2]
  simp only [map_add, ← Polynomial.smul_eq_C_mul, map_smul, smul_eq_mul]
  rw [ex_ang_eq_sum _ 6 (by compute_degree!), ex_ang_eq_sum _ 7 (by compute_degree!),
    ex_ang_eq_sum _ 8 (by compute_degree!)]
  simp [Finset.sum_range_succ, coeff_X]
  norm_num

/-- The library's `pi3_orth` and the direct `g3_orth` describe the same polynomial up to `14`. -/
example : OrthTo wt01 2 (pi3 : ℚ[X]) := pi3_orth

-- Independent of every `sorry` in the library (only the definitions are used):
#print axioms rk4_hasOrder
#print axioms rk4_not_hasOrder5
#print axioms rk4_col_residual_direct
#print axioms g3_orth
#print axioms g3_eq_pi3
#print axioms b7_nonempty
#print axioms b7_not_hasOrder

end RKShort.Round1Ex
