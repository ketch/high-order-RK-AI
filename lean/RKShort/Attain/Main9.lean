import RKShort.Attain.Spec9
import RKBound.Witness.Main
import RKShort.Nine

/-!
# Attainment at order 9: Moenius's 13-stage method (part att9)

The order conditions of Moenius's tableau were proved in Lean earlier, in `RKBound/Witness` (Phase II, part f):
`RK.Witness.hasOrder_of_cert certOK` gives `HasOrder (aR D13 t y) (bR D13 t y) 13 9` at every point `(t, y)` of the
tower `RK.Witness.tw`, over any field of characteristic 0. This file adds no new certificate check. It proves

* the identification of the Witness's polynomials (`tw.Fq`, `tw.P0`, `tw.P1`) with `moeniusF`, `moeniusP0`,
  `moeniusP1` of `Spec9.lean` (coefficient lists equal up to trailing zeros, checked by `decide +kernel`);
* the bridge from the readable tableau `moenius9A θ y`, `moenius9b θ y` to the Witness's `aR D13 θ y`, `bR D13 θ y`
  (entry by entry, coefficient lists compared by `decide +kernel`);
* `order9 : Order9Statement`, `point9 : Point9Statement` (from the Witness's isolating interval and discriminant
  bound), `least9 : Least9Statement` (with `classical_nine`), and `att9_strictLower`.
-/

namespace RKShort.Attain

open RK.Witness

/-! ## Polynomials -/

theorem att9_poly_eq (l : List ℚ) (θ : ℝ) : moeniusPoly l θ = evalQ θ l := by
  induction l with
  | nil => rfl
  | cons c l ih => simp only [moeniusPoly, evalQ, ih]

/-- All entries zero (computable). -/
def att9_allz : List ℚ → Bool
  | [] => true
  | a :: l => decide (a = 0) && att9_allz l

/-- Equality of coefficient lists up to trailing zeros (computable; structural recursion on the first list). -/
def att9_eqz : List ℚ → List ℚ → Bool
  | [], m => att9_allz m
  | a :: l, [] => decide (a = 0) && att9_allz l
  | a :: l, b :: m => decide (a = b) && att9_eqz l m

theorem att9_allz_eval (θ : ℝ) : ∀ l : List ℚ, att9_allz l = true → evalQ θ l = 0
  | [], _ => rfl
  | a :: l, h => by
    simp only [att9_allz, Bool.and_eq_true, decide_eq_true_eq] at h
    rw [evalQ_cons, h.1, att9_allz_eval θ l h.2]; simp

theorem att9_eqz_eval (θ : ℝ) : ∀ l m : List ℚ, att9_eqz l m = true → evalQ θ l = evalQ θ m
  | [], m, h => by rw [att9_allz_eval θ m h]; rfl
  | a :: l, [], h => by
    simp only [att9_eqz, Bool.and_eq_true, decide_eq_true_eq] at h
    rw [evalQ_cons, h.1, att9_allz_eval θ l h.2]; simp [evalQ]
  | a :: l, b :: m, h => by
    simp only [att9_eqz, Bool.and_eq_true, decide_eq_true_eq] at h
    rw [evalQ_cons, evalQ_cons, h.1, att9_eqz_eval θ l m h.2]

theorem att9_F (θ : ℝ) : moeniusF θ = evalQ θ tw.Fq := by
  unfold moeniusF; rw [att9_poly_eq]; exact att9_eqz_eval θ _ _ (by decide +kernel)

theorem att9_P0 (θ : ℝ) : moeniusP0 θ = evalQ θ tw.P0 := by
  unfold moeniusP0; rw [att9_poly_eq]; exact att9_eqz_eval θ _ _ (by decide +kernel)

theorem att9_P1 (θ : ℝ) : moeniusP1 θ = evalQ θ tw.P1 := by
  unfold moeniusP1; rw [att9_poly_eq]; exact att9_eqz_eval θ _ _ (by decide +kernel)

/-! ## Entries -/

theorem att9_free {u v : List ℚ} {e : E} (θ y : ℝ) (hu : att9_eqz u e.1 = true) (hv : att9_eqz v e.2 = true) :
    moeniusPoly u θ + moeniusPoly v θ * y = ev θ y e := by
  rw [att9_poly_eq, att9_poly_eq, att9_eqz_eval θ _ _ hu, att9_eqz_eval θ _ _ hv]; rfl

theorem att9_zero {e : E} (θ y : ℝ) (hu : att9_eqz [] e.1 = true) (hv : att9_eqz [] e.2 = true) :
    (0 : ℝ) = ev θ y e := by
  have := att9_free θ y hu hv
  simpa [moeniusPoly] using this

theorem att9_num {e : E} (θ y : ℝ) (c : ℚ) {r : ℝ} (hr : ((c : ℚ) : ℝ) = r)
    (hu : att9_eqz [c] e.1 = true) (hv : att9_eqz [] e.2 = true) : r = ev θ y e := by
  have := att9_free θ y hu hv
  simp only [moeniusPoly, mul_zero, add_zero, zero_mul] at this
  rw [← hr, this]

set_option maxHeartbeats 0 in
theorem att9_matA (θ y : ℝ) (i j : Fin 13) :
    moenius9A θ y i j = if (j : ℕ) < i then ev θ y ((Arows.getD i []).getD j ZERO) else 0 := by
  fin_cases i <;> fin_cases j <;>
    simp only [moenius9A, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero, Matrix.empty_val',
      Matrix.cons_val_fin_one, Fin.zero_eta, Fin.mk_one, Fin.isValue, Matrix.cons_val, Nat.reduceLT, ite_true,
      ite_false, Fin.reduceFinMk] <;>
    first
      | exact att9_free θ y (by decide +kernel) (by decide +kernel)
      | exact att9_zero θ y (by decide +kernel) (by decide +kernel)
      | exact att9_num θ y (5/4) (by norm_num) (by decide +kernel) (by decide +kernel)
      | exact att9_num θ y (-4) (by norm_num) (by decide +kernel) (by decide +kernel)

set_option maxHeartbeats 0 in
theorem att9_vecb (θ y : ℝ) (i : Fin 13) : moenius9b θ y i = ev θ y (bv.getD i ZERO) := by
  fin_cases i <;>
    simp only [moenius9b, Matrix.cons_val_zero, Fin.zero_eta, Fin.mk_one, Fin.isValue, Matrix.cons_val,
      Fin.reduceFinMk] <;>
    first
      | exact att9_free θ y (by decide +kernel) (by decide +kernel)
      | exact att9_zero θ y (by decide +kernel) (by decide +kernel)

/-! ## The tableau is the Witness tableau -/

theorem att9_A_eq (θ y : ℝ) : moenius9A θ y = RK.ofTab 13 (aR D13 θ y) := by
  ext i j
  rw [att9_matA]
  rfl

theorem att9_b_eq (θ y : ℝ) : moenius9b θ y = RK.ofVec 13 (bR D13 θ y) := by
  ext i
  rw [att9_vecb]
  rfl

/-- `moenius9A θ y` is strictly lower triangular for all `θ, y`. -/
theorem att9_strictLower (θ y : ℝ) : RK.StrictLower (moenius9A θ y) := by
  rw [att9_A_eq]; exact RK.strictLower_ofTab _

/-! ## Targets -/

/-- **Target (a)**, from the Witness certificate `certOK` (`RKBound/Witness`). -/
theorem order9 : Order9Statement := by
  intro θ y hF hy
  have hp : IsPoint tw θ y :=
    ⟨hmon_of_root tw tw_F8_ne (by rw [← att9_F]; exact hF), by rw [← att9_P0, ← att9_P1]; exact hy⟩
  have hO := hasOrder_of_cert (D := D13) certOK hp
  refine ⟨att9_strictLower θ y, ?_⟩
  rw [att9_A_eq, att9_b_eq, RK.mHasOrder_iff (RK.strictLower_ofTab _)]
  exact wit_hasOrder_congr (fun i j hji hi => (RK.toTab_ofTab _ hji hi).symm)
    (fun i hi => by simp [RK.toVec, RK.ofVec, hi]) hO

/-- **Target (b)**: the Witness's isolating interval lies in `[473/2500, 1893/10000]`; `y = (P₁ + √D)/2`. -/
theorem point9 : Point9Statement := by
  obtain ⟨θ, ⟨hlo, hhi⟩, hF⟩ := exists_t0
  have hD : 0 < evalQ θ (Dq tw) := by
    have h1 := termLB_le (Dq tw) lo_nonneg hlo hhi
    have h2 : (0 : ℝ) < ((termLB (Dq tw) lo hi : ℚ) : ℝ) := by exact_mod_cast D_lb_pos
    linarith
  have hl : ((473 / 2500 : ℚ) : ℝ) ≤ (lo : ℝ) := by exact_mod_cast (by decide +kernel : (473 / 2500 : ℚ) ≤ lo)
  have hh : (hi : ℝ) ≤ ((1893 / 10000 : ℚ) : ℝ) := by
    exact_mod_cast (by decide +kernel : hi ≤ (1893 / 10000 : ℚ))
  refine ⟨θ, (moeniusP1 θ + Real.sqrt (evalQ θ (Dq tw))) / 2, ⟨?_, ?_⟩, by rw [att9_F]; exact hF, ?_, ?_⟩
  · have := hl.trans hlo; push_cast at this; exact this
  · have := hhi.trans hh; push_cast at this; exact this
  · have hs : Real.sqrt (evalQ θ (Dq tw)) ^ 2 = moeniusP1 θ ^ 2 + 4 * moeniusP0 θ := by
      rw [Real.sq_sqrt hD.le, D_eval, att9_P0, att9_P1]
    linear_combination hs / 4
  · have := Real.sqrt_pos.mpr hD
    linarith

/-- **Target (c)**, from (a) and (b) with the lower bound `classical_nine`. -/
theorem least9 : Least9Statement := by
  obtain ⟨θ, y, -, hF, hy, -⟩ := point9
  refine ⟨⟨moenius9A θ y, moenius9b θ y, order9 θ y hF hy⟩, ?_⟩
  rintro s ⟨M, b, hM, h⟩
  exact classical_nine hM h.mCaterpillarOrder

end RKShort.Attain
