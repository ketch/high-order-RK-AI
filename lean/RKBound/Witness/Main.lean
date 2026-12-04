import RKBound.Witness.Cover
import RKBound.Witness.RealPoint
import RKBound.Witness.CertOK
import RKBound.Matrix
import RKBound.B85.Main

/-!
# Witness: a real 13-stage Runge–Kutta method of order 9 (blueprint Section 4.5)

Moenius's method with exact algebraic coefficients (`data/moenius13_order9_tower.json`), checked
through the generated certificate `certOK : CertOK D13` at a real point of the tower. With the
lower bound `stage_bound` this gives `s_min(9) = 13` over `ℝ`.

`smin_nine` still takes `StatementA ℝ` and `StatementB ℝ` as hypotheses, because `stage_bound`
does (Phase II proves them); `Butcher1985 ℝ` is discharged by `RK.B85.butcher1985_holds`.
-/

open Finset BigOperators

namespace RK.Witness

theorem mn_ew_congr {K : Type*} [Field K] {a a' : Tab K} {s : ℕ}
    (ha : ∀ i j, j < i → i < s → a i j = a' i j) :
    ∀ (n : ℕ) (t : RTree), t.order ≤ n → ∀ i < s, RTree.ew a t i = RTree.ew a' t i := by
  intro n
  induction n with
  | zero => intro t ht; have := RTree.order_pos t; omega
  | succ n ih =>
    intro t ht i hi
    obtain ⟨ts⟩ := t
    simp only [RTree.ew, RTree.ewL_eq]
    congr 1
    refine List.map_congr_left (fun u hu => ?_)
    have hu' : u.order ≤ n := by have := lt_order_of_mem hu; omega
    exact mulA_congr ha (fun j hj => ih u hu' j hj) hi

/-- `HasOrder` depends only on the entries `a i j`, `j < i < s`, and `b i`, `i < s`. -/
theorem wit_hasOrder_congr {K : Type*} [Field K] {a a' : Tab K} {b b' : Vec K} {s p : ℕ}
    (ha : ∀ i j, j < i → i < s → a i j = a' i j) (hb : ∀ i < s, b i = b' i)
    (h : HasOrder a b s p) : HasOrder a' b' s p := by
  intro t ht
  rw [← h t ht]
  refine Finset.sum_congr rfl (fun i hi => ?_)
  have hi' := mem_range.1 hi
  rw [hb i hi', mn_ew_congr ha t.order t le_rfl i hi']

/-- **Sharpness at order 9.** A real explicit 13-stage Runge–Kutta method of order 9. -/
theorem moenius13_order9 : ∃ (a : Tab ℝ) (b : Vec ℝ), HasOrder a b 13 9 := by
  obtain ⟨t, y, hp⟩ := real_point
  exact ⟨aR D13 t y, bR D13 t y, hasOrder_of_cert certOK hp⟩

/-- Matrix form of `moenius13_order9`. -/
theorem moenius13_order9_matrix :
    ∃ (M : Matrix (Fin 13) (Fin 13) ℝ) (b : Fin 13 → ℝ), StrictLower M ∧ MHasOrder M b 9 := by
  obtain ⟨a, b, h⟩ := moenius13_order9
  refine ⟨ofTab 13 a, ofVec 13 b, strictLower_ofTab a, ?_⟩
  rw [mHasOrder_iff (strictLower_ofTab a)]
  exact wit_hasOrder_congr (fun i j hji hi => (toTab_ofTab a hji hi).symm)
    (fun i hi => by simp [toVec, ofVec, hi]) h

/-- **`s_min(9) = 13` over `ℝ`**, given Statements (A) and (B) (hypotheses of `stage_bound`). -/
theorem smin_nine (hA : StatementA ℝ) (hB : StatementB ℝ) :
    IsLeast {s | ∃ (a : Tab ℝ) (b : Vec ℝ), HasOrder a b s 9} 13 := by
  refine ⟨moenius13_order9, ?_⟩
  rintro s ⟨a, b, h⟩
  have := stage_bound B85.butcher1985_holds hA hB a b s 9 le_rfl h
  omega

end RK.Witness
