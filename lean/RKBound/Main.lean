import RKBound.Order

/-!
# Assembly: s ≥ p + 4 for p ≥ 9, from (A), (B) and Butcher (1985)

The three inputs are explicit hypotheses (not axioms):

* `Butcher1985`  : Sp_n(8,10) = ∅ for every integer n ≥ 0 (Butcher, BIT 25 (1985) 521–540, as read in
  `analysis/proof/NOTES.md` Sec. 0).
* `StatementA`   : (A) = F(m,8,11) for every m ≥ 0 (NOTES Sec. 13).
* `StatementB`   : (B) = F(n,9,12) for every n ≥ 0 (NOTES Sec. 11).

The main theorem `stage_bound1` uses the *weaker* versions with the order-1 condition
(`Sp1`, `F1`); `stage_bound` derives the version with the word-only hypotheses of the notes.
-/

open Finset BigOperators

noncomputable section

namespace RK

/-- Butcher (1985), word-only spine form: Sp_n(8,10) is empty for every `n`. -/
def Butcher1985 : Prop := ∀ (n : ℕ) (a : Tab) (b : Vec), ¬ Sp n 8 10 a b
/-- (A) = F(m,8,11) for every `m`. -/
def StatementA : Prop := ∀ m : ℕ, F m 8 11
/-- (B) = F(n,9,12) for every `n`. -/
def StatementB : Prop := ∀ n : ℕ, F n 9 12

/-- Weaker forms (with the order-1 condition). -/
def Butcher1985' : Prop := ∀ (n : ℕ) (a : Tab) (b : Vec), ¬ Sp1 n 8 10 a b
def StatementA' : Prop := ∀ m : ℕ, F1 m 8 11
def StatementB' : Prop := ∀ n : ℕ, F1 n 9 12

theorem Butcher1985.weaken (h : Butcher1985) : Butcher1985' := fun n a b hab => h n a b hab.1
theorem StatementA.weaken (h : StatementA) : StatementA' := fun m => (h m).toF1
theorem StatementB.weaken (h : StatementB) : StatementB' := fun n => (h n).toF1

/-- The weights `b^T (I - C) / (n+1)`. -/
def oneSubCB (a : Tab) (n : ℕ) (b : Vec) : Vec :=
  fun i => ((n : ℝ) + 1)⁻¹ * ((1 - nodes a i) * b i)

theorem dot_oneSubCB (a : Tab) (n : ℕ) (b v : Vec) (h10 : nodes a 10 = 1)
    (h11 : nodes a 11 = 1) :
    dot 10 (oneSubCB a n b) v = ((n : ℝ) + 1)⁻¹ * (dot 12 b v - dot 12 b (mulC a v)) := by
  unfold dot oneSubCB mulC
  have e : ∀ f : ℕ → ℝ, ∑ i ∈ range 12, f i = ∑ i ∈ range 10, f i + f 10 + f 11 := by
    intro f; simp [Finset.sum_range_succ]
  rw [← Finset.sum_sub_distrib, Finset.mul_sum, e]
  simp only [h10, h11, one_mul, sub_self, mul_zero, add_zero]
  apply Finset.sum_congr rfl
  intro i _
  ring

/-- **Butcher's Lemma 6 in spine form.** If `c_11 = c_12 = 1` (1-based) at a point of
Sp_n(9,12), the first 10 stages with weights `b^T (I-C)/(n+1)` are a point of Sp_{n+1}(8,10). -/
theorem two_ends {n : ℕ} {a : Tab} {b : Vec} (h : Sp1 n 9 12 a b) (h10 : nodes a 10 = 1)
    (h11 : nodes a 11 = 1) : Sp1 (n + 1) 8 10 a (oneSubCB a n b) := by
  have hn : (n : ℝ) + 1 ≠ 0 := by positivity
  refine ⟨?_, ?_⟩
  · intro w hw
    rw [dot_oneSubCB a n b _ h10 h11]
    have e1 := h.1 w (by omega)
    have e2 := h.1 (Letter.C :: w) (by simp; omega)
    rw [wvec_cons_C] at e2
    rw [e1, e2]
    simp only [lam, List.length_cons]
    rw [← mul_sub, spMom_sub]
    field_simp
  · rw [dot_oneSubCB a n b _ h10 h11]
    have e1 := h.2
    have e2 := h.1 [] (by simp)
    have hc : mulC a (fun _ => 1) = wvec a [] := by
      funext i; simp [mulC, wvec, act]
    rw [hc, e1, e2]
    simp only [lam, List.length_nil, one_mul, zero_add]
    rw [spMom_sub]
    field_simp

/-- Sp_n(9,12) (with the order-1 condition) is empty, given (A), (B), Butcher (1985). -/
theorem not_sp1_9_12 (hB85 : Butcher1985') (hA : StatementA') (hB : StatementB') (n : ℕ)
    (a : Tab) (b : Vec) : ¬ Sp1 n 9 12 a b := by
  intro h
  have h11 : nodes a 11 = 1 := hB n a b h
  have hp := peel1 h (by norm_num)
  have h10 : nodes a 10 = 1 := hA (n + 1) a _ hp
  exact hB85 (n + 1) a _ (two_ends h h10 h11)

/-- **Main theorem (conditional form, weakest hypotheses).** Every explicit Runge–Kutta method
of order `p ≥ 9` has at least `p + 4` stages, given (A), (B) and Butcher (1985). -/
theorem stage_bound1 (hB85 : Butcher1985') (hA : StatementA') (hB : StatementB')
    (a : Tab) (b : Vec) (s p : ℕ) (hp : 9 ≤ p) (hord : HasOrder a b s p) : p + 4 ≤ s := by
  by_contra hs
  push Not at hs
  have h0 : Sp1 0 p s a b := hord.sp1 (by omega)
  have h1 : Sp1 0 p (p + 3) a (cut s b) := h0.pad (by omega)
  obtain ⟨b', h2⟩ := peel1_iter (p - 9) (by omega) h1
  rw [zero_add, show p - (p - 9) = 9 by omega, show p + 3 - (p - 9) = 12 by omega] at h2
  exact not_sp1_9_12 hB85 hA hB _ a b' h2

/-- **Main theorem** with the hypotheses as stated in the notes (word-only systems). -/
theorem stage_bound (hB85 : Butcher1985) (hA : StatementA) (hB : StatementB)
    (a : Tab) (b : Vec) (s p : ℕ) (hp : 9 ≤ p) (hord : HasOrder a b s p) : p + 4 ≤ s :=
  stage_bound1 hB85.weaken hA.weaken hB.weaken a b s p hp hord

/-- No explicit Runge–Kutta method with 12 (or fewer) stages has order 9. -/
theorem no_order9_12stages (hB85 : Butcher1985) (hA : StatementA) (hB : StatementB)
    (a : Tab) (b : Vec) (s : ℕ) (hs : s ≤ 12) : ¬ HasOrder a b s 9 := by
  intro h
  have := stage_bound hB85 hA hB a b s 9 le_rfl h
  omega

end RK

end
