import RKShort.Algebra.Orth

/-!
# Order 9, Step 3: the closing algebra of `thm:nine` (short_proofs.tex, lines 891–925)

* the "fact" (TeX 895–896): two monic quartics orthogonal to `ℙ₂` for `t (1 - t)` that vanish at
  the same `ξ` are equal;
* case `a₇₆ = 0` (TeX 898–904);
* case `c₆ = c₇ = z` (TeX 906–925), following the TeX's elimination: `ξ = 1 + ξ'`, the three
  coefficient equations in `R = aZ/2`, `X = a²`, the quadratics `168X² - 49X + 3 = 0` and
  `231X² - 68X + 1 = 0`, `X = -5`, `4448 ≠ 0`.

All over a field of characteristic 0.

Blueprint: `lean/notes/short/alg_blueprint.md`, target 4.
-/

open Polynomial

noncomputable section

namespace RKShort

/-- The "fact" of TeX 895–896. -/
def QuarticFactStatement (K : Type*) [Field K] [CharZero K] : Prop :=
  ∀ (f g : K[X]) (ξ : K),
    f.Monic → f.natDegree = 4 → g.Monic → g.natDegree = 4 →
    OrthTo wt01 2 f → OrthTo wt01 2 g →
    f.eval ξ = 0 → g.eval ξ = 0 →
    f = g

/-- Case `a₇₆ = 0` of `thm:nine`, Step 3 (TeX 898–904). -/
def Order9CaseA76Statement (K : Type*) [Field K] [CharZero K] : Prop :=
  ∀ ξ ξ' : K,
    OrthTo wt01 2 ((X - 1) * (X - C ξ') ^ 2 * (X - C ξ)) →
    OrthTo wt01 2 (X * (X - C ξ) ^ 2 * (X - C ξ')) →
    False

/-- Case `c₆ = c₇ = z` of `thm:nine`, Step 3 (TeX 906–925). -/
def Order9CaseC67Statement (K : Type*) [Field K] [CharZero K] : Prop :=
  ∀ ξ ξ' z : K,
    OrthTo wt01 2 ((X - C ξ) * (X - C ξ') * (X - C z) * (X - C ((1 + ξ') / 2))) →
    OrthTo wt01 2 ((X - C ξ) * (X - C ξ') * (X - C z) * (X - C (ξ / 2))) →
    False

/-- TeX 895–896. -/
theorem quartic_fact (K : Type*) [Field K] [CharZero K] : QuarticFactStatement K := by
  intro f g ξ hfm hfd hgm hgd hfo hgo hf hg
  obtain ⟨c, rfl⟩ := quartic_eq_pi4_add hfm hfd hfo
  obtain ⟨c', rfl⟩ := quartic_eq_pi4_add hgm hgd hgo
  by_cases hc : c = c'
  · rw [hc]
  · exfalso
    simp only [eval_add, eval_mul, eval_C] at hf hg
    have h3 : (pi3 : K[X]).eval ξ = 0 := by
      have : (c - c') * (pi3 : K[X]).eval ξ = 0 := by linear_combination hf - hg
      exact (mul_eq_zero.mp this).resolve_left (sub_ne_zero.mpr hc)
    exact pi3_pi4_no_common_root ξ ⟨h3, by linear_combination hf - c * h3⟩

/-- TeX 898–904. -/
theorem order9_case_a76 (K : Type*) [Field K] [CharZero K] : Order9CaseA76Statement K := by
  intro ξ ξ' h1 h2
  have ef : ((X - 1) * (X - C ξ') ^ 2 * (X - C ξ) : K[X]) =
      (X - C 1) * (X - C ξ') * (X - C ξ') * (X - C ξ) := by rw [C_1]; ring
  have eg : (X * (X - C ξ) ^ 2 * (X - C ξ') : K[X]) =
      (X - C 0) * (X - C ξ) * (X - C ξ) * (X - C ξ') := by rw [C_0, sub_zero]; ring
  have h1q := h1
  rw [ef, alg_quartic_roots_q] at h1q
  -- the two quartics are equal (the fact of TeX 895–896)
  have heq := quartic_fact K _ _ ξ
    (by rw [ef, alg_quartic_roots_q]; exact alg_q_monic4 _ _ _ _)
    (by rw [ef, alg_quartic_roots_q]; exact alg_q_natDegree4 _ _ _ _)
    (by rw [eg, alg_quartic_roots_q]; exact alg_q_monic4 _ _ _ _)
    (by rw [eg, alg_quartic_roots_q]; exact alg_q_natDegree4 _ _ _ _)
    h1 h2 (by simp) (by simp)
  -- cancel `(t - ξ')(t - ξ)`: `(t - 1)(t - ξ') = t (t - ξ)`
  have hne : ((X - C ξ') * (X - C ξ) : K[X]) ≠ 0 :=
    mul_ne_zero (X_sub_C_ne_zero _) (X_sub_C_ne_zero _)
  have hc : ((X - 1) * (X - C ξ') : K[X]) = X * (X - C ξ) :=
    mul_right_cancel₀ hne (by linear_combination heq)
  have e0 := congrArg (eval (0 : K)) hc
  have e1 := congrArg (eval (1 : K)) hc
  simp only [eval_mul, eval_sub, eval_X, eval_C, eval_one] at e0 e1
  have hξ' : ξ' = 0 := by linear_combination e0
  have hξ : ξ = 1 := by linear_combination e1
  -- then the quartic is `t² (1 - t)²`, and `⟨t (1 - t) · t² (1 - t)²⟩ = 1/140 ≠ 0`
  obtain ⟨E0, -, -⟩ := alg_orth2_eqs h1q
  rw [hξ', hξ] at E0
  norm_num at E0

/-- TeX 906–925. -/
theorem order9_case_c67 (K : Type*) [Field K] [CharZero K] : Order9CaseC67Statement K := by
  intro ξ ξ' z h1 h2
  have h1q := h1
  rw [alg_quartic_roots_q] at h1q
  -- the two quartics are equal (the fact of TeX 895–896)
  have heq := quartic_fact K _ _ ξ
    (by rw [alg_quartic_roots_q]; exact alg_q_monic4 _ _ _ _)
    (by rw [alg_quartic_roots_q]; exact alg_q_natDegree4 _ _ _ _)
    (by rw [alg_quartic_roots_q]; exact alg_q_monic4 _ _ _ _)
    (by rw [alg_quartic_roots_q]; exact alg_q_natDegree4 _ _ _ _)
    h1 h2 (by simp) (by simp)
  -- cancelling the common factors gives `ξ = 1 + ξ'`
  have hne : ((X - C ξ) * (X - C ξ') * (X - C z) : K[X]) ≠ 0 :=
    mul_ne_zero (mul_ne_zero (X_sub_C_ne_zero _) (X_sub_C_ne_zero _)) (X_sub_C_ne_zero _)
  have hc := congrArg (eval (0 : K)) (mul_left_cancel₀ hne heq)
  simp only [eval_sub, eval_X, eval_C] at hc
  have hξ : ξ = 1 + ξ' := by linear_combination 2 * hc
  subst hξ
  obtain ⟨E0, E1, E2⟩ := alg_orth2_eqs h1q
  -- TeX 913–917, with a = ξ', Z = z - 1/2, X = a², R = a Z / 2: coefficients of T², 1, T (times a)
  have hi : 5 * (ξ' * (z - 1 / 2) / 2) + 2 * ξ' ^ 2 - 1 / 4 = -1 / 6 := by
    linear_combination 420 * E0 - 2100 * E1 + 2100 * E2
  have hii : (ξ' * (z - 1 / 2) / 2) * (ξ' ^ 2 - 1 / 4) = 1 / 336 := by
    linear_combination -15 * E0 + 105 * E1 - 105 * E2
  have hiii : -2 * ξ' ^ 2 * (ξ' * (z - 1 / 2) / 2) -
      (ξ' ^ 2 / 2 + 2 * (ξ' * (z - 1 / 2) / 2)) * (ξ' ^ 2 - 1 / 4) =
      3 / 28 * (5 * ξ' ^ 2 / 2 + 2 * (ξ' * (z - 1 / 2) / 2)) := by
    linear_combination ξ' * (-60 * E0 + 120 * E1)
  -- TeX 918–919: eliminating R
  have hiv : 168 * (ξ' ^ 2) ^ 2 - 49 * ξ' ^ 2 + 3 = 0 := by
    linear_combination -420 * hii + 84 * (ξ' ^ 2 - 1 / 4) * hi
  have hv : 231 * (ξ' ^ 2) ^ 2 - 68 * ξ' ^ 2 + 1 = 0 := by
    linear_combination 210 * hiii + (168 * ξ' ^ 2 - 12) * hi
  -- TeX 920: X = -5, and then 4448 = 0
  have hvi : ξ' ^ 2 + 5 = 0 := by linear_combination (11 / 5) * hiv - (8 / 5) * hv
  have h4448 : (4448 : K) = 0 := by linear_combination hiv - (168 * ξ' ^ 2 - 889) * hvi
  norm_num at h4448

end RKShort
