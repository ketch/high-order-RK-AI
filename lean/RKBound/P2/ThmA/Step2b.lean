import RKBound.P2.ThmA.Step1

/-!
# Thm A (part d), Step 2(b): the left vector u with u_7 = 1, u_8 = … = u_11 = 0

Blueprint §3, file `LeftS2.lean` (A2b1–A2b6). The 7 words of length ≤ 2 and their weights q_w
are part a's `LComb K 2`, `lvecL a 11 b 2` (x ↦ u_x) and `rhoL (catMom n) 2` (x ↦ r_x), with
`range_rhoL`/`mem_Rspace_iff` (r_x = momR n q, deg q ≤ 2) replacing the explicit q_w of A2b1, and
`leftid_isG` replacing A2b1/A2b2. A2b5 (dim ≥ 2) is part a's `orbit_A2b` through
`Uk_two` and `Uk_delta_le_Dk`.

0-based: proof.tex stages 7..11 are Lean 6..10.
Helper lemmas added by proof agents must carry the prefix `d2b_`.
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RK.ThmA.D2b

variable {K : Type*} [Field K] [CharZero K]

/-- **A2b3** (Step 2(b), first bullet): u_x vanishing on stages 7..11 vanishes on 2..11
(T-wts(a) on A_{1:6}, then lem:irr(c) with r = 6). -/
theorem S2_inj {n : ℕ} {a : Tab K} {b : Vec K} (h : Cat n 8 11 a b) (hc : nodes a 10 ≠ 1)
    (x : LComb K 2) (hz : ∀ i, 6 ≤ i → i ≤ 10 → lvecL a 11 b 2 x i = 0) :
    ∀ i, 1 ≤ i → i ≤ 10 → lvecL a 11 b 2 x i = 0 := by
  sorry

/-- **A2b4** (Step 2(b), second bullet): u_x vanishing on stages 2..11 has weight r_x = 0
(the words C^{k−1}, then cor:hankel(b) with d = 2). -/
theorem S2_weight {n : ℕ} {a : Tab K} {b : Vec K} (h : Cat n 8 11 a b) (x : LComb K 2)
    (hz : ∀ i, 1 ≤ i → i ≤ 10 → lvecL a 11 b 2 x i = 0) : rhoL (catMom n : ℕ → K) 2 x = 0 := by
  sorry

/-- **A2b5**: dim D_2 ≥ 2 (lem:orbit(b) with d = δ, through U_2(δ) ≤ D_2). -/
theorem D2_two {n : ℕ} {a : Tab K} {b : Vec K} (h : Cat n 8 11 a b) (hc : nodes a 10 ≠ 1) :
    2 ≤ Module.finrank K (Dk a 11 (catMom n) b 2) := by
  calc 2 ≤ Module.finrank K (Submodule.span K {projP 11 (defect a 11 n b),
          projP 11 (peelB a 11 (defect a 11 n b)),
          projP 11 (mulCv (nodes a) (defect a 11 n b))}) :=
        orbit_A2b h (D0.irred_11 h) (D0.b10_ne_zero h) hc
    _ = Module.finrank K (Uk a 11 (defect a 11 n b) 2) := by rw [Uk_two]
    _ ≤ Module.finrank K (Dk a 11 (catMom n) b 2) :=
        Submodule.finrank_mono (Uk_delta_le_Dk a 11 n b 2)

/-- **A2b6** (the bijection S_2 → K^5, rank–nullity): some u_x has u_7 = 1 and u_8..u_11 = 0. -/
theorem exists_u7 {n : ℕ} {a : Tab K} {b : Vec K} (h : Cat n 8 11 a b) (hc : nodes a 10 ≠ 1) :
    ∃ x : LComb K 2, lvecL a 11 b 2 x 6 = 1 ∧ ∀ i, 7 ≤ i → i ≤ 10 → lvecL a 11 b 2 x i = 0 := by
  sorry

/-- **Output of Step 2(b).** A left vector u of order 6 with polynomial weight q ω_n,
deg q ≤ 2, u_7 = 1 and u_8 = … = u_11 = 0. -/
theorem step2b {n : ℕ} {a : Tab K} {b : Vec K} (h : Cat n 8 11 a b) (hc : nodes a 10 ≠ 1) :
    ∃ (u : Vec K) (q : K[X]), q.natDegree ≤ 2 ∧ IsG (momR n q) 6 11 a u ∧ u 6 = 1 ∧
      ∀ i, 7 ≤ i → i ≤ 10 → u i = 0 := by
  obtain ⟨x, hx6, hx⟩ := exists_u7 h hc
  have hmem : rhoL (catMom n : ℕ → K) 2 x ∈ Rspace K n 2 := by
    rw [← range_rhoL]; exact LinearMap.mem_range_self _ x
  obtain ⟨q, hq, hqe⟩ := (mem_Rspace_iff n 2 _).1 hmem
  refine ⟨lvecL a 11 b 2 x, q, hq, ?_, hx6, hx⟩
  have hG := leftid_isG h x.toFun 2
  rw [← rhoL_apply, hqe, ← lvecL_apply] at hG
  exact hG

end RK.ThmA.D2b
