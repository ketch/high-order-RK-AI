import RKBound.P2.ThmA.Step3

/-!
# Thm A (part d): the interface theorem `thmA_reduction` (blueprint §4.2)

Every point of Cat_n(8,11) with c_11 ≠ 1 gives a solution of eq:system (`SystemA`, part e) for some
family and row. `system_of_data` is the homogeneity bookkeeping (normalizers κ, κ'; ψ written by
its coefficients; the divided difference `qdivA` equals κ' q because ψ(y) = 0; J²h = κ·`hJ2Fam`).

Helper lemmas added by proof agents must carry the prefix `dr_`.
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RK.ThmA.DR

variable {K : Type*} [Field K] [CharZero K]

/-- Homogeneity bookkeeping: normalized data give a solution of eq:system. -/
theorem system_of_data (n : ℕ) (fam : FamA) (row : RowA) (x y c8 κ κ' : K) (q hh : K[X])
    (hq : q.natDegree ≤ 2) (hκ : κ ≠ 0) (hx : x ≠ 0) (hhF : hh = C κ * hFam x fam)
    (hM : MomNorm n (C κ' * ((X - C y) * q)) x fam)
    (hov : Lmom n (q * polyJ (polyJ hh)) = 0)
    (hrow : RowCond n ((X - C y) * hh) c8 row) :
    ∃ a0 a1 a2 a3 : K, SystemA n fam row x y c8 a0 a1 a2 a3 := by
  sorry

end RK.ThmA.DR

namespace RK.ThmA

variable {K : Type*} [Field K] [CharZero K]

/-- **Thm A, Steps 1–3** (blueprint §4.2): reduction of Cat_n(8,11) with c_11 ≠ 1 to eq:system. -/
theorem thmA_reduction {n : ℕ} {a : Tab K} {b : Vec K} (h : Cat n 8 11 a b)
    (hc : nodes a 10 ≠ 1) :
    ∃ (fam : FamA) (row : RowA) (x y c8 a0 a1 a2 a3 : K), SystemA n fam row x y c8 a0 a1 a2 a3 := by
  obtain ⟨v, hh, hR, hne, hv, hv5⟩ := D2.step2a h hc
  obtain ⟨u, q, hq, hG, hu6, hu⟩ := D2b.step2b h hc
  have hq0 : q ≠ 0 := D2.q_ne_zero h hc hG hu6 hu
  have h56 : nodes a 5 = nodes a 6 := D2e.c5_eq_c6 h hc hq0 hq hG hu hR hv hne hv5
  obtain ⟨hG', hu'⟩ := D3.step3_left (y := nodes a 5) hG hu rfl h56.symm
  obtain ⟨hR'', hv''⟩ := D3.step3_right (y := nodes a 5) hR hv rfl h56.symm
  obtain ⟨-, hov⟩ := D2.overlap hG hu hR hv
  have hψ0 : (X - C (nodes a 5)) * q ≠ 0 := mul_ne_zero (X_sub_C_ne_zero _) hq0
  have hψ : ((X - C (nodes a 5)) * q).natDegree ≤ 3 :=
    natDegree_mul_le.trans (by rw [natDegree_X_sub_C]; omega)
  obtain ⟨e1, e2, e3⟩ := D0.orth3 hG' hu' hR hv
  have hI5 : Irred a 5 := (D0.irred_11 h).mono (by norm_num)
  have hG5 := hG'.trunc (r := 5) (by norm_num) (fun i h1 h2 => hu' i h1 (by omega))
  obtain ⟨row, hrow⟩ : ∃ row : RowA, RowCond n ((X - C (nodes a 5)) * hh) (nodes a 7) row := by
    rcases D3.step3_rows h hc hR'' hv'' with hr | hr | hr
    · exact ⟨_, hr⟩
    · exact ⟨_, hr⟩
    · exact ⟨_, hr⟩
  have hmono : ∀ (γ : K) (d : ℕ), γ ≠ 0 → 1 ≤ d → d ≤ 3 → hh ≠ C γ * X ^ d := by
    intro γ d hγ h1 h3 heq
    rw [heq] at hrow
    exact D3.not_monomial n hγ h1 h3 row hrow
  obtain ⟨fam, x, κ, κ', hx, hκ, -, hhF, hM⟩ :=
    D3.families hI5 hG5 hψ0 hψ hR hne e1 e2 e3 hmono
  obtain ⟨a0, a1, a2, a3, hS⟩ :=
    DR.system_of_data n fam row x (nodes a 5) (nodes a 7) κ κ' q hh hq hκ hx hhF hM hov hrow
  exact ⟨fam, row, x, nodes a 5, nodes a 7, a0, a1, a2, a3, hS⟩

end RK.ThmA
