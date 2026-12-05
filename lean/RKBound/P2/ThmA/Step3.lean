import RKBound.P2.ThmA.Step2e

/-!
# Thm A (part d), Step 3: reduction to eq:system

Blueprint §3, file `Step3.lean` (A3a–A3e), with interface fix 19 (E5): the rows are R1, R2, R3 only
(T4(d′): G3 = 0 ⇒ G2 = 0), so (R4), node A0h and lem:66(b) are not used.
y = c_6 = c_7 (`nodes a 5 = nodes a 6`), ψ = (t − y) q, g = (t − y) h, G_j = `Lmom (n+j) g`,
c8 = `nodes a 7`.

Helper lemmas added by proof agents must carry the prefix `d3_`.
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RK.ThmA.D3

variable {K : Type*} [Field K] [CharZero K]

omit [CharZero K] in
/-- **A3a** (left part): (C − yI)u has weight (t − y) q ω_n, order 5, and lives on stages 1..5. -/
theorem step3_left {n : ℕ} {a : Tab K} {u : Vec K} {q : K[X]} {y : K}
    (hG : IsG (momR n q) 6 11 a u) (hu : ∀ i, 7 ≤ i → i ≤ 10 → u i = 0)
    (hy5 : nodes a 5 = y) (hy6 : nodes a 6 = y) :
    IsG (momR n ((X - C y) * q)) 5 11 a (fun i => (nodes a i - y) * u i) ∧
      ∀ i, 5 ≤ i → i ≤ 10 → (nodes a i - y) * u i = 0 := by
  refine ⟨?_, fun i h5 h10 => ?_⟩
  · have e : (fun k => momR n q (k + 1) - y * momR n q k) = momR n ((X - C y) * q) :=
      funext (momR_shift n q y)
    have := hG.shiftC y
    rw [e] at this
    exact this
  · obtain rfl | rfl | hi : i = 5 ∨ i = 6 ∨ 7 ≤ i := by omega
    · rw [hy5, sub_self, zero_mul]
    · rw [hy6, sub_self, zero_mul]
    · rw [hu i hi h10, mul_zero]

omit [CharZero K] in
/-- **A3b** (right part): (C − yI)v is a right combination of length ≤ 3 with polynomial
(t − y) h, vanishing on stages 1..7. -/
theorem step3_right {a : Tab K} {v : Vec K} {hh : K[X]} {y : K} (hR : IsRight a 2 v hh)
    (hv : ∀ i ≤ 4, v i = 0) (hy5 : nodes a 5 = y) (hy6 : nodes a 6 = y) :
    IsRight a 3 (fun i => (nodes a i - y) * v i) ((X - C y) * hh) ∧
      ∀ i < 7, (nodes a i - y) * v i = 0 := by
  refine ⟨hR.shift y, fun i hi => ?_⟩
  obtain hi4 | rfl | rfl : i ≤ 4 ∨ i = 5 ∨ i = 6 := by omega
  · rw [hv i hi4, mul_zero]
  · rw [hy5, sub_self, zero_mul]
  · rw [hy6, sub_self, zero_mul]

/-- **A3c** (the rows, E5 form): lem:T4 on g gives (R1), (R2) or (R3). -/
theorem step3_rows {n : ℕ} {a : Tab K} {b : Vec K} (h : Cat n 8 11 a b) (hc : nodes a 10 ≠ 1)
    {v' : Vec K} {g : K[X]} (hR : IsRight a 3 v' g) (hv : ∀ i < 7, v' i = 0) :
    RowCond n g (nodes a 7) .R1 ∨ RowCond n g (nodes a 7) .R2 ∨ RowCond n g (nodes a 7) .R3 := by
  obtain ⟨hb4, hc4, hd4⟩ := T4_poly h (D0.b10_ne_zero h) hc hR hv (by norm_num : 7 + 4 = 11)
    (by norm_num : 3 + 5 ≤ 8)
  by_cases h3 : Lmom (n + 3) g = 0
  · exact Or.inr (Or.inr ⟨hd4 h3, h3⟩)
  · by_cases h2 : Lmom (n + 2) g = 0
    · exact Or.inr (Or.inl ⟨h3, hc4 h3 h2, h2⟩)
    · exact Or.inl ⟨h2, h3, (hb4 h2 h3).2⟩

/-- **A3d**: a monomial h = γ t^d (d = 1, 2, 3) satisfies no row (R1: cor:hankel(a) with k = 3;
R2, R3: two different values of y). -/
theorem not_monomial (n : ℕ) {y c8 γ : K} {d : ℕ} (hγ : γ ≠ 0) (hd1 : 1 ≤ d) (hd3 : d ≤ 3)
    (row : RowA) : ¬ RowCond n ((X - C y) * (C γ * X ^ d)) c8 row := by
  sorry

/-- **A3e** (the three families): lem:hforms for (C − yI)u (prop:supp, r = 5) gives h in one
of the families geo, m4, m1 (monomials excluded by `hmono`), with ψ normalized. -/
theorem families {n : ℕ} {a : Tab K} {u : Vec K} {ψ : K[X]} {v : Vec K} {hh : K[X]}
    (hI5 : Irred a 5) (hG : IsG (momR n ψ) 5 5 a u) (hψ0 : ψ ≠ 0) (hψ : ψ.natDegree ≤ 3)
    (hR : IsRight a 2 v hh) (hne : hh ≠ 0)
    (e1 : Lmom n (ψ * hh) = 0) (e2 : Lmom n (ψ * (X * hh)) = 0) (e3 : Lmom n (ψ * polyJ hh) = 0)
    (hmono : ∀ (γ : K) (d : ℕ), γ ≠ 0 → 1 ≤ d → d ≤ 3 → hh ≠ C γ * X ^ d) :
    ∃ (fam : FamA) (x κ κ' : K), x ≠ 0 ∧ κ ≠ 0 ∧ κ' ≠ 0 ∧ hh = C κ * hFam x fam ∧
      MomNorm n (C κ' * ψ) x fam := by
  sorry

end RK.ThmA.D3
