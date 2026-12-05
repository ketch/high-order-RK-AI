import RKBound.P2.ThmA.Bridge
import RKBound.P2.ThmA.GeoElim

/-!
# Thm A Step 5: the geometric family (blueprint part e, E2, nodes G1–G11)

h = t(t − x)(2t − x), ψ normalized by ⟨t^j ψ⟩ = n!·x^(j−1) (j = 1..4). All polynomials are the
integer arrays of `GeoInput.lean` (n, x, y); their meaning is listed there and checked in
`scripts/p2stub_e_check.py` (0 failures). The lemmas below are the bridges from the `LmomA`
hypotheses of `SystemA` to those arrays (proofs: `Br.catMom_clear`, expansion, `linear_combination`,
then `simp [eval2, eval1, …]` on the array side), plus small certificates:

* G1 `psi_eq`: 144·a_i = n!·psiN_i (4×4 Hankel solve, λ_ij of degree ≤ 3, `p2e_bridge.log`).
* G5 `Q1_zero`, G6 `Gy_zero`: from the three (R1) equations (kernel vector, `p2e_bridge.py` item 2).
* G7 `Py_zero`: the overlap with a_i = (n!/144)·psiN_i.
* G2 `R2_rel`/`R3_rel`: (n+j)!·G_j = (1−y)U_j − U_{j+1}, cleared.
* G2′ (U_j ≠ 0) is **not needed**: with y·U0 = U0 − U1, U0³ψ(y) = Σ a_i (U0 − U1)^i U0^(3−i)
  holds without dividing by U0, so `R2_Vpsi` needs no U0 ≠ 0, and the eliminations of
  `GeoElim.lean` exclude every common zero of Th and Vpsi (including U0 = U1 = 0).
* G3 `R2_Th`, `R2_Vpsi` (and R3): U0U2 − U1² = 2(n+2)(n+7)·Th (resp. 2(n+3)(n+8)·Th) and
  U0³·ψ(1 − U1/U0) = (n!/144)·8(n+2)(n+4)(n+5)(n+6)(n+7)³·Vpsi
  (resp. 8(n+3)(n+4)(n+5)(n+7)(n+8)³) after y·U0 = U0 − U1.
* The eliminations are in `GeoElim.lean`. Row (R4) no longer exists (interface fix 19).

Helper names in this file: prefix `geo_`.
-/

open Polynomial

noncomputable section

namespace RK.ThmA.Geo

open RK.ThmA RK.Cert RK.ThmA.GeoIn RK.ThmA.GeoEl

variable {K : Type*} [Field K] [CharZero K]

/-- The conclusion of G1: ψ = (n!/144)·psiN, coefficientwise. -/
def PsiGeo (n : ℕ) (x a0 a1 a2 a3 : K) : Prop :=
  144 * a0 = (n.factorial : K) * eval2 (n : K) x psiN0 ∧
  144 * a1 = (n.factorial : K) * eval2 (n : K) x psiN1 ∧
  144 * a2 = (n.factorial : K) * eval2 (n : K) x psiN2 ∧
  144 * a3 = (n.factorial : K) * eval2 (n : K) x psiN3

/-- G1: the normalization of the geometric family determines ψ. -/
theorem psi_eq (n : ℕ) (x a0 a1 a2 a3 : K) (hM : MomNorm n (psiA a0 a1 a2 a3) x .geo) :
    PsiGeo n x a0 a1 a2 a3 := by
  sorry

/-- G7: the overlap condition (proof.tex Φ(x, y) = 0), cleared: Py(n, x, y) = 0. -/
theorem Py_zero (n : ℕ) (x y a0 a1 a2 a3 : K) (hpsi : PsiGeo n x a0 a1 a2 a3)
    (hov : LmomA n (qdivA a1 a2 a3 y * hJ2Fam x .geo) = 0) : eval3 (n : K) x y Pya = 0 := by
  sorry

/-- G5: the (R1) equations give Θ = 0, cleared: Q1(n, x) = 0. -/
theorem Q1_zero (n : ℕ) (x y c8 : K)
    (hR : ∀ i < 3, LmomA n (X ^ i * (X - C c8) * ((X - C y) * hFam x .geo)) = 0) :
    eval2 (n : K) x Q1a = 0 := by
  sorry

/-- G6: the (R1) equations give Γ = 0, cleared: Gy(n, x, y) = 0. -/
theorem Gy_zero (n : ℕ) (x y c8 : K)
    (hR : ∀ i < 3, LmomA n (X ^ i * (X - C c8) * ((X - C y) * hFam x .geo)) = 0) :
    eval3 (n : K) x y Gya = 0 := by
  sorry

/-- G2 (R2): G1 = G2 = 0 give (1−y)U_1 = U_2 and (1−y)U_2 = U_3 (cleared). -/
theorem R2_rel (n : ℕ) (x y : K) (h1 : LmomA (n + 1) ((X - C y) * hFam x .geo) = 0)
    (h2 : LmomA (n + 2) ((X - C y) * hFam x .geo) = 0) :
    (1 - y) * eval2 (n : K) x R2U0 = eval2 (n : K) x R2U1 ∧
      (1 - y) * eval2 (n : K) x R2U1 = eval2 (n : K) x R2U2 := by
  sorry

/-- G2 (R3): G2 = G3 = 0 give (1−y)U_2 = U_3 and (1−y)U_3 = U_4 (cleared). -/
theorem R3_rel (n : ℕ) (x y : K) (h2 : LmomA (n + 2) ((X - C y) * hFam x .geo) = 0)
    (h3 : LmomA (n + 3) ((X - C y) * hFam x .geo) = 0) :
    (1 - y) * eval2 (n : K) x R3U0 = eval2 (n : K) x R3U1 ∧
      (1 - y) * eval2 (n : K) x R3U1 = eval2 (n : K) x R3U2 := by
  sorry

/-- G3 (R2): Θ_1 = U_1U_3 − U_2² = 0, cleared. -/
theorem R2_Th (n : ℕ) (x y : K) (h1 : (1 - y) * eval2 (n : K) x R2U0 = eval2 (n : K) x R2U1)
    (h2 : (1 - y) * eval2 (n : K) x R2U1 = eval2 (n : K) x R2U2) :
    eval2 (n : K) x R2Th = 0 := by
  sorry

/-- G3 (R3): Θ_2 = U_2U_4 − U_3² = 0, cleared. -/
theorem R3_Th (n : ℕ) (x y : K) (h1 : (1 - y) * eval2 (n : K) x R3U0 = eval2 (n : K) x R3U1)
    (h2 : (1 - y) * eval2 (n : K) x R3U1 = eval2 (n : K) x R3U2) :
    eval2 (n : K) x R3Th = 0 := by
  sorry

/-- G3 (R2): U_1³ψ(Y) = 0 with Y = y = 1 − U_2/U_1, cleared. -/
theorem R2_Vpsi (n : ℕ) (x y a0 a1 a2 a3 : K) (hpsi : PsiGeo n x a0 a1 a2 a3)
    (hy : a0 + a1 * y + a2 * y ^ 2 + a3 * y ^ 3 = 0)
    (h1 : (1 - y) * eval2 (n : K) x R2U0 = eval2 (n : K) x R2U1) :
    eval2 (n : K) x R2Vpsi = 0 := by
  sorry

/-- G3 (R3): U_2³ψ(Y) = 0 with Y = y = 1 − U_3/U_2, cleared. -/
theorem R3_Vpsi (n : ℕ) (x y a0 a1 a2 a3 : K) (hpsi : PsiGeo n x a0 a1 a2 a3)
    (hy : a0 + a1 * y + a2 * y ^ 2 + a3 * y ^ 3 = 0)
    (h1 : (1 - y) * eval2 (n : K) x R3U0 = eval2 (n : K) x R3U1) :
    eval2 (n : K) x R3Vpsi = 0 := by
  sorry

/-- G11: `SystemA` has no solution in the geometric family. -/
theorem false_geo (n : ℕ) (row : RowA) (x y c8 a0 a1 a2 a3 : K)
    (h : SystemA n .geo row x y c8 a0 a1 a2 a3) : False := by
  obtain ⟨_, hM, hy, hov, hrow⟩ := h
  have hpsi := psi_eq n x a0 a1 a2 a3 hM
  cases row with
  | R1 =>
    obtain ⟨_, _, hR⟩ := hrow
    exact R1_elim n x y (Q1_zero n x y c8 hR) (Gy_zero n x y c8 hR)
      (Py_zero n x y a0 a1 a2 a3 hpsi hov)
  | R2 =>
    obtain ⟨_, h1, h2⟩ := hrow
    obtain ⟨r1, r2⟩ := R2_rel n x y h1 h2
    exact R2_elim n x (R2_Th n x y r1 r2) (R2_Vpsi n x y a0 a1 a2 a3 hpsi hy r1)
  | R3 =>
    obtain ⟨h2, h3⟩ := hrow
    obtain ⟨r1, r2⟩ := R3_rel n x y h2 h3
    exact R3_elim n x (R3_Th n x y r1 r2) (R3_Vpsi n x y a0 a1 a2 a3 hpsi hy r1)

end RK.ThmA.Geo
