import RKBound.Matrix
import RKBound.P2.CalcJ
import RKShort.Superlinear.Pivot

/-!
# Superlinear bound: the abstract data of Theorem 1

Blueprint: `lean/notes/superlinear/blueprint.md`, Section 1. Source: `realization/superlinear/PROOF.md`, Setting.

`SLData K n j` collects what the proof of Theorem 1 uses for one `j`: a strictly lower triangular `A`, a
diagonal `C = diagonal c`, spaces `E i ⊇ F i` (`i = j, j+1, j+2`), and a linear map `φ` (the column
polynomial) with kernel `F i` on `E i`, onto the polynomials of degree `≤ i`, such that
`φ (A x) = J (φ x)` and `φ (C x) = t φ x` for `x ∈ E i`, `i < j + 2`. Columns (`2(j+2) ≤ p`) and rows
(`2(j+2) + 1 ≤ p`, stages reversed) of a generalized tableau of order `p` give such data
(`Instances.lean`).
-/

open Matrix Polynomial Module

noncomputable section

namespace RKShort

/-- The data of Theorem 1 for one `j` (PROOF.md, Setting). -/
structure SLData (K : Type*) [Field K] (n j : ℕ) where
  /-- The stage matrix `A`, strictly lower triangular. -/
  A : Matrix (Fin n) (Fin n) K
  /-- The diagonal of `C`. -/
  c : Fin n → K
  /-- The spaces `E_i`. -/
  E : ℕ → Submodule K (Fin n → K)
  /-- The spaces `F_i` (columns with polynomial zero). -/
  F : ℕ → Submodule K (Fin n → K)
  /-- The polynomial of a column (extended linearly to all columns). -/
  φ : (Fin n → K) →ₗ[K] K[X]
  strictLower : RK.StrictLower A
  E_mono : ∀ i, j ≤ i → i < j + 2 → E i ≤ E (i + 1)
  F_le : ∀ i, j ≤ i → i ≤ j + 2 → F i ≤ E i
  F_iff : ∀ i, j ≤ i → i ≤ j + 2 → ∀ x ∈ E i, x ∈ F i ↔ φ x = 0
  deg_le : ∀ i, j ≤ i → i ≤ j + 2 → ∀ x ∈ E i, (φ x).natDegree ≤ i
  onto : ∀ i, j ≤ i → i ≤ j + 2 → ∀ P : K[X], P.natDegree ≤ i → ∃ x ∈ E i, φ x = P
  A_mem : ∀ i, j ≤ i → i < j + 2 → ∀ x ∈ E i, A *ᵥ x ∈ E (i + 1) ∧ φ (A *ᵥ x) = RK.polyJ (φ x)
  C_mem : ∀ i, j ≤ i → i < j + 2 → ∀ x ∈ E i,
    diagonal c *ᵥ x ∈ E (i + 1) ∧ φ (diagonal c *ᵥ x) = X * φ x

namespace SLData

variable {K : Type*} [Field K] {n j : ℕ} (D : SLData K n j)

/-- `a_i(s) = dim A_s(i)`: the dimension of the polynomials of degree `≤ i` that occur after stage `s`. -/
def aDim (i s : ℕ) : ℕ := slDim (D.E i) s - slDim (D.F i) s

theorem F_mono {i : ℕ} (h1 : j ≤ i) (h2 : i < j + 2) : D.F i ≤ D.F (i + 1) := by
  intro x hx
  have hE := D.F_le i h1 (by omega) hx
  have h0 := (D.F_iff i h1 (by omega) x hE).1 hx
  exact (D.F_iff (i + 1) (by omega) (by omega) x (D.E_mono i h1 h2 hE)).2 h0

theorem inf_ker {i : ℕ} (h1 : j ≤ i) (h2 : i ≤ j + 2) (s : ℕ) :
    (D.E i ⊓ slM n s) ⊓ LinearMap.ker D.φ = D.F i ⊓ slM n s := by
  ext x
  simp only [Submodule.mem_inf, LinearMap.mem_ker]
  constructor
  · rintro ⟨⟨hE, hM⟩, h0⟩
    exact ⟨(D.F_iff i h1 h2 x hE).2 h0, hM⟩
  · rintro ⟨hF, hM⟩
    have hE := D.F_le i h1 h2 hF
    exact ⟨⟨hE, hM⟩, (D.F_iff i h1 h2 x hE).1 hF⟩

/-- `F_i ⊓ M_s` is the kernel of `φ` on `E_i ⊓ M_s`, so `a_i(s) = dim φ(E_i ⊓ M_s)`. -/
theorem finrank_map_add {i : ℕ} (h1 : j ≤ i) (h2 : i ≤ j + 2) (s : ℕ) :
    finrank K ↥((D.E i ⊓ slM n s).map D.φ) + slDim (D.F i) s = slDim (D.E i) s := by
  have := sl_finrank_map_add (D.E i ⊓ slM n s) D.φ
  rw [D.inf_ker h1 h2 s] at this
  exact this

theorem aDim_eq {i : ℕ} (h1 : j ≤ i) (h2 : i ≤ j + 2) (s : ℕ) :
    D.aDim i s = finrank K ↥((D.E i ⊓ slM n s).map D.φ) := by
  have := D.finrank_map_add h1 h2 s
  unfold aDim
  omega

/-- `φ(E_i) = ℙ_i`. -/
theorem map_E {i : ℕ} (h1 : j ≤ i) (h2 : i ≤ j + 2) :
    (D.E i).map D.φ = Polynomial.degreeLE K (i : WithBot ℕ) := by
  apply le_antisymm
  · rintro _ ⟨x, hx, rfl⟩
    rw [Polynomial.mem_degreeLE]
    exact Polynomial.degree_le_of_natDegree_le (D.deg_le i h1 h2 x hx)
  · intro P hP
    rw [Polynomial.mem_degreeLE] at hP
    obtain ⟨x, hx, rfl⟩ := D.onto i h1 h2 P (Polynomial.natDegree_le_iff_degree_le.mpr hP)
    exact ⟨x, hx, rfl⟩

/-- `dim E_i = i + 1 + dim F_i` (`|D_i| = i + 1`). -/
theorem finrank_E {i : ℕ} (h1 : j ≤ i) (h2 : i ≤ j + 2) :
    finrank K (D.E i) = i + 1 + finrank K (D.F i) := by
  have h := D.finrank_map_add h1 h2 0
  unfold slDim at h
  rw [sl_M_zero, inf_top_eq, inf_top_eq, D.map_E h1 h2,
    ← Polynomial.degreeLT_succ_eq_degreeLE,
    (Polynomial.degreeLTEquiv (R := K) (i + 1)).finrank_eq, Module.finrank_fin_fun] at h
  omega

/-- The polynomial identity `t J - J t = J^2` (from `RK.polyJ_X_mul`). -/
theorem sl_X_polyJ [CharZero K] (P : K[X]) :
    X * RK.polyJ P - RK.polyJ (X * P) = RK.polyJ (RK.polyJ P) := by
  rw [RK.polyJ_X_mul]; ring

end SLData

end RKShort

end
