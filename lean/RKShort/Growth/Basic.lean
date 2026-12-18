import RKShort.Growth.Defs
import RKShort.Two

/-!
# Growth bounds: basic API of rows (Part G10)

Blueprint: `lean/notes/growth/blueprint.md`, Section 4 (basic API). Moved from `Thm.lean` unchanged.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K] {n : ℕ}

namespace Sit

variable (S : Sit K n)

/-- A stage adds at most one row to `R_j`. -/
theorem gr_rows_succ (j i : ℕ) :
    finrank K (S.grRows j (i + 1)) ≤ finrank K (S.grRows j i) + 1 := by
  classical
  let g : S.grRows j (i + 1) →ₗ[K] K :=
    { toFun := fun u => if h : i < n then (u : Fin n → K) ⟨i, h⟩ else 0
      map_add' := fun u v => by split_ifs <;> simp
      map_smul' := fun a u => by split_ifs <;> simp }
  have hrk := LinearMap.finrank_range_add_finrank_ker g
  have hr : finrank K (LinearMap.range g) ≤ 1 :=
    (Submodule.finrank_le _).trans (by simp)
  have hk : finrank K (LinearMap.ker g) ≤ finrank K (S.grRows j i) := by
    rw [← Submodule.finrank_map_subtype_eq (S.grRows j (i + 1)) (LinearMap.ker g)]
    refine Submodule.finrank_mono ?_
    rintro x ⟨u, hu, rfl⟩
    have hu0 : g u = 0 := hu
    obtain ⟨h1, h2, h3⟩ := u.2
    refine ⟨h1, fun l hl => ?_, h3⟩
    rcases Nat.lt_or_ge i (l : ℕ) with hlt | hle
    · exact h2 l hlt
    · have hli : (l : ℕ) = i := le_antisymm hle hl
      have hin : i < n := hli ▸ l.isLt
      have : g u = (u : Fin n → K) ⟨i, hin⟩ := by simp [g, hin]
      rw [this] at hu0
      have hl' : l = ⟨i, hin⟩ := Fin.ext hli
      simpa [hl'] using hu0
  omega

theorem grB_act_X_pow (v : Fin n → K) (m : ℕ) : S.grAct v (X ^ m) = S.twoMom v m := by
  simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, aeval_X_pow, twoMom, grD]

/-- (1) of [S2]: `r A` acts on `V_j` as `f ↦ r (J f)`. -/
theorem gr_act_A [CharZero K] {j s : ℕ} {u : Fin n → K} (hu : u ∈ S.grRows (j + 1) s)
    {f : K[X]} (hf : f ∈ grV (K := K) j) :
    S.grAct (restrFrom S.s0 (u ᵥ* S.A)) f = S.grAct u (RK.polyJ f) := by
  obtain ⟨hdeg, hc0⟩ := hf
  rw [SetLike.mem_coe, Polynomial.mem_degreeLE] at hdeg
  have hc0' : f.coeff 0 = 0 := by simpa using hc0
  have hnat : f.natDegree < j + 1 := by
    rcases eq_or_ne f 0 with h0 | h0
    · simp [h0]
    · rw [degree_eq_natDegree h0] at hdeg
      exact Nat.lt_succ_of_le (by exact_mod_cast hdeg)
  have key : ∀ i, 1 ≤ i → i ≤ j → S.grAct (restrFrom S.s0 (u ᵥ* S.A)) (X ^ i) =
      S.grAct u (RK.polyJ (X ^ i)) := by
    intro i hi1 hij
    have hsh := S.two_shift (k := j) hu.2.2 hi1 hij
    rw [S.grB_act_X_pow, RK.polyJ_X_pow, ← smul_eq_C_mul, map_smul, S.grB_act_X_pow, hsh,
      smul_eq_mul]
    have : ((i : K) + 1) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero i
    field_simp
  conv_lhs => rw [f.as_sum_range' (j + 1) hnat]
  conv_rhs => rw [f.as_sum_range' (j + 1) hnat]
  rw [map_sum, map_sum, map_sum]
  refine Finset.sum_congr rfl fun i hi => ?_
  rw [← C_mul_X_pow_eq_monomial, ← smul_eq_C_mul, map_smul, map_smul, map_smul]
  rcases Nat.eq_zero_or_pos i with rfl | hi1
  · simp [hc0']
  · rw [key i hi1 (by simpa [Nat.lt_succ_iff] using hi)]

/-- (1) of [S2]: `r D` acts on `V_j` as `f ↦ r (t f)`. -/
theorem gr_act_D {j s : ℕ} {u : Fin n → K} (hu : u ∈ S.grRows (j + 1) s)
    {f : K[X]} (hf : f ∈ grV (K := K) j) :
    S.grAct (restrFrom S.s0 (u ᵥ* S.grD)) f = S.grAct u (X * f) := by
  have hr : restrFrom S.s0 (u ᵥ* S.grD) = u ᵥ* S.grD :=
    two_restrFrom_of fun i hi => by rw [grD, vecMul_diagonal, hu.1 i hi, zero_mul]
  rw [hr]
  simp only [grAct, LinearMap.coe_mk, AddHom.coe_mk, map_mul, aeval_X, dotProduct_mulVec]
  rw [vecMul_vecMul]

/-- (D) of [G9b], (N) of [G11]: `D` is diagonal. If `u` ends at `e` and `u D = c u + u'` on the
relevant stages with `u'` ending before `e`, then `c` is the node of `e` and `u'` vanishes at every
stage with node `c`. -/
theorem gr_node {u u' : Fin n → K} {e : Fin n} {c : K} (hu0 : ∀ i : Fin n, (i : ℕ) < S.s0 → u i = 0)
    (he : u e ≠ 0) (hlast : ∀ i : Fin n, e < i → u i = 0) (hu' : ∀ i : Fin n, e ≤ i → u' i = 0)
    (h : restrFrom S.s0 (u ᵥ* S.grD) = c • u + u') :
    c = S.d e ∧ ∀ i : Fin n, S.d i = c → u' i = 0 := by
  have hent : ∀ i : Fin n, (if (i : ℕ) < S.s0 then 0 else u i * S.d i) = c * u i + u' i := by
    intro i
    have := congrFun h i
    simpa [restrFrom, grD, vecMul_diagonal] using this
  have he0 : ¬ (e : ℕ) < S.s0 := fun hlt => he (hu0 e hlt)
  have hc : c = S.d e := by
    have h1 := hent e
    rw [if_neg he0, hu' e le_rfl, add_zero] at h1
    exact mul_right_cancel₀ he (by rw [← h1, mul_comm])
  refine ⟨hc, fun i hi => ?_⟩
  have h1 := hent i
  split_ifs at h1 with hlt
  · rw [hu0 i hlt, mul_zero, zero_add] at h1
    exact h1.symm
  · rw [hi] at h1
    linear_combination -h1

end Sit

end RKShort

end
