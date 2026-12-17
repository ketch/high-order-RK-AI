import RKShort.Superlinear.Data
import RKShort.Superlinear.Nilp

/-!
# Superlinear bound: the block lemma (Steps 2–5 of Theorem 1)

Blueprint: `lean/notes/superlinear/blueprint.md`, Section 3. Source: `realization/superlinear/PROOF.md`,
Proof of Theorem 1, Steps 2–5.

A block is an interval of stages `[s, s')` with no new pivots: the hypotheses `hE`, `hF` below.
`ρ = slRestr n s s'`; `R = ρ(E_j ⊓ M_s)`, `G = ρ(F_j ⊓ M_s)`, `T = R / G`. The Lemma is applied in
the form `sl_sq_rel` (on `R` modulo `G`) to `C` and the block operator `ρ A`.
-/

open Matrix Polynomial Module

noncomputable section

namespace RKShort

variable {K : Type*} [Field K] {n : ℕ}

/-! ## Restriction and the triangular structure -/

theorem sl_A_mem_M {A : Matrix (Fin n) (Fin n) K} (hA : RK.StrictLower A) {s : ℕ} {x : Fin n → K}
    (hx : x ∈ (slM n s : Submodule K (Fin n → K))) : A *ᵥ x ∈ (slM n s : Submodule K (Fin n → K)) := by
  intro i hi
  simp only [mulVec, dotProduct]
  refine Finset.sum_eq_zero fun k _ => ?_
  by_cases hk : i ≤ k
  · rw [hA i k hk, zero_mul]
  · rw [hx k (by rw [not_le] at hk; exact lt_trans hk hi), mul_zero]

/-- `A` maps `M_k` into `M_(k+1)`. -/
theorem sl_A_mem_M_succ {A : Matrix (Fin n) (Fin n) K} (hA : RK.StrictLower A) {k : ℕ} {x : Fin n → K}
    (hx : x ∈ (slM n k : Submodule K (Fin n → K))) :
    A *ᵥ x ∈ (slM n (k + 1) : Submodule K (Fin n → K)) := by
  intro i hi
  simp only [mulVec, dotProduct]
  refine Finset.sum_eq_zero fun m _ => ?_
  by_cases hm : i ≤ m
  · rw [hA i m hm, zero_mul]
  · rw [not_le] at hm
    rw [hx m (by have : m.val < i.val := hm; omega), mul_zero]

theorem sl_C_mem_M (c : Fin n → K) {s : ℕ} {x : Fin n → K}
    (hx : x ∈ (slM n s : Submodule K (Fin n → K))) :
    diagonal c *ᵥ x ∈ (slM n s : Submodule K (Fin n → K)) := by
  intro i hi
  rw [mulVec_diagonal, hx i hi, mul_zero]

theorem sl_restr_mem_M (s s' : ℕ) {k : ℕ} {x : Fin n → K}
    (hx : x ∈ (slM n k : Submodule K (Fin n → K))) :
    slRestr n s s' x ∈ (slM n k : Submodule K (Fin n → K)) := by
  intro i hi
  rw [sl_restr_apply]
  split_ifs
  · exact hx i hi
  · rfl

/-- For `x ∈ M_s`, `ρ (A x) = ρ (A (ρ x))`: the diagonal block of `A` acts on the restriction. -/
theorem sl_restr_A {A : Matrix (Fin n) (Fin n) K} (hA : RK.StrictLower A) {s s' : ℕ} {x : Fin n → K}
    (hx : x ∈ (slM n s : Submodule K (Fin n → K))) :
    slRestr n s s' (A *ᵥ x) = slRestr n s s' (A *ᵥ slRestr n s s' x) := by
  funext i
  rw [sl_restr_apply, sl_restr_apply]
  split_ifs with hi
  · simp only [mulVec, dotProduct]
    refine Finset.sum_congr rfl fun k _ => ?_
    by_cases hk : i ≤ k
    · rw [hA i k hk, zero_mul, zero_mul]
    · rw [not_le] at hk
      have hk' : k.val < i.val := hk
      rw [sl_restr_apply]
      split_ifs with hk2
      · rfl
      · rw [hx k (by omega)]
  · rfl

theorem sl_restr_C (c : Fin n → K) (s s' : ℕ) (x : Fin n → K) :
    slRestr n s s' (diagonal c *ᵥ x) = diagonal c *ᵥ slRestr n s s' x := by
  funext i
  rw [mulVec_diagonal, sl_restr_apply, sl_restr_apply, mulVec_diagonal]
  split_ifs <;> simp

/-- `X^k ∣ P → X^(k+1) ∣ J P`. -/
theorem sl_X_pow_dvd_J {k : ℕ} {P : K[X]} (h : X ^ k ∣ P) : X ^ (k + 1) ∣ RK.polyJ P := by
  obtain ⟨Q, rfl⟩ := h
  induction Q using Polynomial.induction_on' with
  | add p q hp hq => rw [mul_add, map_add]; exact dvd_add hp hq
  | monomial i a =>
    rw [← C_mul_X_pow_eq_monomial, show (X : K[X]) ^ k * (Polynomial.C a * X ^ i) =
      monomial (k + i) a by rw [← C_mul_X_pow_eq_monomial, pow_add]; ring, RK.polyJ_monomial,
      ← C_mul_X_pow_eq_monomial]
    exact dvd_mul_of_dvd_right (pow_dvd_pow X (by omega)) _

theorem sl_derivative_polyJ [CharZero K] (P : K[X]) : derivative (RK.polyJ P) = P := by
  induction P using Polynomial.induction_on' with
  | add P Q hP hQ => rw [LinearMap.map_add, derivative_add, hP, hQ]
  | monomial k c =>
    have hk : (k : K) + 1 ≠ 0 := Nat.cast_add_one_ne_zero k
    rw [RK.polyJ_monomial, derivative_monomial, Nat.add_sub_cancel]
    congr 1
    push_cast
    field_simp

theorem sl_polyJ_injective [CharZero K] : Function.Injective (RK.polyJ : K[X] →ₗ[K] K[X]) :=
  fun P Q h => by rw [← sl_derivative_polyJ P, ← sl_derivative_polyJ Q, h]

/-- The diagonal matrix as an endomorphism. -/
def slDiag (c : Fin n → K) : Module.End K (Fin n → K) := (diagonal c).mulVecLin

theorem sl_diag_apply (c : Fin n → K) (x : Fin n → K) : slDiag c x = diagonal c *ᵥ x := rfl

theorem sl_aeval_diag (c : Fin n → K) (q : K[X]) (x : Fin n → K) :
    Polynomial.aeval (slDiag c) q x = fun i => q.eval (c i) * x i := by
  have hpow : ∀ k : ℕ, ((slDiag c) ^ k) x = fun i => c i ^ k * x i := by
    intro k
    induction k with
    | zero => funext i; simp
    | succ k ih =>
      rw [pow_succ', Module.End.mul_apply, ih, sl_diag_apply]
      funext i
      rw [mulVec_diagonal]
      ring
  induction q using Polynomial.induction_on' with
  | add p q hp hq =>
    rw [map_add, LinearMap.add_apply, hp, hq]
    funext i
    simp [add_mul]
  | monomial k a =>
    rw [Polynomial.aeval_monomial, Module.End.mul_apply, Module.algebraMap_end_apply, hpow]
    funext i
    simp [Polynomial.eval_monomial]
    ring

/-- `C = diag(c)` is annihilated by `∏_{μ ∈ c(stages)} (X - μ)`. -/
theorem sl_aeval_diag_prod [DecidableEq K] (c : Fin n → K) :
    Polynomial.aeval (slDiag c) (∏ μ ∈ Finset.univ.image c, (X - Polynomial.C μ)) = 0 := by
  refine LinearMap.ext fun x => ?_
  rw [sl_aeval_diag, LinearMap.zero_apply]
  funext i
  rw [Polynomial.eval_prod, Pi.zero_apply]
  rw [Finset.prod_eq_zero (Finset.mem_image_of_mem c (Finset.mem_univ i)) (by simp), zero_mul]

/-- The block operator `ρ A`. -/
def slBlockA (A : Matrix (Fin n) (Fin n) K) (s s' : ℕ) : Module.End K (Fin n → K) :=
  slRestr n s s' ∘ₗ A.mulVecLin

theorem sl_blockA_apply (A : Matrix (Fin n) (Fin n) K) (s s' : ℕ) (x : Fin n → K) :
    slBlockA A s s' x = slRestr n s s' (A *ᵥ x) := rfl

theorem sl_blockA_nilpotent {A : Matrix (Fin n) (Fin n) K} (hA : RK.StrictLower A) (s s' : ℕ) :
    IsNilpotent (slBlockA A s s') := by
  refine ⟨n, ?_⟩
  have h : ∀ k : ℕ, ∀ x, ((slBlockA A s s') ^ k) x ∈ (slM n k : Submodule K (Fin n → K)) := by
    intro k
    induction k with
    | zero => intro x i hi; omega
    | succ k ih =>
      intro x
      rw [pow_succ', Module.End.mul_apply, sl_blockA_apply]
      exact sl_restr_mem_M s s' (sl_A_mem_M_succ hA (ih x))
  refine LinearMap.ext fun x => ?_
  have := h n x
  rw [sl_M_ge le_rfl, Submodule.mem_bot] at this
  rw [this, LinearMap.zero_apply]

namespace SLData

variable {j : ℕ} (D : SLData K n j)

theorem E_le' {i i' : ℕ} (h1 : j ≤ i) (h2 : i ≤ i') (h3 : i' ≤ j + 2) : D.E i ≤ D.E i' := by
  obtain ⟨t, rfl⟩ : ∃ t, i' = i + t := ⟨i' - i, by omega⟩
  induction t with
  | zero => exact le_rfl
  | succ t ih => exact (ih (by omega) (by omega)).trans (D.E_mono (i + t) (by omega) (by omega))

theorem F_le' {i i' : ℕ} (h1 : j ≤ i) (h2 : i ≤ i') (h3 : i' ≤ j + 2) : D.F i ≤ D.F i' := by
  obtain ⟨t, rfl⟩ : ∃ t, i' = i + t := ⟨i' - i, by omega⟩
  induction t with
  | zero => exact le_rfl
  | succ t ih => exact (ih (by omega) (by omega)).trans (D.F_mono (i := i + t) (by omega) (by omega))

theorem A_mem_F {i : ℕ} (h1 : j ≤ i) (h2 : i < j + 2) {x : Fin n → K} (hx : x ∈ D.F i) :
    D.A *ᵥ x ∈ D.F (i + 1) := by
  have hE := D.F_le i h1 (by omega) hx
  have h0 := (D.F_iff i h1 (by omega) x hE).1 hx
  obtain ⟨hA, hφ⟩ := D.A_mem i h1 h2 x hE
  exact (D.F_iff (i + 1) (by omega) (by omega) _ hA).2 (by rw [hφ, h0, map_zero])

theorem C_mem_F {i : ℕ} (h1 : j ≤ i) (h2 : i < j + 2) {x : Fin n → K} (hx : x ∈ D.F i) :
    diagonal D.c *ᵥ x ∈ D.F (i + 1) := by
  have hE := D.F_le i h1 (by omega) hx
  have h0 := (D.F_iff i h1 (by omega) x hE).1 hx
  obtain ⟨hC, hφ⟩ := D.C_mem i h1 h2 x hE
  exact (D.F_iff (i + 1) (by omega) (by omega) _ hC).2 (by rw [hφ, h0, mul_zero])

/-- Step 2, first paragraph: on a block, the restrictions `ρ(E_i ⊓ M_s)` and `ρ(F_i ⊓ M_s)` do not
depend on `i ∈ {j, j+1, j+2}`. -/
theorem R_eq {s s' : ℕ} (hss : s ≤ s')
    (hE : slDim (D.E j) s - slDim (D.E j) s' = slDim (D.E (j + 2)) s - slDim (D.E (j + 2)) s')
    (hF : slDim (D.F j) s - slDim (D.F j) s' = slDim (D.F (j + 2)) s - slDim (D.F (j + 2)) s')
    {i : ℕ} (h1 : j ≤ i) (h2 : i ≤ j + 2) :
    (D.E i ⊓ slM n s).map (slRestr n s s') = (D.E j ⊓ slM n s).map (slRestr n s s') ∧
      (D.F i ⊓ slM n s).map (slRestr n s s') = (D.F j ⊓ slM n s).map (slRestr n s s') := by
  constructor
  · have hle : ∀ {a b : ℕ}, j ≤ a → a ≤ b → b ≤ j + 2 →
        (D.E a ⊓ slM n s).map (slRestr n s s') ≤ (D.E b ⊓ slM n s).map (slRestr n s s') :=
      fun ha hab hb => Submodule.map_mono (inf_le_inf_right _ (D.E_le' ha hab hb))
    have hd1 := sl_finrank_restr (D.E j) hss
    have hd2 := sl_finrank_restr (D.E (j + 2)) hss
    have a1 := sl_dim_antitone (D.E j) hss
    have a2 := sl_dim_antitone (D.E (j + 2)) hss
    have heq := Submodule.eq_of_le_of_finrank_eq (hle le_rfl (by omega) le_rfl) (by omega)
    exact le_antisymm (heq ▸ hle h1 h2 le_rfl) (hle le_rfl h1 h2)
  · have hle : ∀ {a b : ℕ}, j ≤ a → a ≤ b → b ≤ j + 2 →
        (D.F a ⊓ slM n s).map (slRestr n s s') ≤ (D.F b ⊓ slM n s).map (slRestr n s s') :=
      fun ha hab hb => Submodule.map_mono (inf_le_inf_right _ (D.F_le' ha hab hb))
    have hd1 := sl_finrank_restr (D.F j) hss
    have hd2 := sl_finrank_restr (D.F (j + 2)) hss
    have a1 := sl_dim_antitone (D.F j) hss
    have a2 := sl_dim_antitone (D.F (j + 2)) hss
    have heq := Submodule.eq_of_le_of_finrank_eq (hle le_rfl (by omega) le_rfl) (by omega)
    exact le_antisymm (heq ▸ hle h1 h2 le_rfl) (hle le_rfl h1 h2)

/-- `R` is invariant under `C`. -/
theorem R_C {s s' : ℕ} (hss : s ≤ s')
    (hE : slDim (D.E j) s - slDim (D.E j) s' = slDim (D.E (j + 2)) s - slDim (D.E (j + 2)) s')
    (hF : slDim (D.F j) s - slDim (D.F j) s' = slDim (D.F (j + 2)) s - slDim (D.F (j + 2)) s') :
    ∀ w ∈ (D.E j ⊓ slM n s).map (slRestr n s s'),
      slDiag D.c w ∈ (D.E j ⊓ slM n s).map (slRestr n s s') := by
  rintro _ ⟨x, ⟨hxE, hxM⟩, rfl⟩
  rw [sl_diag_apply, ← sl_restr_C, ← (D.R_eq hss hE hF (i := j + 1) (by omega) (by omega)).1]
  exact ⟨_, ⟨(D.C_mem j le_rfl (by omega) x hxE).1, sl_C_mem_M _ hxM⟩, rfl⟩

/-- Step 2 (with the Lemma): `A^2 = 0` on `T = R/G`, i.e. `ρ(A^2 x) ∈ G` for `x ∈ E_j ⊓ M_s`. -/
theorem A2_in_G [CharZero K] {s s' : ℕ} (hss : s ≤ s')
    (hE : slDim (D.E j) s - slDim (D.E j) s' = slDim (D.E (j + 2)) s - slDim (D.E (j + 2)) s')
    (hF : slDim (D.F j) s - slDim (D.F j) s' = slDim (D.F (j + 2)) s - slDim (D.F (j + 2)) s')
    {x : Fin n → K} (hx : x ∈ D.E j ⊓ slM n s) :
    slRestr n s s' (D.A *ᵥ (D.A *ᵥ x)) ∈ (D.F j ⊓ slM n s).map (slRestr n s s') := by
  classical
  set ρ : (Fin n → K) →ₗ[K] (Fin n → K) := slRestr n s s' with hρ
  have hRE1 := (D.R_eq hss hE hF (i := j + 1) (by omega) (by omega)).1
  have hRF1 := (D.R_eq hss hE hF (i := j + 1) (by omega) (by omega)).2
  have hRF2 := (D.R_eq hss hE hF (i := j + 2) (by omega) le_rfl).2
  have hAρ : ∀ y ∈ (slM n s : Submodule K (Fin n → K)), slBlockA D.A s s' (ρ y) = ρ (D.A *ᵥ y) :=
    fun y hy => by rw [sl_blockA_apply, ← sl_restr_A D.strictLower hy]
  have key := sl_sq_rel (slDiag D.c) (slBlockA D.A s s') (Finset.univ.image D.c)
    (sl_aeval_diag_prod D.c) ((D.E j ⊓ slM n s).map ρ) ((D.F j ⊓ slM n s).map ρ)
    (D.R_C hss hE hF)
    (by
      rintro _ ⟨y, ⟨hyF, hyM⟩, rfl⟩
      rw [sl_diag_apply, ← sl_restr_C, ← hRF1]
      exact ⟨_, ⟨D.C_mem_F le_rfl (by omega) hyF, sl_C_mem_M _ hyM⟩, rfl⟩)
    (by
      rintro _ ⟨y, ⟨hyE, hyM⟩, rfl⟩
      rw [hAρ y hyM, ← hRE1]
      exact ⟨_, ⟨(D.A_mem j le_rfl (by omega) y hyE).1, sl_A_mem_M D.strictLower hyM⟩, rfl⟩)
    (by
      rintro _ ⟨y, ⟨hyF, hyM⟩, rfl⟩
      rw [hAρ y hyM, ← hRF1]
      exact ⟨_, ⟨D.A_mem_F le_rfl (by omega) hyF, sl_A_mem_M D.strictLower hyM⟩, rfl⟩)
    (sl_blockA_nilpotent D.strictLower s s')
    (by
      rintro _ ⟨y, ⟨hyE, hyM⟩, rfl⟩
      have hAy := sl_A_mem_M D.strictLower hyM
      have hCy := sl_C_mem_M D.c hyM
      rw [hAρ y hyM, sl_diag_apply, ← sl_restr_C, sl_diag_apply, ← sl_restr_C, hAρ _ hCy,
        hAρ _ hAy, ← map_sub, ← map_sub, ← hRF2]
      obtain ⟨hA1, hφA1⟩ := D.A_mem j le_rfl (by omega) y hyE
      obtain ⟨hC1, hφC1⟩ := D.C_mem j le_rfl (by omega) y hyE
      obtain ⟨hCA, hφCA⟩ := D.C_mem (j + 1) (by omega) (by omega) _ hA1
      obtain ⟨hAC, hφAC⟩ := D.A_mem (j + 1) (by omega) (by omega) _ hC1
      obtain ⟨hAA, hφAA⟩ := D.A_mem (j + 1) (by omega) (by omega) _ hA1
      refine ⟨_, ⟨(D.F_iff (j + 2) (by omega) le_rfl _
        (sub_mem (sub_mem hCA hAC) hAA)).2 ?_, sub_mem (sub_mem (sl_C_mem_M _ hAy)
          (sl_A_mem_M D.strictLower hCy)) (sl_A_mem_M D.strictLower hAy)⟩, rfl⟩
      rw [map_sub, map_sub, hφCA, hφAC, hφAA, hφA1, hφC1, sl_X_polyJ, sub_self])
  have := key (ρ x) ⟨x, hx, rfl⟩
  rwa [hAρ x hx.2, hAρ _ (sl_A_mem_M D.strictLower hx.2)] at this

/-- Step 3, inclusion (2): `J^2 A_s(j) ⊆ A_s'(j+2)`. -/
theorem J2_incl [CharZero K] {s s' : ℕ} (hss : s ≤ s')
    (hE : slDim (D.E j) s - slDim (D.E j) s' = slDim (D.E (j + 2)) s - slDim (D.E (j + 2)) s')
    (hF : slDim (D.F j) s - slDim (D.F j) s' = slDim (D.F (j + 2)) s - slDim (D.F (j + 2)) s')
    {x : Fin n → K} (hx : x ∈ D.E j ⊓ slM n s) :
    ∃ z ∈ D.E (j + 2) ⊓ slM n s', D.φ z = RK.polyJ (RK.polyJ (D.φ x)) := by
  have hG := D.A2_in_G hss hE hF hx
  rw [← (D.R_eq hss hE hF (i := j + 2) (by omega) le_rfl).2] at hG
  obtain ⟨g, ⟨hgF, hgM⟩, hg⟩ := hG
  obtain ⟨hA1, hφA1⟩ := D.A_mem j le_rfl (by omega) x hx.1
  obtain ⟨hAA, hφAA⟩ := D.A_mem (j + 1) (by omega) (by omega) _ hA1
  have hgE := D.F_le (j + 2) (by omega) le_rfl hgF
  have hAAM := sl_A_mem_M D.strictLower (sl_A_mem_M D.strictLower hx.2)
  refine ⟨D.A *ᵥ (D.A *ᵥ x) - g, ⟨sub_mem hAA hgE, sl_mem_M_of_restr (sub_mem hAAM hgM) ?_⟩, ?_⟩
  · rw [map_sub, hg, sub_self]
  · rw [map_sub, (D.F_iff (j + 2) (by omega) le_rfl g hgE).1 hgF, sub_zero, hφAA, hφA1]

/-- Step 4, the decomposition along the eigenvalues of `C` on `T`:
`φ x = v + ∑ u_λ` with `v ∈ A_s'(j)`, `u_λ ∈ A_s(j)`, `(t - λ) u_λ ∈ A_s'(j+1)`. -/
theorem decomp {s s' : ℕ} (hss : s ≤ s')
    (hE : slDim (D.E j) s - slDim (D.E j) s' = slDim (D.E (j + 2)) s - slDim (D.E (j + 2)) s')
    (hF : slDim (D.F j) s - slDim (D.F j) s' = slDim (D.F (j + 2)) s - slDim (D.F (j + 2)) s')
    {x : Fin n → K} (hx : x ∈ D.E j ⊓ slM n s) :
    ∃ (S : Finset K) (v : K[X]) (u : K → K[X]), v ∈ (D.E j ⊓ slM n s').map D.φ ∧
      (∀ lam ∈ S, u lam ∈ (D.E j ⊓ slM n s).map D.φ ∧
        (X - Polynomial.C lam) * u lam ∈ (D.E (j + 1) ⊓ slM n s').map D.φ) ∧
      D.φ x = v + ∑ lam ∈ S, u lam := by
  classical
  set ρ : (Fin n → K) →ₗ[K] (Fin n → K) := slRestr n s s' with hρ
  set S := Finset.univ.image D.c with hS
  obtain ⟨t, ht, hxt⟩ := sl_eigen_decomp_mem (slDiag D.c) S (sl_aeval_diag_prod D.c)
    ((D.E j ⊓ slM n s).map ρ) (D.R_C hss hE hF) (⟨x, hx, rfl⟩ : ρ x ∈ (D.E j ⊓ slM n s).map ρ)
  have hpre : ∀ μ, ∃ y : Fin n → K, μ ∈ S → y ∈ D.E j ⊓ slM n s ∧ ρ y = t μ := by
    intro μ
    by_cases hμ : μ ∈ S
    · obtain ⟨y, hy, hyt⟩ := (ht μ hμ).1
      exact ⟨y, fun _ => ⟨hy, hyt⟩⟩
    · exact ⟨0, fun h => absurd h hμ⟩
  choose Y hY using hpre
  have hsumE : ∑ μ ∈ S, Y μ ∈ D.E j ⊓ slM n s := Submodule.sum_mem _ fun μ hμ => (hY μ hμ).1
  refine ⟨S, D.φ (x - ∑ μ ∈ S, Y μ), fun μ => D.φ (Y μ), ⟨x - ∑ μ ∈ S, Y μ,
    ⟨(sub_mem hx hsumE).1, sl_mem_M_of_restr (sub_mem hx hsumE).2 ?_⟩, rfl⟩, fun μ hμ => ?_, ?_⟩
  · rw [map_sub, map_sum, hxt]
    rw [sub_eq_zero]
    exact Finset.sum_congr rfl fun μ hμ => (hY μ hμ).2.symm
  · obtain ⟨⟨hYE, hYM⟩, hYt⟩ := hY μ hμ
    refine ⟨⟨Y μ, ⟨hYE, hYM⟩, rfl⟩, ?_⟩
    obtain ⟨hC1, hφC1⟩ := D.C_mem j le_rfl (by omega) _ hYE
    have hYE1 := D.E_mono j le_rfl (by omega) hYE
    refine ⟨diagonal D.c *ᵥ Y μ - μ • Y μ, ⟨sub_mem hC1 (Submodule.smul_mem _ _ hYE1),
      sl_mem_M_of_restr (sub_mem (sl_C_mem_M _ hYM) (Submodule.smul_mem _ _ hYM)) ?_⟩, ?_⟩
    · rw [map_sub, map_smul, sl_restr_C, ← hρ, hYt, ← sl_diag_apply, (ht μ hμ).2, sub_self]
    · rw [map_sub, map_smul, hφC1, Polynomial.smul_eq_C_mul, sub_mul]
  · rw [map_sub, map_sum, sub_add_cancel]

/-- Step 4: the inclusion (2) is strict if `A_s(j) ≠ 0`: `a_j(s) + 1 ≤ a_{j+2}(s')`. -/
theorem strict [CharZero K] {s s' : ℕ} (hss : s ≤ s')
    (hE : slDim (D.E j) s - slDim (D.E j) s' = slDim (D.E (j + 2)) s - slDim (D.E (j + 2)) s')
    (hF : slDim (D.F j) s - slDim (D.F j) s' = slDim (D.F (j + 2)) s - slDim (D.F (j + 2)) s')
    (hpos : 0 < D.aDim j s) : D.aDim j s + 1 ≤ D.aDim (j + 2) s' := by
  classical
  rw [D.aDim_eq le_rfl (by omega), D.aDim_eq (by omega) le_rfl]
  rw [D.aDim_eq le_rfl (by omega)] at hpos
  set U := (D.E j ⊓ slM n s).map D.φ with hU
  set V2 := (D.E (j + 2) ⊓ slM n s').map D.φ with hV2
  set JJ : K[X] →ₗ[K] K[X] := RK.polyJ ∘ₗ RK.polyJ with hJJ
  have hinj : Function.Injective JJ := sl_polyJ_injective.comp sl_polyJ_injective
  have hincl : U.map JJ ≤ V2 := by
    rintro _ ⟨P, ⟨x, hx, rfl⟩, rfl⟩
    obtain ⟨z, hz, hφ⟩ := D.J2_incl hss hE hF hx
    exact ⟨z, hz, hφ⟩
  have hdimJ : finrank K (U.map JJ) = finrank K U :=
    (Submodule.equivMapOfInjective JJ hinj U).finrank_eq.symm
  by_contra hcon
  have heq : U.map JJ = V2 := Submodule.eq_of_le_of_finrank_le hincl (by omega)
  -- the smallest order of vanishing at 0 in `U`
  have hUne : U ≠ ⊥ := fun h => by rw [h, finrank_bot] at hpos; omega
  obtain ⟨u1, hu1, hu1ne⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hUne
  have hex : ∃ m, ∃ u ∈ U, u ≠ 0 ∧ u.natTrailingDegree = m := ⟨_, u1, hu1, hu1ne, rfl⟩
  set m := Nat.find hex with hm
  obtain ⟨u0, hu0, hu0ne, hu0m⟩ := Nat.find_spec hex
  have hdivU : ∀ u ∈ U, X ^ m ∣ u := by
    intro u hu
    by_cases h0 : u = 0
    · rw [h0]; exact dvd_zero _
    · have hle := Nat.find_min' hex ⟨u, hu, h0, rfl⟩
      rw [Polynomial.X_pow_dvd_iff]
      intro d hd
      exact Polynomial.coeff_eq_zero_of_lt_natTrailingDegree (by omega)
  have hndiv : ¬ X ^ (m + 1) ∣ u0 := by
    rw [Polynomial.X_pow_dvd_iff]
    intro h
    have := h m (by omega)
    have h' : u0.coeff u0.natTrailingDegree = 0 := by rw [hu0m]; exact this
    exact hu0ne (Polynomial.trailingCoeff_eq_zero.mp h')
  have hdivV : ∀ w ∈ V2, X ^ (m + 2) ∣ w := by
    intro w hw
    rw [← heq] at hw
    obtain ⟨u, hu, rfl⟩ := hw
    exact sl_X_pow_dvd_J (sl_X_pow_dvd_J (hdivU u hu))
  obtain ⟨x0, hx0, hx0u⟩ := hu0
  obtain ⟨S, v, u, hv, hu, hsum⟩ := D.decomp hss hE hF hx0
  apply hndiv
  rw [← hx0u, hsum]
  refine dvd_add ?_ (Finset.dvd_sum fun lam hlam => ?_)
  · have hvV : v ∈ V2 := Submodule.map_mono (inf_le_inf_right _ (D.E_le' le_rfl (by omega) le_rfl)) hv
    exact (pow_dvd_pow X (by omega)).trans (hdivV v hvV)
  · obtain ⟨hlU, hlV⟩ := hu lam hlam
    have hlV2 : (X - Polynomial.C lam) * u lam ∈ V2 :=
      Submodule.map_mono (inf_le_inf_right _ (D.E_le' (by omega) (by omega) le_rfl)) hlV
    obtain ⟨r, hr⟩ := hdivU _ hlU
    have h2 := hdivV _ hlV2
    rw [hr, show (X - Polynomial.C lam) * (X ^ m * r) = X ^ m * ((X - Polynomial.C lam) * r) by ring,
      pow_add] at h2
    have h3 : X ^ 2 ∣ (X - Polynomial.C lam) * r :=
      (mul_dvd_mul_iff_left (pow_ne_zero m X_ne_zero)).mp h2
    have hXr : X ∣ r := by
      by_cases hl : lam = 0
      · rw [hl, map_zero, sub_zero, sq] at h3
        exact (mul_dvd_mul_iff_left X_ne_zero).mp h3
      · have h4 : X ∣ (X - Polynomial.C lam) * r := (dvd_pow_self X two_ne_zero).trans h3
        rw [Polynomial.X_dvd_iff, Polynomial.mul_coeff_zero] at h4
        rw [Polynomial.X_dvd_iff]
        simp only [coeff_sub, coeff_X_zero, coeff_C_zero, zero_sub, neg_mul,
          neg_eq_zero, mul_eq_zero] at h4
        exact h4.resolve_left hl
    rw [hr, pow_succ]
    exact mul_dvd_mul_left _ hXr

/-- **Step 5 (the block lemma).** On a block `[s, s')` with `A_s(j) ≠ 0`, the number of elements of
`D_j` in the block, `a_j(s) - a_j(s')`, is at most `f(s) - 1 = a_{j+2}(s) - a_j(s) - 1`. -/
theorem block [CharZero K] {s s' : ℕ} (hss : s ≤ s')
    (hE : slDim (D.E j) s - slDim (D.E j) s' = slDim (D.E (j + 2)) s - slDim (D.E (j + 2)) s')
    (hF : slDim (D.F j) s - slDim (D.F j) s' = slDim (D.F (j + 2)) s - slDim (D.F (j + 2)) s')
    (hpos : 0 < D.aDim j s) :
    D.aDim j s - D.aDim j s' + 1 ≤ D.aDim (j + 2) s - D.aDim j s := by
  have h := D.strict hss hE hF hpos
  have a1 := sl_dim_antitone (D.E j) hss
  have a2 := sl_dim_antitone (D.E (j + 2)) hss
  have a3 := sl_dim_antitone (D.F j) hss
  have a4 := sl_dim_antitone (D.F (j + 2)) hss
  have b1 := D.finrank_map_add (i := j) le_rfl (by omega) s
  have b2 := D.finrank_map_add (i := j) le_rfl (by omega) s'
  have b3 := D.finrank_map_add (i := j + 2) (by omega) le_rfl s
  have b4 := D.finrank_map_add (i := j + 2) (by omega) le_rfl s'
  have c1 : finrank K ↥((D.E j ⊓ slM n s').map D.φ) ≤ finrank K ↥((D.E j ⊓ slM n s).map D.φ) :=
    Submodule.finrank_mono (Submodule.map_mono (inf_le_inf_left _ (sl_M_anti hss)))
  have c2 : finrank K ↥((D.E (j + 2) ⊓ slM n s').map D.φ) ≤
      finrank K ↥((D.E (j + 2) ⊓ slM n s).map D.φ) :=
    Submodule.finrank_mono (Submodule.map_mono (inf_le_inf_left _ (sl_M_anti hss)))
  unfold aDim at h hpos ⊢
  omega

end SLData

end RKShort

end
