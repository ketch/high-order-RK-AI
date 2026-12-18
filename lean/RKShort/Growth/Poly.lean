import RKShort.Growth.Defs
import RKBound.P2.CalcJ

/-!
# Growth bounds: polynomial lemmas (Part G10; no tableau)

Blueprint: `lean/notes/growth/blueprint.md`, Section 5.2; (Q4) of Section 5.1. Moved from `Thm.lean` unchanged.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K] {n : ℕ}

/-! ## Helpers -/

theorem grA_coeff_polyJ_zero (P : K[X]) : (RK.polyJ P).coeff 0 = 0 := by
  induction P using Polynomial.induction_on' with
  | add P Q hP hQ => rw [LinearMap.map_add, coeff_add, hP, hQ, add_zero]
  | monomial k c => rw [RK.polyJ_monomial]; simp [coeff_monomial]

theorem grA_coeff_polyJ_succ (P : K[X]) (j : ℕ) :
    (RK.polyJ P).coeff (j + 1) = ((j : K) + 1)⁻¹ * P.coeff j := by
  induction P using Polynomial.induction_on' with
  | add P Q hP hQ => rw [LinearMap.map_add, coeff_add, hP, hQ, coeff_add, mul_add]
  | monomial k c =>
    rw [RK.polyJ_monomial]
    by_cases h : k = j
    · subst h; simp [coeff_monomial]
    · simp [coeff_monomial, h]

/-- If all elements of `W` have zero coefficients below `o`, then `J w` and `t w` have zero
coefficient at `o`. -/
theorem grA_coeff_shift {W : Submodule K K[X]} {o : ℕ} (hlow : ∀ w ∈ W, ∀ i < o, w.coeff i = 0)
    {w : K[X]} (hw : w ∈ W) :
    (RK.polyJ w).coeff o = 0 ∧ (X * w).coeff o = 0 := by
  rcases o with _ | o
  · exact ⟨grA_coeff_polyJ_zero w, by simp⟩
  · refine ⟨?_, ?_⟩
    · rw [grA_coeff_polyJ_succ, hlow w hw o (Nat.lt_succ_self o), mul_zero]
    · rw [coeff_X_mul, hlow w hw o (Nat.lt_succ_self o)]


theorem grA_derivative_polyJ [CharZero K] (P : K[X]) : derivative (RK.polyJ P) = P := by
  ext j
  rw [coeff_derivative, grA_coeff_polyJ_succ]
  have : ((j : K) + 1) ≠ 0 := Nat.cast_add_one_ne_zero j
  field_simp

theorem grA_polyJ_injective [CharZero K] : Function.Injective (RK.polyJ : K[X] →ₗ[K] K[X]) := by
  intro P Q h
  rw [← grA_derivative_polyJ P, ← grA_derivative_polyJ Q, h]

theorem grA_polyJ_derivative [CharZero K] {P : K[X]} (h : P.coeff 0 = 0) :
    RK.polyJ (derivative P) = P := by
  ext j
  rcases j with _ | j
  · rw [grA_coeff_polyJ_zero, h]
  · rw [grA_coeff_polyJ_succ, coeff_derivative]
    have : ((j : K) + 1) ≠ 0 := Nat.cast_add_one_ne_zero j
    push_cast
    field_simp

theorem grA_degreeLE_fd (N : ℕ) : FiniteDimensional K (Polynomial.degreeLE K (N : WithBot ℕ)) := by
  have h : Polynomial.degreeLE K (N : WithBot ℕ) ≤ Polynomial.degreeLT K (N + 1) := by
    intro q hq
    rw [mem_degreeLE] at hq
    rw [mem_degreeLT]
    exact lt_of_le_of_lt hq (by exact_mod_cast Nat.lt_succ_self N)
  have : FiniteDimensional K (Polynomial.degreeLT K (N + 1)) :=
    LinearEquiv.finiteDimensional (degreeLTEquiv K (N + 1)).symm
  exact Submodule.finiteDimensional_of_le h

theorem grA_fd {S : Submodule K K[X]} (N : ℕ) (h : ∀ q ∈ S, q.natDegree ≤ N) :
    FiniteDimensional K S := by
  have := grA_degreeLE_fd (K := K) N
  refine Submodule.finiteDimensional_of_le (S₂ := Polynomial.degreeLE K (N : WithBot ℕ)) ?_
  intro q hq
  rw [mem_degreeLE]
  exact (natDegree_le_iff_degree_le).1 (h q hq)

theorem grA_mem_grV {k : ℕ} {q : K[X]} (h : q ∈ grV (K := K) k) : q.natDegree ≤ k ∧ q.coeff 0 = 0 := by
  rcases h with ⟨h1, h2⟩
  have h1' : q ∈ Polynomial.degreeLE K (k : WithBot ℕ) := h1
  have h2' : q ∈ LinearMap.ker (Polynomial.lcoeff K 0) := h2
  rw [mem_degreeLE] at h1'
  rw [LinearMap.mem_ker, lcoeff_apply] at h2'
  exact ⟨natDegree_le_iff_degree_le.2 h1', h2'⟩

theorem grA_natDegree_polyJ_le (P : K[X]) : (RK.polyJ P).natDegree ≤ P.natDegree + 1 :=
  pair_natDegree_polyJ_le P

/-- Iterated `J`: coefficients below `o + j` vanish if those of `P` below `o` do; the coefficient at
`i + j` is a nonzero multiple of that at `i`. -/
theorem grA_iter_low {P : K[X]} {o : ℕ} (hP : ∀ i < o, P.coeff i = 0) (j : ℕ) :
    ∀ m < o + j, (RK.polyJ^[j] P).coeff m = 0 := by
  induction j with
  | zero => simpa using hP
  | succ j ih =>
    intro m hm
    rw [Function.iterate_succ_apply']
    rcases m with _ | m
    · exact grA_coeff_polyJ_zero _
    · rw [grA_coeff_polyJ_succ, ih m (by omega), mul_zero]

theorem grA_iter_coeff [CharZero K] (P : K[X]) (i j : ℕ) :
    ∃ c : K, c ≠ 0 ∧ (RK.polyJ^[j] P).coeff (i + j) = c * P.coeff i := by
  induction j with
  | zero => exact ⟨1, one_ne_zero, by simp⟩
  | succ j ih =>
    obtain ⟨c, hc, h⟩ := ih
    refine ⟨((↑(i + j) : K) + 1)⁻¹ * c, mul_ne_zero (inv_ne_zero (Nat.cast_add_one_ne_zero (i + j))) hc, ?_⟩
    rw [Function.iterate_succ_apply', show i + (j + 1) = (i + j) + 1 by omega, grA_coeff_polyJ_succ, h]
    ring

theorem grA_iter_natDegree (P : K[X]) (j : ℕ) : (RK.polyJ^[j] P).natDegree ≤ P.natDegree + j := by
  induction j with
  | zero => simp
  | succ j ih =>
    rw [Function.iterate_succ_apply']
    exact (grA_natDegree_polyJ_le _).trans (by omega)

/-! ## Polynomial lemmas ([G10] Lemma 1) -/

/-- `Φ_c(W)`: functionals with `f(J w) = 0` and `f((t - c) w) = 0` for `w ∈ W`. -/
def grPhi (W : Submodule K K[X]) (c : K) : Submodule K (K[X] →ₗ[K] K) where
  carrier := {f | ∀ w ∈ W, f (RK.polyJ w) = 0 ∧ f ((X - Polynomial.C c) * w) = 0}
  add_mem' {f g} hf hg w hw := ⟨by simp [(hf w hw).1, (hg w hw).1], by simp [(hf w hw).2, (hg w hw).2]⟩
  zero_mem' w _ := ⟨rfl, rfl⟩
  smul_mem' a f hf w hw := ⟨by simp [(hf w hw).1], by simp [(hf w hw).2]⟩

/-- `Σ(W)`: the nodes `c` for which some `f ∈ Φ_c(W)` is not zero on `W`. -/
def grSigma (W : Submodule K K[X]) : Set K :=
  {c | ∃ f ∈ grPhi W c, ∃ w ∈ W, f w ≠ 0}


/-! ## Krylov chains (for [G10] Lemma 1 (i)) -/

/-- `U 0 = W`, `U (i+1) = W ∩ J⁻¹(U i)`: the `w ∈ W` with `J w, …, J^(i) w ∈ W`. -/
def grA_chain (W : Submodule K K[X]) : ℕ → Submodule K K[X]
  | 0 => W
  | i + 1 => W ⊓ (grA_chain W i).comap RK.polyJ

theorem grA_chain_le (W : Submodule K K[X]) (i : ℕ) : grA_chain W i ≤ W := by
  cases i with
  | zero => exact le_rfl
  | succ i => exact inf_le_left

theorem grA_chain_iter (W : Submodule K K[X]) :
    ∀ i (p : K[X]), p ∈ grA_chain W i → ∀ j ≤ i, RK.polyJ^[j] p ∈ W := by
  intro i
  induction i with
  | zero =>
    intro p hp j hj
    obtain rfl : j = 0 := by omega
    exact hp
  | succ i ih =>
    intro p hp j hj
    rcases hp with ⟨hpW, hpJ⟩
    rcases j with _ | j
    · exact hpW
    · rw [Function.iterate_succ_apply]
      exact ih _ hpJ j (by omega)

theorem grA_range_J [CharZero K] {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k) :
    W ≤ LinearMap.range (RK.polyJ : K[X] →ₗ[K] K[X]) := by
  intro q hq
  exact ⟨derivative q, grA_polyJ_derivative (grA_mem_grV (hW hq)).2⟩

theorem grA_W_fd {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k) : FiniteDimensional K W :=
  grA_fd k fun q hq => (grA_mem_grV (hW hq)).1

theorem grA_comap_fd [CharZero K] {k : ℕ} {U : Submodule K K[X]} (hU : U ≤ grV k) :
    FiniteDimensional K (U.comap RK.polyJ) := by
  refine grA_fd k fun t ht => ?_
  have h1 := (grA_mem_grV (hU ht)).1
  rw [← grA_derivative_polyJ t]
  exact (natDegree_derivative_le _).trans (by omega)

theorem grA_finrank_comap [CharZero K] {k : ℕ} {U : Submodule K K[X]} (hU : U ≤ grV k) :
    finrank K (U.comap RK.polyJ) = finrank K U := by
  rw [(Submodule.equivMapOfInjective RK.polyJ grA_polyJ_injective (U.comap RK.polyJ)).finrank_eq,
    Submodule.map_comap_eq_of_le (grA_range_J hU)]

theorem grA_V_le {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k) :
    W ⊔ W.map RK.polyJ ≤ Polynomial.degreeLE K ((k + 1 : ℕ) : WithBot ℕ) := by
  refine sup_le (fun q (hq : q ∈ W) => ?_) (Submodule.map_le_iff_le_comap.2 fun q (hq : q ∈ W) => ?_)
  · rw [mem_degreeLE]
    exact natDegree_le_iff_degree_le.1 ((grA_mem_grV (hW hq)).1.trans (by omega))
  · show RK.polyJ q ∈ Polynomial.degreeLE K ((k + 1 : ℕ) : WithBot ℕ)
    rw [mem_degreeLE]
    exact natDegree_le_iff_degree_le.1 ((grA_natDegree_polyJ_le q).trans
      (by have := (grA_mem_grV (hW hq)).1; omega))

theorem grA_Q1_le {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k) :
    grQ1 W ≤ Polynomial.degreeLE K ((k + 1 : ℕ) : WithBot ℕ) := by
  refine sup_le (sup_le (fun q (hq : q ∈ W) => ?_)
    (Submodule.map_le_iff_le_comap.2 fun q (hq : q ∈ W) => ?_))
    (Submodule.map_le_iff_le_comap.2 fun q (hq : q ∈ W) => ?_)
  · exact grA_V_le hW (Submodule.mem_sup_left hq)
  · show (LinearMap.mulLeft K (X : K[X])) q ∈ Polynomial.degreeLE K ((k + 1 : ℕ) : WithBot ℕ)
    rw [LinearMap.mulLeft_apply, mem_degreeLE]
    refine natDegree_le_iff_degree_le.1 ((natDegree_mul_le).trans ?_)
    have := (grA_mem_grV (hW hq)).1
    have hX : (X : K[X]).natDegree ≤ 1 := natDegree_X_le
    omega
  · exact grA_V_le hW (Submodule.mem_sup_right ⟨q, hq, rfl⟩)

theorem grA_chain_dim [CharZero K] {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k)
    (hV : finrank K ↥(W ⊔ W.map RK.polyJ) ≤ finrank K W + 1) (i : ℕ) :
    finrank K W ≤ finrank K (grA_chain W i) + i := by
  haveI := grA_W_fd hW
  induction i with
  | zero => show finrank K W ≤ finrank K W + 0; omega
  | succ i ih =>
    set U := grA_chain W i
    have hUW : U ≤ W := grA_chain_le W i
    have hUV : U ≤ grV k := hUW.trans hW
    haveI := grA_comap_fd hUV
    haveI : FiniteDimensional K ↥(W ⊔ W.map RK.polyJ) := by
      haveI := grA_degreeLE_fd (K := K) (k + 1)
      exact Submodule.finiteDimensional_of_le (grA_V_le hW)
    have hT := grA_finrank_comap hUV
    have hsup := Submodule.finrank_sup_add_finrank_inf_eq W (U.comap RK.polyJ)
    have hmap : finrank K ↥(W ⊔ U.comap RK.polyJ) ≤ finrank K ↥(W ⊔ W.map RK.polyJ) := by
      rw [(Submodule.equivMapOfInjective RK.polyJ grA_polyJ_injective
        (W ⊔ U.comap RK.polyJ)).finrank_eq]
      apply Submodule.finrank_mono
      rw [Submodule.map_sup, Submodule.map_comap_eq_of_le ((hUW.trans (grA_range_J hW)))]
      exact sup_le (le_sup_right) (hUW.trans le_sup_left)
    show finrank K W ≤ finrank K ↥(W ⊓ U.comap RK.polyJ) + (i + 1)
    omega


/-! ## Chains for multiplication by `t` (for [S2] Lemma 2) -/

/-- `U 0 = W`, `U (i+1) = W ∩ t⁻¹(U i)`. -/
def grA_xchain (W : Submodule K K[X]) : ℕ → Submodule K K[X]
  | 0 => W
  | i + 1 => W ⊓ (grA_xchain W i).comap (LinearMap.mulLeft K (X : K[X]))

theorem grA_xchain_le (W : Submodule K K[X]) (i : ℕ) : grA_xchain W i ≤ W := by
  cases i with
  | zero => exact le_rfl
  | succ i => exact inf_le_left

theorem grA_xchain_iter (W : Submodule K K[X]) :
    ∀ i (p : K[X]), p ∈ grA_xchain W i → ∀ j ≤ i, (X : K[X]) ^ j * p ∈ W := by
  intro i
  induction i with
  | zero =>
    intro p hp j hj
    obtain rfl : j = 0 := by omega
    rw [pow_zero, one_mul]; exact hp
  | succ i ih =>
    intro p hp j hj
    rcases hp with ⟨hpW, hpJ⟩
    rcases j with _ | j
    · rw [pow_zero, one_mul]; exact hpW
    · have := ih _ hpJ j (by omega)
      rw [LinearMap.mulLeft_apply] at this
      rwa [pow_succ, mul_assoc]

theorem grA_X_injective : Function.Injective (LinearMap.mulLeft K (X : K[X])) := by
  intro p q h
  simp only [LinearMap.mulLeft_apply] at h
  exact mul_left_cancel₀ X_ne_zero h

theorem grA_range_X {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k) :
    W ≤ LinearMap.range (LinearMap.mulLeft K (X : K[X])) := by
  intro q hq
  obtain ⟨r, hr⟩ := X_dvd_iff.2 (grA_mem_grV (hW hq)).2
  exact ⟨r, by rw [LinearMap.mulLeft_apply, hr]⟩

theorem grA_xcomap_fd {k : ℕ} {U : Submodule K K[X]} (hU : U ≤ grV k) :
    FiniteDimensional K (U.comap (LinearMap.mulLeft K (X : K[X]))) := by
  refine grA_fd k fun t ht => ?_
  have h1 := (grA_mem_grV (hU ht)).1
  rw [LinearMap.mulLeft_apply] at h1
  rcases eq_or_ne t 0 with rfl | h0
  · simp
  · rw [natDegree_X_mul h0] at h1; omega

theorem grA_xchain_dim {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k)
    [FiniteDimensional K ↥(W ⊔ W.map (LinearMap.mulLeft K (X : K[X])))]
    (hV : finrank K ↥(W ⊔ W.map (LinearMap.mulLeft K (X : K[X]))) ≤ finrank K W + 1) (i : ℕ) :
    finrank K W ≤ finrank K (grA_xchain W i) + i := by
  haveI := grA_W_fd hW
  induction i with
  | zero => show finrank K W ≤ finrank K W + 0; omega
  | succ i ih =>
    set T := LinearMap.mulLeft K (X : K[X])
    set U := grA_xchain W i
    have hUW : U ≤ W := grA_xchain_le W i
    have hUV : U ≤ grV k := hUW.trans hW
    haveI := grA_xcomap_fd hUV
    have hT : finrank K (U.comap T) = finrank K U := by
      rw [(Submodule.equivMapOfInjective T grA_X_injective (U.comap T)).finrank_eq,
        Submodule.map_comap_eq_of_le (hUW.trans (grA_range_X hW))]
    have hsup := Submodule.finrank_sup_add_finrank_inf_eq W (U.comap T)
    have hmap : finrank K ↥(W ⊔ U.comap T) ≤ finrank K ↥(W ⊔ W.map T) := by
      rw [(Submodule.equivMapOfInjective T grA_X_injective (W ⊔ U.comap T)).finrank_eq]
      apply Submodule.finrank_mono
      rw [Submodule.map_sup, Submodule.map_comap_eq_of_le (hUW.trans (grA_range_X hW))]
      exact sup_le (le_sup_right) (hUW.trans le_sup_left)
    show finrank K W ≤ finrank K ↥(W ⊓ U.comap T) + (i + 1)
    omega

theorem grA_finrank_degreeLT (n : ℕ) : finrank K (Polynomial.degreeLT K n) = n := by
  rw [(degreeLTEquiv K n).finrank_eq, Module.finrank_fin_fun]

/-- `u · P_(<n) ≤ W` when `t^j u ∈ W` for `j < n`. -/
theorem grA_map_le {W : Submodule K K[X]} {u : K[X]} {n : ℕ}
    (hu : ∀ j < n, (X : K[X]) ^ j * u ∈ W) :
    (Polynomial.degreeLT K n).map (LinearMap.mulLeft K u) ≤ W := by
  rintro _ ⟨t, ht, rfl⟩
  rw [LinearMap.mulLeft_apply]
  have ht2 : t ∈ Polynomial.degreeLT K n := ht
  rw [mem_degreeLT] at ht2
  replace ht := ht2
  have htn : t.natDegree < n ∨ t = 0 := by
    rcases eq_or_ne t 0 with h | h
    · exact Or.inr h
    · left; exact (natDegree_lt_iff_degree_lt h).2 ht
  rcases htn with htn | rfl
  · rw [t.as_sum_range' n htn, Finset.mul_sum]
    refine Submodule.sum_mem _ fun j hj => ?_
    rw [← C_mul_X_pow_eq_monomial, show u * (C (t.coeff j) * X ^ j) = t.coeff j • (X ^ j * u) by
      rw [smul_eq_C_mul]; ring]
    exact Submodule.smul_mem _ _ (hu j (Finset.mem_range.1 hj))
  · simp


/-! ## Spans of `p, J p, …` -/

/-- `Sp p m = span {J^j p : j < m}`. -/
def grA_Sp (p : K[X]) (m : ℕ) : Submodule K K[X] :=
  Submodule.span K ((fun j => RK.polyJ^[j] p) '' {j | j < m})

theorem grA_Sp_succ (p : K[X]) (m : ℕ) :
    grA_Sp p (m + 1) = grA_Sp p m ⊔ K ∙ (RK.polyJ^[m] p) := by
  have : {j : ℕ | j < m + 1} = insert m {j | j < m} := by
    ext j; simp only [Set.mem_setOf_eq, Set.mem_insert_iff]; omega
  rw [grA_Sp, this, Set.image_insert_eq, Submodule.span_insert, sup_comm]
  rfl

theorem grA_Sp_zero (p : K[X]) : grA_Sp p 0 = ⊥ := by
  simp [grA_Sp]

theorem grA_Sp_fd (p : K[X]) (m : ℕ) : FiniteDimensional K (grA_Sp p m) :=
  FiniteDimensional.span_of_finite K ((Set.finite_lt_nat m).image _)

theorem grA_lead [CharZero K] {p : K[X]} (hp : p ≠ 0) (j : ℕ) :
    (RK.polyJ^[j] p).coeff (p.natDegree + j) ≠ 0 := by
  obtain ⟨c, hc, h⟩ := grA_iter_coeff p p.natDegree j
  rw [h]
  exact mul_ne_zero hc (by rwa [← leadingCoeff, leadingCoeff_ne_zero])

theorem grA_Sp_degLT (p : K[X]) (m : ℕ) : grA_Sp p m ≤ Polynomial.degreeLT K (p.natDegree + m) := by
  rw [grA_Sp, Submodule.span_le]
  rintro _ ⟨j, hj, rfl⟩
  simp only [Set.mem_setOf_eq] at hj
  rw [SetLike.mem_coe, mem_degreeLT]
  refine (degree_le_natDegree).trans_lt ?_
  exact_mod_cast lt_of_le_of_lt (grA_iter_natDegree p j) (by omega)

theorem grA_not_mem_degLT [CharZero K] {p : K[X]} (hp : p ≠ 0) (m : ℕ) :
    RK.polyJ^[m] p ∉ Polynomial.degreeLT K (p.natDegree + m) := by
  intro h
  rw [mem_degreeLT] at h
  exact grA_lead hp m (coeff_eq_zero_of_degree_lt h)

theorem grA_Sp_finrank [CharZero K] {p : K[X]} (hp : p ≠ 0) (m : ℕ) :
    m ≤ finrank K (grA_Sp p m) := by
  induction m with
  | zero => simp
  | succ m ih =>
    haveI := grA_Sp_fd p (m + 1)
    have hlt : grA_Sp p m < grA_Sp p (m + 1) := by
      rw [grA_Sp_succ]
      refine lt_of_le_of_ne le_sup_left fun heq => ?_
      have hmem : RK.polyJ^[m] p ∈ grA_Sp p m := by
        rw [heq]; exact Submodule.mem_sup_right (Submodule.mem_span_singleton_self _)
      exact grA_not_mem_degLT hp m (grA_Sp_degLT p m hmem)
    have := Submodule.finrank_lt_finrank_of_lt hlt
    omega

theorem grA_Sp_reduce [CharZero K] {p : K[X]} (hp : p ≠ 0) :
    ∀ m, 3 ≤ m → ∀ s ∈ grA_Sp p m, s ∈ Polynomial.degreeLT K (p.natDegree + 3) → s ∈ grA_Sp p 3 := by
  intro m hm
  induction m, hm using Nat.le_induction with
  | base => intro s hs _; exact hs
  | succ m hm ih =>
    intro s hs hdeg
    rw [grA_Sp_succ, Submodule.mem_sup] at hs
    obtain ⟨s', hs', y, hy, rfl⟩ := hs
    obtain ⟨a, rfl⟩ := Submodule.mem_span_singleton.1 hy
    have h1 : s'.coeff (p.natDegree + m) = 0 :=
      coeff_eq_zero_of_degree_lt (mem_degreeLT.1 (grA_Sp_degLT p m hs'))
    have h2 : (s' + a • RK.polyJ^[m] p).coeff (p.natDegree + m) = 0 := by
      refine coeff_eq_zero_of_degree_lt ((mem_degreeLT.1 hdeg).trans_le ?_)
      exact_mod_cast (by omega : p.natDegree + 3 ≤ p.natDegree + m)
    have h3 : (a • RK.polyJ^[m] p).coeff (p.natDegree + m) =
        a * (RK.polyJ^[m] p).coeff (p.natDegree + m) := by simp
    rw [coeff_add, h1, zero_add, h3] at h2
    have ha : a = 0 := (mul_eq_zero.1 h2).resolve_right (grA_lead hp m)
    subst ha
    rw [zero_smul, add_zero] at hdeg ⊢
    exact ih s' hs' hdeg

theorem grA_Sp_three (p s : K[X]) (hs : s ∈ grA_Sp p 3) :
    ∃ b₀ b₁ b₂ : K, s = b₀ • p + b₁ • RK.polyJ p + b₂ • RK.polyJ (RK.polyJ p) := by
  rw [grA_Sp_succ, grA_Sp_succ, grA_Sp_succ, grA_Sp_zero, bot_sup_eq] at hs
  obtain ⟨s1, hs1, y2, hy2, rfl⟩ := Submodule.mem_sup.1 hs
  obtain ⟨b₂, rfl⟩ := Submodule.mem_span_singleton.1 hy2
  obtain ⟨s0, hs0, y1, hy1, rfl⟩ := Submodule.mem_sup.1 hs1
  obtain ⟨b₁, rfl⟩ := Submodule.mem_span_singleton.1 hy1
  obtain ⟨b₀, rfl⟩ := Submodule.mem_span_singleton.1 hs0
  exact ⟨b₀, b₁, b₂, by simp⟩

theorem grA_iter_monomial [CharZero K] (o : ℕ) (a : K) :
    ∀ j, ∃ a' : K, RK.polyJ^[j] (monomial o a) = monomial (o + j) a' := by
  intro j
  induction j with
  | zero => exact ⟨a, by simp⟩
  | succ j ih =>
    obtain ⟨a', h⟩ := ih
    refine ⟨((↑(o + j) : K) + 1)⁻¹ * a', ?_⟩
    rw [Function.iterate_succ_apply', h, RK.polyJ_monomial, show o + j + 1 = o + (j + 1) by omega]

/-- `f ((X - c) w) = 0` gives `f (X w) = c f w`. -/
theorem grA_phi_X {W : Submodule K K[X]} {c : K} {f : K[X] →ₗ[K] K} (hf : f ∈ grPhi W c) {w : K[X]}
    (hw : w ∈ W) : f (X * w) = c * f w := by
  have h := (hf w hw).2
  rw [sub_mul, map_sub, Polynomial.C_mul', map_smul, smul_eq_mul, sub_eq_zero] at h
  exact h

theorem grA_Q1_left {W : Submodule K K[X]} {w : K[X]} (hw : w ∈ W) : w ∈ grQ1 W :=
  Submodule.mem_sup_left (Submodule.mem_sup_left hw)

theorem grA_Q1_X {W : Submodule K K[X]} {w : K[X]} (hw : w ∈ W) : X * w ∈ grQ1 W :=
  Submodule.mem_sup_left (Submodule.mem_sup_right ⟨w, hw, rfl⟩)

theorem grA_Q1_J {W : Submodule K K[X]} {w : K[X]} (hw : w ∈ W) : RK.polyJ w ∈ grQ1 W :=
  Submodule.mem_sup_right ⟨w, hw, rfl⟩


/-! ## Helpers for [G10] Lemma 2 -/

/-- A functional that vanishes on `P ∩ ker ω` is a multiple of `ω` on `P`. -/
theorem grA_mult (P : Submodule K K[X]) (φ ω : K[X] →ₗ[K] K) (h0 : ∃ y₀ ∈ P, ω y₀ ≠ 0)
    (h : ∀ y ∈ P, ω y = 0 → φ y = 0) : ∃ κ : K, ∀ y ∈ P, φ y = κ * ω y := by
  obtain ⟨y₀, hy₀, hω⟩ := h0
  refine ⟨φ y₀ / ω y₀, fun y hy => ?_⟩
  have hm : y - (ω y / ω y₀) • y₀ ∈ P := sub_mem hy (Submodule.smul_mem _ _ hy₀)
  have := h _ hm (by rw [map_sub, map_smul, smul_eq_mul]; field_simp; ring)
  rw [map_sub, map_smul, smul_eq_mul, sub_eq_zero] at this
  rw [this]; field_simp

theorem grA_finrank_degreeLE (m : ℕ) : finrank K (Polynomial.degreeLE K (m : WithBot ℕ)) = m + 1 := by
  rw [← degreeLT_succ_eq_degreeLE, grA_finrank_degreeLT]

theorem grA_natDegree_X_pow_mul {y : K[X]} (hy : y ≠ 0) (j : ℕ) :
    ((X : K[X]) ^ j * y).natDegree = j + y.natDegree := by
  rw [natDegree_mul (pow_ne_zero _ X_ne_zero) hy, natDegree_X_pow]

/-- `t Y ⊄ Y` for `Y ≠ 0` in `V_k`, so `dim Q₁(Y) ≥ dim Y + 1`. -/
theorem grA_Q1_ge {k : ℕ} {Y : Submodule K K[X]} (hY : Y ≤ grV k) (hne : Y ≠ ⊥) :
    finrank K Y + 1 ≤ finrank K (grQ1 Y) := by
  haveI : FiniteDimensional K (Polynomial.degreeLE K ((k + 1 : ℕ) : WithBot ℕ)) :=
    grA_degreeLE_fd (k + 1)
  haveI hQfd : FiniteDimensional K (grQ1 Y) := Submodule.finiteDimensional_of_le (grA_Q1_le hY)
  have hlt : Y < grQ1 Y := by
    refine lt_of_le_of_ne (fun q hq => grA_Q1_left hq) fun heq => ?_
    obtain ⟨y, hy, hy0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hne
    have hpow : ∀ j, (X : K[X]) ^ j * y ∈ Y := by
      intro j
      induction j with
      | zero => rw [pow_zero, one_mul]; exact hy
      | succ j ih =>
        have := grA_Q1_X ih
        rw [← heq] at this
        rwa [pow_succ', mul_assoc]
    have := (grA_mem_grV (hY (hpow (k + 1)))).1
    rw [grA_natDegree_X_pow_mul hy0] at this
    omega
  have := Submodule.finrank_lt_finrank_of_lt hlt
  omega

/-- The span `t^d P_m` and its `Q₁`. -/
theorem grA_mono_mem {d m i : ℕ} (hi : i ≤ m) (a : K) :
    a • (X : K[X]) ^ (d + i) ∈
      (Polynomial.degreeLE K (m : WithBot ℕ)).map (LinearMap.mulLeft K ((X : K[X]) ^ d)) := by
  refine ⟨a • X ^ i, ?_, ?_⟩
  · refine Submodule.smul_mem _ a ?_
    rw [mem_degreeLE]
    exact (degree_X_pow_le i).trans (by exact_mod_cast hi)
  · rw [LinearMap.mulLeft_apply, pow_add, mul_smul_comm]

theorem grA_mono_elems {d m : ℕ} {w : K[X]}
    (hw : w ∈ (Polynomial.degreeLE K (m : WithBot ℕ)).map (LinearMap.mulLeft K ((X : K[X]) ^ d))) :
    w = ∑ i ∈ Finset.range (m + 1), ((w.coeff (d + i)) • (X : K[X]) ^ (d + i)) := by
  obtain ⟨r, hr, rfl⟩ := hw
  have hr' : r ∈ Polynomial.degreeLE K (m : WithBot ℕ) := hr
  rw [mem_degreeLE] at hr'
  have hrdeg : r.natDegree < m + 1 := by
    have := natDegree_le_iff_degree_le.2 hr'; omega
  rw [LinearMap.mulLeft_apply]
  conv_lhs => rw [r.as_sum_range' (m + 1) hrdeg, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [coeff_X_pow_mul', if_pos (by omega), show d + i - d = i by omega, ← C_mul_X_pow_eq_monomial,
    smul_eq_C_mul, pow_add]
  ring

theorem grA_mono_span (d m : ℕ) :
    (Polynomial.degreeLE K (m : WithBot ℕ)).map (LinearMap.mulLeft K ((X : K[X]) ^ d)) =
      Submodule.span K ((fun i => (X : K[X]) ^ (d + i)) '' {i | i ≤ m}) := by
  apply le_antisymm
  · intro w hw
    rw [grA_mono_elems hw]
    refine Submodule.sum_mem _ fun i hi => Submodule.smul_mem _ _ (Submodule.subset_span ⟨i, ?_, rfl⟩)
    simp only [Finset.mem_range] at hi
    show i ≤ m
    omega
  · rw [Submodule.span_le]
    rintro _ ⟨i, hi, rfl⟩
    have := grA_mono_mem (K := K) (d := d) hi 1
    rwa [one_smul] at this

theorem grA_Q1_mono [CharZero K] (d m : ℕ) :
    grQ1 ((Polynomial.degreeLE K (m : WithBot ℕ)).map (LinearMap.mulLeft K ((X : K[X]) ^ d))) ≤
      (Polynomial.degreeLE K ((m + 1 : ℕ) : WithBot ℕ)).map (LinearMap.mulLeft K ((X : K[X]) ^ d)) := by
  rw [grQ1, grA_mono_span d m, Submodule.map_span, Submodule.map_span]
  refine sup_le (sup_le ?_ ?_) ?_ <;> rw [Submodule.span_le]
  · rintro _ ⟨i, hi, rfl⟩
    have := grA_mono_mem (K := K) (d := d) (m := m + 1) (show i ≤ m + 1 by simp at hi; omega) 1
    rwa [one_smul] at this
  · rintro _ ⟨_, ⟨i, hi, rfl⟩, rfl⟩
    have := grA_mono_mem (K := K) (d := d) (m := m + 1) (show i + 1 ≤ m + 1 by simp at hi; omega) 1
    rw [one_smul] at this
    show X * X ^ (d + i) ∈ _
    rwa [← pow_succ', show d + i + 1 = d + (i + 1) by omega]
  · rintro _ ⟨_, ⟨i, hi, rfl⟩, rfl⟩
    have := grA_mono_mem (K := K) (d := d) (m := m + 1) (show i + 1 ≤ m + 1 by simp at hi; omega)
      (((d + i : ℕ) : K) + 1)⁻¹
    show RK.polyJ (X ^ (d + i)) ∈ _
    rwa [RK.polyJ_X_pow, ← smul_eq_C_mul, show d + i + 1 = d + (i + 1) by omega]

theorem grA_mono_finrank (d m : ℕ) :
    finrank K ((Polynomial.degreeLE K (m : WithBot ℕ)).map (LinearMap.mulLeft K ((X : K[X]) ^ d))) =
      m + 1 := by
  have hinj : Function.Injective (LinearMap.mulLeft K ((X : K[X]) ^ d)) := by
    intro a b h
    simp only [LinearMap.mulLeft_apply] at h
    exact mul_left_cancel₀ (pow_ne_zero _ X_ne_zero) h
  rw [← (Submodule.equivMapOfInjective _ hinj _).finrank_eq, grA_finrank_degreeLE]

/-- On `t^d P_m` (`d ≥ 0`), `Φ_c'` with `c' ≠ 0` contains only functionals that vanish there. -/
theorem grA_sigma_mono [CharZero K] {d m : ℕ} {c' : K} (hc' : c' ≠ 0) {g : K[X] →ₗ[K] K}
    (hg : g ∈ grPhi ((Polynomial.degreeLE K (m : WithBot ℕ)).map
      (LinearMap.mulLeft K ((X : K[X]) ^ d))) c') :
    ∀ w ∈ (Polynomial.degreeLE K (m : WithBot ℕ)).map (LinearMap.mulLeft K ((X : K[X]) ^ d)),
      g w = 0 := by
  have hb : ∀ i ≤ m, g ((X : K[X]) ^ (d + i)) = 0 := by
    intro i hi
    have hmem := grA_mono_mem (K := K) (d := d) hi 1
    rw [one_smul] at hmem
    have h1 := (hg _ hmem).1
    have h2 := (hg _ hmem).2
    rw [RK.polyJ_X_pow, ← smul_eq_C_mul, map_smul, smul_eq_mul] at h1
    have h1' : g (X ^ (d + i + 1)) = 0 :=
      (mul_eq_zero.1 h1).resolve_left (inv_ne_zero (Nat.cast_add_one_ne_zero (d + i)))
    rw [sub_mul, map_sub, ← pow_succ', h1', zero_sub, ← smul_eq_C_mul, map_smul, smul_eq_mul,
      neg_eq_zero] at h2
    exact (mul_eq_zero.1 h2).resolve_left hc'
  intro w hw
  rw [grA_mono_elems hw, map_sum]
  refine Finset.sum_eq_zero fun i hi => ?_
  rw [map_smul, hb i (by simp at hi; omega), smul_zero]

/-- [G10] Lemma 1 (i): for a regular state with `dim W ≥ 2` and `c ≠ c'`, no `f ∈ Φ_c(W)` that is
not zero on `W` is a multiple of some `f' ∈ Φ_c'(W)` on `W`. -/
theorem grA_L1i [CharZero K] {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k)
    (hdim : 2 ≤ finrank K W) (hreg : finrank K (grQ1 W) = finrank K W + 2) {c c' : K}
    (hcc : c ≠ c') {f f' : K[X] →ₗ[K] K} (hf : f ∈ grPhi W c) (hf' : f' ∈ grPhi W c') {lam : K}
    (hrel : ∀ w ∈ W, f w = lam * f' w) : ∀ w ∈ W, f w = 0 := by
  classical
  by_contra hcon
  push Not at hcon
  obtain ⟨w0, hw0, hfw0⟩ := hcon
  set x := finrank K W with hx
  haveI hWfd := grA_W_fd hW
  haveI : FiniteDimensional K (Polynomial.degreeLE K ((k + 1 : ℕ) : WithBot ℕ)) := grA_degreeLE_fd (k + 1)
  haveI hQfd : FiniteDimensional K (grQ1 W) := Submodule.finiteDimensional_of_le (grA_Q1_le hW)
  set h : K[X] →ₗ[K] K := f - lam • f' with hh
  have hh_apply : ∀ q, h q = f q - lam * f' q := fun q => by simp [hh]
  -- `V = W + JW` lies in `ker h ∩ W1`, which is a proper subspace of `W1`
  set V : Submodule K K[X] := W ⊔ W.map RK.polyJ with hV
  set Kh : Submodule K K[X] := LinearMap.ker h ⊓ grQ1 W with hKh
  haveI hKfd : FiniteDimensional K Kh := Submodule.finiteDimensional_of_le inf_le_right
  have hVK : V ≤ Kh := by
    refine sup_le (fun q (hq : q ∈ W) => ⟨?_, grA_Q1_left hq⟩)
      (Submodule.map_le_iff_le_comap.2 fun q (hq : q ∈ W) => ⟨?_, grA_Q1_J hq⟩)
    · show h q = 0
      rw [hh_apply, hrel q hq, sub_self]
    · show h (RK.polyJ q) = 0
      rw [hh_apply, (hf q hq).1, (hf' q hq).1, mul_zero, sub_zero]
  have hKlt : Kh < grQ1 W := by
    refine lt_of_le_of_ne inf_le_right fun heq => ?_
    have hmem : X * w0 ∈ Kh := by rw [heq]; exact grA_Q1_X hw0
    have h0 : h (X * w0) = 0 := hmem.1
    rw [hh_apply, grA_phi_X hf hw0, grA_phi_X hf' hw0, hrel w0 hw0] at h0
    have : (c - c') * (lam * f' w0) = 0 := by linear_combination h0
    rcases mul_eq_zero.1 this with h1 | h1
    · exact hcc (sub_eq_zero.1 h1)
    · exact hfw0 (by rw [hrel w0 hw0, h1])
  have hKdim : finrank K Kh ≤ x + 1 := by
    have := Submodule.finrank_lt_finrank_of_lt hKlt
    omega
  have hVdim : finrank K V ≤ x + 1 := (Submodule.finrank_mono hVK).trans hKdim
  -- the Krylov element `p`
  have hchain := grA_chain_dim hW hVdim (x - 1)
  have hne : grA_chain W (x - 1) ≠ ⊥ := by
    intro hb
    rw [hb, finrank_bot] at hchain
    omega
  obtain ⟨p, hp, hp0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hne
  have hiter := grA_chain_iter W (x - 1) p hp
  -- `W = span {J^j p : j < x}` and `V = span {J^j p : j ≤ x}`
  have hSpW : grA_Sp p x ≤ W := by
    rw [grA_Sp, Submodule.span_le]
    rintro _ ⟨j, hj, rfl⟩
    exact hiter j (by simp only [Set.mem_setOf_eq] at hj; omega)
  have hWeq : grA_Sp p x = W :=
    Submodule.eq_of_le_of_finrank_le hSpW (grA_Sp_finrank hp0 x)
  have hVSp : V ≤ grA_Sp p (x + 1) := by
    refine sup_le ?_ ?_
    · rw [← hWeq, grA_Sp_succ]; exact le_sup_left
    · rw [← hWeq, grA_Sp, Submodule.map_span, Submodule.span_le]
      rintro _ ⟨_, ⟨j, hj, rfl⟩, rfl⟩
      simp only [Set.mem_setOf_eq] at hj
      refine Submodule.subset_span ⟨j + 1, by simp only [Set.mem_setOf_eq]; omega, ?_⟩
      show RK.polyJ^[j + 1] p = RK.polyJ (RK.polyJ^[j] p)
      exact Function.iterate_succ_apply' _ j p
  have hSpV : grA_Sp p (x + 1) ≤ V := by
    rw [grA_Sp_succ]
    refine sup_le (by rw [hWeq]; exact le_sup_left) ?_
    rw [Submodule.span_singleton_le_iff_mem]
    refine Submodule.mem_sup_right ⟨RK.polyJ^[x - 1] p, hiter (x - 1) le_rfl, ?_⟩
    rw [← Function.iterate_succ_apply' RK.polyJ (x - 1) p]
    congr 1
    omega
  haveI := grA_Sp_fd p (x + 1)
  have hVeq : V = Kh := by
    refine Submodule.eq_of_le_of_finrank_le hVK ?_
    have h1 := grA_Sp_finrank hp0 (x + 1)
    have h2 : finrank K (grA_Sp p (x + 1)) ≤ finrank K V := by
      haveI : FiniteDimensional K V := Submodule.finiteDimensional_of_le hVK
      exact Submodule.finrank_mono hSpV
    omega
  -- `t J p ∈ V`
  have hJp : RK.polyJ p ∈ W := by
    have := hiter 1 (by omega)
    simpa using this
  have hpW : p ∈ W := by simpa using hiter 0 (by omega)
  have htJ : X * RK.polyJ p ∈ V := by
    rw [hVeq]
    refine ⟨?_, grA_Q1_X hJp⟩
    show h (X * RK.polyJ p) = 0
    rw [hh_apply, grA_phi_X hf hJp, grA_phi_X hf' hJp, (hf p hpW).1, (hf' p hpW).1]
    ring
  -- degree reduction: `t J p ∈ span {p, J p, J² p}`
  have hdeg : X * RK.polyJ p ∈ Polynomial.degreeLT K (p.natDegree + 3) := by
    rw [mem_degreeLT]
    refine (degree_le_natDegree).trans_lt ?_
    have h1 : (X * RK.polyJ p).natDegree ≤ 1 + (p.natDegree + 1) :=
      natDegree_mul_le.trans (add_le_add natDegree_X_le (grA_natDegree_polyJ_le p))
    exact_mod_cast (by omega : (X * RK.polyJ p).natDegree < p.natDegree + 3)
  have h3 := grA_Sp_reduce hp0 (x + 1) (by omega) _ (hVSp htJ) hdeg
  obtain ⟨b₀, b₁, b₂, hb⟩ := grA_Sp_three p _ h3
  -- low coefficients give `b₀ = b₁ = 0`
  set o := p.natTrailingDegree with ho
  have hpo : p.coeff o ≠ 0 := by
    rw [ho, ← trailingCoeff]; exact trailingCoeff_nonzero_iff_nonzero.2 hp0
  have hlow : ∀ i < o, p.coeff i = 0 := fun i hi => coeff_eq_zero_of_lt_natTrailingDegree hi
  have hlow1 := grA_iter_low hlow 1
  have hlow2 := grA_iter_low hlow 2
  simp only [Function.iterate_one, Function.iterate_succ, Function.comp_apply,
    Function.iterate_zero, id] at hlow1 hlow2
  have hJo1 : (RK.polyJ p).coeff (o + 1) = ((o : K) + 1)⁻¹ * p.coeff o := grA_coeff_polyJ_succ p o
  have hXlow : ∀ i < o + 2, (X * RK.polyJ p).coeff i = 0 := by
    intro i hi
    rcases i with _ | i
    · simp
    · rw [coeff_X_mul]; exact hlow1 i (by omega)
  have e0 := congrArg (fun q : K[X] => q.coeff o) hb
  have e1 := congrArg (fun q : K[X] => q.coeff (o + 1)) hb
  simp only [coeff_add, Polynomial.smul_eq_C_mul, coeff_C_mul] at e0 e1
  rw [hXlow o (by omega), hlow1 o (by omega), hlow2 o (by omega)] at e0
  rw [hXlow (o + 1) (by omega), hlow2 (o + 1) (by omega), hJo1] at e1
  have hb0 : b₀ = 0 := by
    have : b₀ * p.coeff o = 0 := by linear_combination -e0
    exact (mul_eq_zero.1 this).resolve_right hpo
  subst hb0
  have hinv : ((o : K) + 1)⁻¹ ≠ 0 := inv_ne_zero (Nat.cast_add_one_ne_zero o)
  have hb1 : b₁ = 0 := by
    have : b₁ * (((o : K) + 1)⁻¹ * p.coeff o) = 0 := by linear_combination -e1
    exact (mul_eq_zero.1 this).resolve_right (mul_ne_zero hinv hpo)
  subst hb1
  -- `t q = b₂ J q` for `q = J p` forces `p` to be a monomial
  have hrec : ∀ i, (RK.polyJ p).coeff i * (1 - b₂ * ((i : K) + 1)⁻¹) = 0 := by
    intro i
    have e := congrArg (fun q : K[X] => q.coeff (i + 1)) hb
    simp only [coeff_add, Polynomial.smul_eq_C_mul, coeff_C_mul, zero_mul, zero_add, coeff_X_mul,
      grA_coeff_polyJ_succ, map_zero] at e
    linear_combination e
  have hsupp : ∀ i, p.coeff i ≠ 0 → (i : K) + 2 = b₂ := by
    intro i hi
    have h1 := hrec (i + 1)
    rw [grA_coeff_polyJ_succ] at h1
    have h2 : ((i : K) + 1)⁻¹ * p.coeff i ≠ 0 :=
      mul_ne_zero (inv_ne_zero (Nat.cast_add_one_ne_zero i)) hi
    have h3 := (mul_eq_zero.1 h1).resolve_left h2
    have h4 : ((↑(i + 1) : K) + 1) ≠ 0 := Nat.cast_add_one_ne_zero (i + 1)
    have h5 : b₂ * ((↑(i + 1) : K) + 1)⁻¹ = 1 := by linear_combination -h3
    have h6 : b₂ = (↑(i + 1) : K) + 1 := by
      calc b₂ = b₂ * ((↑(i + 1) : K) + 1)⁻¹ * ((↑(i + 1) : K) + 1) :=
            (inv_mul_cancel_right₀ h4 b₂).symm
        _ = (↑(i + 1) : K) + 1 := by rw [h5, one_mul]
    rw [h6]
    push_cast
    ring
  have hmono : p = monomial o (p.coeff o) := by
    refine Polynomial.ext fun i => ?_
    by_cases hio : o = i
    · subst hio; rw [coeff_monomial_same]
    · rw [coeff_monomial_of_ne _ (Ne.symm hio)]
      by_contra hpi
      have h7 := (hsupp i hpi).trans (hsupp o hpo).symm
      have h8 : (i : K) = o := by linear_combination h7
      exact hio (Nat.cast_injective h8).symm
  -- then `Q₁(W)` lies in the span of `t^o, …, t^(o+x)`
  set M : Submodule K K[X] :=
    Submodule.span K ((Finset.range (x + 1)).image (fun j => (X : K[X]) ^ (o + j)) : Set K[X])
  have hmonoM : ∀ j ≤ x, ∀ a : K, monomial (o + j) a ∈ M := by
    intro j hj a
    rw [← C_mul_X_pow_eq_monomial, ← smul_eq_C_mul]
    exact Submodule.smul_mem _ a (Submodule.subset_span (by simp; exact ⟨j, by omega, rfl⟩))
  have hgM : ∀ j ≤ x, RK.polyJ^[j] p ∈ M := by
    intro j hj
    obtain ⟨a', ha'⟩ := grA_iter_monomial o (p.coeff o) j
    rw [hmono, ha']
    exact hmonoM j hj a'
  have hQM : grQ1 W ≤ M := by
    rw [← hWeq]
    refine sup_le (sup_le ?_ ?_) ?_
    · rw [grA_Sp, Submodule.span_le]
      rintro _ ⟨j, hj, rfl⟩
      simp only [Set.mem_setOf_eq] at hj
      exact hgM j (by omega)
    · rw [grA_Sp, Submodule.map_span, Submodule.span_le]
      rintro _ ⟨_, ⟨j, hj, rfl⟩, rfl⟩
      simp only [Set.mem_setOf_eq] at hj
      obtain ⟨a', ha'⟩ := grA_iter_monomial o (p.coeff o) j
      show X * RK.polyJ^[j] p ∈ M
      rw [hmono, ha', X_mul_monomial, show o + j + 1 = o + (j + 1) by omega]
      exact hmonoM (j + 1) (by omega) a'
    · rw [grA_Sp, Submodule.map_span, Submodule.span_le]
      rintro _ ⟨_, ⟨j, hj, rfl⟩, rfl⟩
      simp only [Set.mem_setOf_eq] at hj
      show RK.polyJ (RK.polyJ^[j] p) ∈ M
      rw [← Function.iterate_succ_apply' RK.polyJ j p]
      exact hgM (j + 1) (by omega)
  haveI : FiniteDimensional K M := FiniteDimensional.span_of_finite K (Finset.finite_toSet _)
  have hMdim : finrank K M ≤ x + 1 :=
    (finrank_span_finset_le_card _).trans (Finset.card_image_le.trans (by simp))
  have := Submodule.finrank_mono hQM
  omega

/-- [G10] Lemma 1 (ii): for a regular state with `dim W ≥ 2`, `Σ(W)` has at most two elements. -/
theorem gr_L1_two [CharZero K] {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k)
    (hdim : 2 ≤ finrank K W) (hreg : finrank K (grQ1 W) = finrank K W + 2)
    {c₁ c₂ c₃ : K} (h₁ : c₁ ∈ grSigma W) (h₂ : c₂ ∈ grSigma W) (h₃ : c₃ ∈ grSigma W) :
    c₁ = c₂ ∨ c₁ = c₃ ∨ c₂ = c₃ := by
  classical
  by_contra hcon
  push Not at hcon
  obtain ⟨h12, h13, h23⟩ := hcon
  obtain ⟨f₁, hf₁, w₁, hw₁, hfw₁⟩ := h₁
  obtain ⟨f₂, hf₂, w₂, hw₂, hfw₂⟩ := h₂
  obtain ⟨f₃, hf₃, w₃, hw₃, hfw₃⟩ := h₃
  haveI hWfd := grA_W_fd hW
  haveI : FiniteDimensional K (Polynomial.degreeLE K ((k + 1 : ℕ) : WithBot ℕ)) :=
    grA_degreeLE_fd (k + 1)
  haveI hQfd : FiniteDimensional K (grQ1 W) := Submodule.finiteDimensional_of_le (grA_Q1_le hW)
  set W1 := grQ1 W with hW1
  set S : Submodule K W1 := (W.map RK.polyJ).comap W1.subtype with hS
  have hJW1 : W.map RK.polyJ ≤ W1 := Submodule.map_le_iff_le_comap.2 fun q hq => grA_Q1_J hq
  have hSdim : finrank K S = finrank K W := by
    rw [(Submodule.comapSubtypeEquivOfLe hJW1).finrank_eq,
      ← (Submodule.equivMapOfInjective RK.polyJ grA_polyJ_injective W).finrank_eq]
  have hQdim : finrank K (W1 ⧸ S) = 2 := by
    have := Submodule.finrank_quotient_add_finrank S
    omega
  have hker : ∀ {f : K[X] →ₗ[K] K} {c : K}, f ∈ grPhi W c → S ≤ LinearMap.ker (f ∘ₗ W1.subtype) := by
    intro f c hf y hy
    obtain ⟨w, hw, hwy⟩ := hy
    rw [LinearMap.mem_ker, LinearMap.comp_apply, ← hwy]
    exact (hf w hw).1
  set F₁ := S.liftQ (f₁ ∘ₗ W1.subtype) (hker hf₁)
  set F₂ := S.liftQ (f₂ ∘ₗ W1.subtype) (hker hf₂)
  set F₃ := S.liftQ (f₃ ∘ₗ W1.subtype) (hker hf₃)
  let L : (Fin 3 → K) →ₗ[K] Module.Dual K (W1 ⧸ S) :=
    (LinearMap.proj 0).smulRight F₁ + (LinearMap.proj 1).smulRight F₂ +
      (LinearMap.proj 2).smulRight F₃
  have hLker : LinearMap.ker L ≠ ⊥ := by
    apply LinearMap.ker_ne_bot_of_finrank_lt
    rw [Subspace.dual_finrank_eq, hQdim, Module.finrank_fin_fun]
    norm_num
  obtain ⟨a, ha, ha0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hLker
  have key : ∀ q ∈ W1, a 0 * f₁ q + a 1 * f₂ q + a 2 * f₃ q = 0 := by
    intro q hq
    have := congrArg (fun φ : Module.Dual K (W1 ⧸ S) => φ (S.mkQ ⟨q, hq⟩)) (LinearMap.mem_ker.1 ha)
    simpa [L, F₁, F₂, F₃, mul_comm] using this
  have key2 : ∀ w ∈ W, a 0 * (c₁ - c₃) * f₁ w + a 1 * (c₂ - c₃) * f₂ w = 0 := by
    intro w hw
    have e1 := key (X * w) (grA_Q1_X hw)
    have e2 := key w (grA_Q1_left hw)
    rw [grA_phi_X hf₁ hw, grA_phi_X hf₂ hw, grA_phi_X hf₃ hw] at e1
    linear_combination e1 - c₃ * e2
  by_cases ha1 : a 1 = 0
  · by_cases ha0' : a 0 = 0
    · have ha2 : a 2 ≠ 0 := by
        intro ha2
        apply ha0
        funext i
        fin_cases i <;> simp [ha0', ha1, ha2]
      have := key w₃ (grA_Q1_left hw₃)
      rw [ha0', ha1, zero_mul, zero_mul, zero_add, zero_add] at this
      exact hfw₃ ((mul_eq_zero.1 this).resolve_left ha2)
    · have := key2 w₁ hw₁
      rw [ha1, zero_mul, zero_mul, add_zero] at this
      exact hfw₁ ((mul_eq_zero.1 this).resolve_left
        (mul_ne_zero ha0' (sub_ne_zero.2 h13)))
  · have hd : a 1 * (c₂ - c₃) ≠ 0 := mul_ne_zero ha1 (sub_ne_zero.2 h23)
    have hrel : ∀ w ∈ W, f₂ w = (-(a 0 * (c₁ - c₃)) / (a 1 * (c₂ - c₃))) * f₁ w := by
      intro w hw
      have := key2 w hw
      field_simp
      linear_combination this
    exact hfw₂ (grA_L1i hW hdim hreg (Ne.symm h12) hf₂ hf₁ hrel w₂ hw₂)

/-- [G10] Lemma 1 (ii): `0 ∈ Σ(W)` for `W ≠ 0` in `V_k`. -/
theorem gr_L1_zero [CharZero K] {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k) (hne : W ≠ ⊥) :
    (0 : K) ∈ grSigma W := by
  classical
  have hex : ∃ o, ∃ w ∈ W, w.coeff o ≠ 0 := by
    obtain ⟨w, hw, hw0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hne
    by_contra hall
    push Not at hall
    exact hw0 (Polynomial.ext fun i => by simpa using hall i w hw)
  set o := Nat.find hex with ho
  obtain ⟨w0, hw0, hw0o⟩ := Nat.find_spec hex
  have hlow : ∀ w ∈ W, ∀ i < o, w.coeff i = 0 := by
    intro w hw i hi
    by_contra h
    exact Nat.find_min hex hi ⟨w, hw, h⟩
  refine ⟨Polynomial.lcoeff K o, fun w hw => ?_, w0, hw0, by simpa using hw0o⟩
  have := grA_coeff_shift hlow hw
  simp only [lcoeff_apply, map_zero, sub_zero]
  exact this

/-- (Q4), [S2] Lemma 2: `W ≠ 0` in `V_k` with `dim Q₁(W) = dim W + 1` is `t^d P_m`, `d ≥ 1`. -/
theorem gr_monomial_block [CharZero K] {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k) (hne : W ≠ ⊥)
    (h1 : finrank K (grQ1 W) = finrank K W + 1) :
    ∃ d m : ℕ, 1 ≤ d ∧ W = (Polynomial.degreeLE K m).map (LinearMap.mulLeft K ((X : K[X]) ^ d)) := by
  classical
  set x := finrank K W with hx
  haveI hWfd := grA_W_fd hW
  haveI : FiniteDimensional K (Polynomial.degreeLE K ((k + 1 : ℕ) : WithBot ℕ)) :=
    grA_degreeLE_fd (k + 1)
  haveI hQfd : FiniteDimensional K (grQ1 W) := Submodule.finiteDimensional_of_le (grA_Q1_le hW)
  have hx1 : 1 ≤ x := by
    rcases Nat.eq_zero_or_pos x with h | h
    · exact absurd (Submodule.finrank_eq_zero.1 h) hne
    · exact h
  set T := LinearMap.mulLeft K (X : K[X]) with hTdef
  have hXW : W ⊔ W.map T ≤ grQ1 W :=
    sup_le (fun q hq => grA_Q1_left hq)
      (Submodule.map_le_iff_le_comap.2 fun q (hq : q ∈ W) => grA_Q1_X hq)
  haveI : FiniteDimensional K ↥(W ⊔ W.map T) := Submodule.finiteDimensional_of_le hXW
  have hVdim : finrank K ↥(W ⊔ W.map T) ≤ x + 1 := (Submodule.finrank_mono hXW).trans h1.le
  have hchain := grA_xchain_dim hW hVdim (x - 1)
  have hne' : grA_xchain W (x - 1) ≠ ⊥ := by
    intro hb
    rw [hb, finrank_bot] at hchain
    omega
  obtain ⟨u, hu, hu0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hne'
  have hiter := grA_xchain_iter W (x - 1) u hu
  have hinj : Function.Injective (LinearMap.mulLeft K u) := by
    intro a b h
    simp only [LinearMap.mulLeft_apply] at h
    exact mul_left_cancel₀ hu0 h
  have hfinmap : ∀ n, finrank K ((Polynomial.degreeLT K n).map (LinearMap.mulLeft K u)) = n := by
    intro n
    rw [← (Submodule.equivMapOfInjective _ hinj _).finrank_eq, grA_finrank_degreeLT]
  have hWeq : (Polynomial.degreeLT K x).map (LinearMap.mulLeft K u) = W :=
    Submodule.eq_of_le_of_finrank_le (grA_map_le fun j hj => hiter j (by omega))
      (by rw [hfinmap])
  -- `Q₁(W) = u P_(<x+1)`
  have hQ : (Polynomial.degreeLT K (x + 1)).map (LinearMap.mulLeft K u) = grQ1 W := by
    refine Submodule.eq_of_le_of_finrank_le ?_ (by rw [hfinmap, h1])
    refine grA_map_le fun j hj => ?_
    rcases Nat.lt_succ_iff_lt_or_eq.1 hj with hj | rfl
    · exact grA_Q1_left (hiter j (by omega))
    · have := grA_Q1_X (hiter (x - 1) le_rfl)
      rwa [← mul_assoc, ← pow_succ', show x - 1 + 1 = x by omega] at this
  -- `J (t^(x-1) u) = u * t'` with `t'` of degree `≤ x`
  set m := x - 1 with hm
  have hJmem := grA_Q1_J (hiter m le_rfl)
  rw [← hQ] at hJmem
  obtain ⟨t', ht', hJt⟩ := hJmem
  rw [LinearMap.mulLeft_apply] at hJt
  -- orders
  set a := u.natTrailingDegree with ha
  have hua : u.coeff a ≠ 0 := by
    rw [ha, ← trailingCoeff]; exact trailingCoeff_nonzero_iff_nonzero.2 hu0
  have hulow : ∀ i < a, u.coeff i = 0 := fun i hi => coeff_eq_zero_of_lt_natTrailingDegree hi
  have hXmu : ∀ i < a + m, ((X : K[X]) ^ m * u).coeff i = 0 := by
    intro i hi
    rw [coeff_X_pow_mul']
    split_ifs with h
    · exact hulow _ (by omega)
    · rfl
  have hJlow := grA_iter_low hXmu 1
  simp only [Function.iterate_one] at hJlow
  have ht'0 : t' ≠ 0 := by
    rintro rfl
    rw [mul_zero] at hJt
    exact (mul_ne_zero (pow_ne_zero _ X_ne_zero) hu0)
      (grA_polyJ_injective (hJt.symm.trans (map_zero _).symm))
  have htr : m + 1 ≤ t'.natTrailingDegree := by
    have h2 : a + m + 1 ≤ (u * t').natTrailingDegree :=
      le_natTrailingDegree (mul_ne_zero hu0 ht'0) fun i hi => by rw [hJt]; exact hJlow i hi
    rw [natTrailingDegree_mul hu0 ht'0] at h2
    omega
  have htdeg : t'.natDegree ≤ m + 1 := by
    have ht'' : t' ∈ Polynomial.degreeLT K (x + 1) := ht'
    rw [mem_degreeLT] at ht''
    have := (natDegree_lt_iff_degree_lt ht'0).2 ht''
    omega
  set b := t'.coeff (m + 1) with hb
  have htmono : t' = monomial (m + 1) b := by
    refine Polynomial.ext fun i => ?_
    by_cases hi : i = m + 1
    · subst hi; rw [coeff_monomial_same]
    · rw [coeff_monomial_of_ne _ hi]
      rcases Nat.lt_or_gt_of_ne hi with hi | hi
      · exact coeff_eq_zero_of_lt_natTrailingDegree (by omega)
      · exact coeff_eq_zero_of_natDegree_lt (by omega)
  -- coefficient comparison: `u_i ((m+i+1)⁻¹ - b) = 0`
  have hcoef : ∀ i, u.coeff i * (((↑(i + m) : K) + 1)⁻¹ - b) = 0 := by
    intro i
    have e := congrArg (fun q : K[X] => q.coeff (i + m + 1)) hJt
    rw [grA_coeff_polyJ_succ, coeff_X_pow_mul, htmono,
      show i + m + 1 = i + (m + 1) by omega, coeff_mul_monomial] at e
    linear_combination -e
  have hsupp : ∀ i, u.coeff i ≠ 0 → b = ((↑(i + m) : K) + 1)⁻¹ := by
    intro i hi
    have := (mul_eq_zero.1 (hcoef i)).resolve_left hi
    linear_combination -this
  have humono : u = monomial a (u.coeff a) := by
    refine Polynomial.ext fun i => ?_
    by_cases hio : a = i
    · subst hio; rw [coeff_monomial_same]
    · rw [coeff_monomial_of_ne _ (Ne.symm hio)]
      by_contra hui
      have h7 := (hsupp i hui).symm.trans (hsupp a hua)
      have h8 : ((↑(i + m) : K) + 1) = ((↑(a + m) : K) + 1) := inv_injective h7
      have h9 : (i + m : ℕ) = a + m := by exact_mod_cast (add_right_cancel h8)
      exact hio (by omega)
  have huW : u ∈ W := by have := hiter 0 (by omega); rwa [pow_zero, one_mul] at this
  have ha1 : 1 ≤ a := by
    rcases Nat.eq_zero_or_pos a with h | h
    · rw [h] at hua; exact absurd (grA_mem_grV (hW huW)).2 hua
    · exact h
  refine ⟨a, m, ha1, ?_⟩
  rw [← hWeq, show x = m + 1 by omega, degreeLT_succ_eq_degreeLE, humono,
    ← C_mul_X_pow_eq_monomial]
  have hc : u.coeff a ≠ 0 := hua
  ext q
  constructor
  · rintro ⟨r, hr, rfl⟩
    refine ⟨C (u.coeff a) * r, ?_, ?_⟩
    · rw [← smul_eq_C_mul]; exact Submodule.smul_mem _ _ hr
    · simp only [LinearMap.mulLeft_apply]; ring
  · rintro ⟨r, hr, rfl⟩
    refine ⟨C (u.coeff a)⁻¹ * r, ?_, ?_⟩
    · rw [← smul_eq_C_mul]; exact Submodule.smul_mem _ _ hr
    · simp only [LinearMap.mulLeft_apply]
      rw [show C (u.coeff a) * X ^ a * (C (u.coeff a)⁻¹ * r) =
        (C (u.coeff a) * C (u.coeff a)⁻¹) * (X ^ a * r) by ring, ← C_mul, mul_inv_cancel₀ hc,
        C_1, one_mul]


theorem grA_J_comm [CharZero K] (c : K) (y : K[X]) :
    RK.polyJ ((X - C c) * y) + RK.polyJ (RK.polyJ y) = (X - C c) * RK.polyJ y := by
  rw [sub_mul, map_sub, RK.polyJ_X_mul, ← smul_eq_C_mul, map_smul, smul_eq_C_mul, sub_mul]
  ring

theorem grA_finrank_sup_singleton {S : Submodule K K[X]} [FiniteDimensional K S] {y : K[X]}
    (hy : y ∉ S) : finrank K ↥(S ⊔ K ∙ y) = finrank K S + 1 := by
  have hy0 : y ≠ 0 := fun h => hy (h ▸ zero_mem S)
  have h := Submodule.finrank_sup_add_finrank_inf_eq S (K ∙ y)
  have hinf : S ⊓ K ∙ y = ⊥ := by
    rw [eq_bot_iff]
    rintro q ⟨hqS, hqy⟩
    obtain ⟨r, rfl⟩ := Submodule.mem_span_singleton.1 hqy
    by_cases hr : r = 0
    · simp [hr]
    · exfalso; apply hy
      have := Submodule.smul_mem S r⁻¹ hqS
      rwa [smul_smul, inv_mul_cancel₀ hr, one_smul] at this
  rw [hinf, finrank_bot, add_zero, finrank_span_singleton hy0] at h
  exact h

theorem grA_mulLeft_injective {q : K[X]} (hq : q ≠ 0) : Function.Injective (LinearMap.mulLeft K q) := by
  intro a b h
  simp only [LinearMap.mulLeft_apply] at h
  exact mul_left_cancel₀ hq h


/-- The algebra of Case 2 of [G10] Lemma 2 (the recurrences (2.2)). -/
theorem grA_case2_alg [CharZero K] {d x : ℕ} (hx : 3 ≤ x) {c c' κ μ ν : K} (hc : c ≠ 0)
    (hc' : c' ≠ 0) (hcc : c ≠ c') {F G : ℕ → K}
    (hA : ∀ i ≤ x, ((d : K) + i + 1) * F (i + 1) - c * ((d : K) + i + 1) * F i = κ * F (i + 1))
    (hB : ∀ i ≤ x, G (i + 1) = ((d : K) + i + 1) * F i)
    (hC : ∀ i ≤ x, ((d : K) + i + 1) * G (i + 1) - c' * ((d : K) + i + 1) * G i =
      μ * ((d : K) + i + 1) * F i + ν * F (i + 1)) :
    (∀ i ≤ x, F i = 0) ∨ (∀ i ≤ x, G i = 0) := by
  classical
  have hN : ∀ i : ℕ, ((d : K) + i + 1) ≠ 0 := fun i => by
    have : ((d + i : ℕ) : K) + 1 ≠ 0 := Nat.cast_add_one_ne_zero _
    push_cast at this; exact this
  by_cases hall : ∀ i ≤ x, F i = 0
  · exact Or.inl hall
  push Not at hall
  have hex : ∃ i, i ≤ x ∧ F i ≠ 0 := hall
  obtain ⟨j, ⟨hjx, hFj⟩, hlow⟩ : ∃ j, (j ≤ x ∧ F j ≠ 0) ∧ ∀ i < j, F i = 0 :=
    ⟨Nat.find hex, Nat.find_spec hex, fun i hi => by
      by_contra h
      exact Nat.find_min hex hi ⟨by have := (Nat.find_spec hex).1; omega, h⟩⟩
  -- nonvanishing propagates upwards
  have hup : ∀ i, j ≤ i → i ≤ x + 1 → F i ≠ 0 := by
    intro i hi1 hi2
    induction i, hi1 using Nat.le_induction with
    | base => exact hFj
    | succ i hi ih =>
      intro h0
      have h := hA i (by omega)
      rw [h0, mul_zero, mul_zero, zero_sub, neg_eq_zero] at h
      exact ih (by omega) ((mul_eq_zero.1 h).resolve_left (mul_ne_zero hc (hN i)))
  -- the quadratic `Q`
  have hQ : ∀ i, i + 1 ≤ x → F (i + 2) ≠ 0 →
      c * ((d : K) + i + 1 + 1) * ((d : K) + i + 1 + 1 - κ) -
        c' * ((d : K) + i + 1 - κ) * ((d : K) + i + 1 + 1 - κ) -
        μ * c * ((d : K) + i + 1 + 1 - κ) - ν * c ^ 2 = 0 := by
    intro i hi hF
    have hA1 := hA i (by omega)
    have hA2 := hA (i + 1) hi
    have hB1 := hB i (by omega)
    have hB2 := hB (i + 1) hi
    have hC1 := hC (i + 1) hi
    push_cast at hA2 hB2 hC1
    have key : F (i + 2) * (c * ((d : K) + i + 1 + 1) * ((d : K) + i + 1 + 1 - κ) -
        c' * ((d : K) + i + 1 - κ) * ((d : K) + i + 1 + 1 - κ) -
        μ * c * ((d : K) + i + 1 + 1 - κ) - ν * c ^ 2) = 0 := by
      linear_combination c ^ 2 * hC1 - c ^ 2 * ((d : K) + i + 1 + 1) * hB2 +
        c ^ 2 * c' * ((d : K) + i + 1 + 1) * hB1 +
        (c * ((d : K) + i + 1 + 1) - c' * ((d : K) + i + 1 - κ) - μ * c) * hA2 -
        c * c' * ((d : K) + i + 1 + 1) * hA1
    exact (mul_eq_zero.1 key).resolve_left hF
  have hsub : c - c' ≠ 0 := sub_ne_zero.2 hcc
  by_cases hj2 : j ≤ 2
  · have e0 := hQ 0 (by omega) (hup 2 (by omega) (by omega))
    have e1 := hQ 1 (by omega) (hup 3 (by omega) (by omega))
    have e2 := hQ 2 (by omega) (hup 4 (by omega) (by omega))
    push_cast at e0 e1 e2
    exact absurd (by linear_combination (e2 - 2 * e1 + e0) / 2 : c - c' = 0) hsub
  · obtain ⟨j', rfl⟩ : ∃ j', j = j' + 1 := ⟨j - 1, by omega⟩
    have hκ : κ = (d : K) + j' + 1 := by
      have h := hA j' (by omega)
      simp only [hlow j' (by omega), mul_zero, sub_zero] at h
      have h2 : ((d : K) + j' + 1 - κ) * F (j' + 1) = 0 := by linear_combination h
      exact (sub_eq_zero.1 ((mul_eq_zero.1 h2).resolve_right hFj)).symm
    obtain ⟨j'', rfl⟩ : ∃ j'', j' = j'' + 1 := ⟨j' - 1, by omega⟩
    have hν : ν = 0 := by
      have h := hQ j'' (by omega) hFj
      rw [hκ] at h
      push_cast at h
      have : ν * c ^ 2 = 0 := by linear_combination -h
      exact (mul_eq_zero.1 this).resolve_right (pow_ne_zero 2 hc)
    by_cases hjx' : j'' + 1 + 1 + 1 ≤ x
    · have e0 := hQ (j'' + 1) (by omega) (hup _ (by omega) (by omega))
      have e1 := hQ (j'' + 2) (by omega) (hup _ (by omega) (by omega))
      rw [hν] at e0 e1
      rw [hκ] at e0 e1
      push_cast at e0 e1
      exact absurd (by linear_combination e1 / 2 - e0 : c - c' = 0) hsub
    · -- `j = x`
      have hjx2 : j'' + 1 + 1 = x := by omega
      right
      have hF0 : ∀ i < x, F i = 0 := fun i hi => hlow i (by omega)
      have hG : ∀ i, 1 ≤ i → i ≤ x → G i = 0 := by
        intro i hi1 hi2
        obtain ⟨i', rfl⟩ : ∃ i', i = i' + 1 := ⟨i - 1, by omega⟩
        rw [hB i' (by omega), hF0 i' (by omega), mul_zero]
      intro i hi
      rcases Nat.eq_zero_or_pos i with rfl | hi0
      · have h := hC 0 (by omega)
        rw [hG 1 le_rfl (by omega), hF0 0 (by omega), hF0 1 (by omega)] at h
        have : c' * ((d : K) + (0 : ℕ) + 1) * G 0 = 0 := by linear_combination -h
        exact (mul_eq_zero.1 this).resolve_left (mul_ne_zero hc' (hN 0))
      · exact hG i hi0 hi

/-- `φ` vanishes on `t^d P_m` if it vanishes on `t^(d+i)`, `i ≤ m`. -/
theorem grA_vanish_Pi {d m : ℕ} {φ : K[X] →ₗ[K] K} (h : ∀ i ≤ m, φ ((X : K[X]) ^ (d + i)) = 0) :
    ∀ w ∈ (Polynomial.degreeLE K (m : WithBot ℕ)).map (LinearMap.mulLeft K ((X : K[X]) ^ d)),
      φ w = 0 := by
  intro w hw
  rw [grA_mono_elems hw, map_sum]
  refine Finset.sum_eq_zero fun i hi => ?_
  rw [map_smul, h i (by simp at hi; omega), smul_zero]

theorem grA_J_Xpow (d i : ℕ) :
    RK.polyJ ((X : K[X]) ^ (d + i)) = ((d : K) + i + 1)⁻¹ • (X : K[X]) ^ (d + (i + 1)) := by
  rw [RK.polyJ_X_pow, ← smul_eq_C_mul, show d + i + 1 = d + (i + 1) by omega]
  push_cast; ring_nf

/-- Case 2 of [G10] Lemma 2 (`W + ⟨y⟩ = t^d P_x`). -/
theorem grA_L2_case2 [CharZero K] {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k)
    (hdim : 3 ≤ finrank K W) (hreg : finrank K (grQ1 W) = finrank K W + 2) {c c' : K} (hc : c ≠ 0)
    (hc' : c' ≠ 0) (hcc : c ≠ c') {f g : K[X] →ₗ[K] K} (hf : f ∈ grPhi W c)
    (hfW : ∃ w ∈ W, f w ≠ 0)
    (hgJ : ∀ w ∈ W, g (RK.polyJ w) = f w) (hgX : ∀ w ∈ W, g ((X - C c') * w) = 0)
    (hgW' : ∃ w ∈ W ⊓ LinearMap.ker f, g w ≠ 0)
    {d : ℕ} (hPi : W ≤ (Polynomial.degreeLE K ((finrank K W : ℕ) : WithBot ℕ)).map
      (LinearMap.mulLeft K ((X : K[X]) ^ d))) : False := by
  classical
  set x := finrank K W with hx
  set Pi := (Polynomial.degreeLE K ((x : ℕ) : WithBot ℕ)).map (LinearMap.mulLeft K ((X : K[X]) ^ d))
    with hPidef
  haveI hWfd := grA_W_fd hW
  haveI : FiniteDimensional K Pi :=
    FiniteDimensional.of_finrank_pos (by rw [grA_mono_finrank]; omega)
  have hPidim : finrank K Pi = x + 1 := grA_mono_finrank d x
  have he : ∀ i ≤ x, (X : K[X]) ^ (d + i) ∈ Pi := by
    intro i hi
    have := grA_mono_mem (K := K) (d := d) hi 1
    rwa [one_smul] at this
  obtain ⟨w₀, hw₀, hfw₀⟩ := hfW
  obtain ⟨w', hw', hgw'⟩ := hgW'
  set ω : K[X] →ₗ[K] K := f ∘ₗ RK.polyJ with hω
  have hωe : ∀ i, ω ((X : K[X]) ^ (d + i)) = ((d : K) + i + 1)⁻¹ * f ((X : K[X]) ^ (d + (i + 1))) := by
    intro i
    show f (RK.polyJ ((X : K[X]) ^ (d + i))) = _
    rw [grA_J_Xpow, map_smul, smul_eq_mul]
  have hfXq : ∀ (a : K) (q : K[X]), f ((X - C a) * q) = f (X * q) - a * f q := by
    intro a q
    rw [sub_mul, map_sub, ← smul_eq_C_mul, map_smul, smul_eq_mul]
  -- `ω ≠ 0` on `Π`
  have hω0 : ∃ y₀ ∈ Pi, ω y₀ ≠ 0 := by
    by_contra hcon
    push Not at hcon
    have hφ : ∀ w ∈ Pi, (f ∘ₗ LinearMap.mulLeft K X) w = 0 := by
      refine grA_vanish_Pi fun i hi => ?_
      have h1 := hcon _ (he i hi)
      rw [hωe] at h1
      simp only [LinearMap.comp_apply, LinearMap.mulLeft_apply]
      rw [← pow_succ', show d + i + 1 = d + (i + 1) by omega]
      exact (mul_eq_zero.1 h1).resolve_left (inv_ne_zero (by
        have : ((d + i : ℕ) : K) + 1 ≠ 0 := Nat.cast_add_one_ne_zero _
        push_cast at this; exact this))
    have h2 := (hf w₀ hw₀).2
    rw [hfXq] at h2
    have h3 : f (X * w₀) = 0 := hφ w₀ (hPi hw₀)
    rw [h3, zero_sub, neg_eq_zero] at h2
    exact hfw₀ ((mul_eq_zero.1 h2).resolve_left hc)
  -- `W = Π ∩ ker ω`
  have hWker : ∀ y ∈ Pi, ω y = 0 → y ∈ W := by
    have hle : W ≤ Pi ⊓ LinearMap.ker ω := fun w hw => ⟨hPi hw, (hf w hw).1⟩
    haveI : FiniteDimensional K ↥(Pi ⊓ LinearMap.ker ω) := Submodule.finiteDimensional_of_le inf_le_left
    have hlt : Pi ⊓ LinearMap.ker ω < Pi := by
      refine lt_of_le_of_ne inf_le_left fun heq => ?_
      obtain ⟨y₀, hy₀, hωy₀⟩ := hω0
      have : y₀ ∈ Pi ⊓ LinearMap.ker ω := by rw [heq]; exact hy₀
      exact hωy₀ this.2
    have h1 := Submodule.finrank_lt_finrank_of_lt hlt
    have heq := Submodule.eq_of_le_of_finrank_le hle (by omega)
    intro y hy hωy
    rw [heq]
    exact ⟨hy, hωy⟩
  obtain ⟨κ, hκ⟩ := grA_mult Pi (f ∘ₗ LinearMap.mulLeft K (X - C c)) ω hω0
    (fun y hy h0 => (hf y (hWker y hy h0)).2)
  obtain ⟨α, hα⟩ := grA_mult Pi (g ∘ₗ RK.polyJ - f) ω hω0
    (fun y hy h0 => by
      simp only [LinearMap.sub_apply, LinearMap.comp_apply]
      rw [hgJ y (hWker y hy h0), sub_self])
  obtain ⟨β, hβ⟩ := grA_mult Pi (g ∘ₗ LinearMap.mulLeft K (X - C c')) ω hω0
    (fun y hy h0 => hgX y (hWker y hy h0))
  simp only [LinearMap.comp_apply, LinearMap.mulLeft_apply, LinearMap.sub_apply] at hκ hα hβ
  set g2 : K[X] →ₗ[K] K := g - α • f with hg2
  have hg2a : ∀ q, g2 q = g q - α * f q := fun q => by simp [hg2]
  set F : ℕ → K := fun i => f ((X : K[X]) ^ (d + i)) with hF
  set G : ℕ → K := fun i => g2 ((X : K[X]) ^ (d + i)) with hG
  have hN : ∀ i : ℕ, ((d : K) + i + 1) ≠ 0 := fun i => by
    have : ((d + i : ℕ) : K) + 1 ≠ 0 := Nat.cast_add_one_ne_zero _
    push_cast at this; exact this
  have hXe : ∀ i, (X : K[X]) * X ^ (d + i) = X ^ (d + (i + 1)) := fun i => by
    rw [← pow_succ']; ring_nf
  have hA : ∀ i ≤ x, ((d : K) + i + 1) * F (i + 1) - c * ((d : K) + i + 1) * F i = κ * F (i + 1) := by
    intro i hi
    have h := hκ _ (he i hi)
    rw [hfXq, hXe, hωe] at h
    have h2 := mul_inv_cancel₀ (hN i)
    simp only [hF]
    linear_combination ((d : K) + i + 1) * h + κ * f ((X : K[X]) ^ (d + (i + 1))) * h2
  have hB : ∀ i ≤ x, G (i + 1) = ((d : K) + i + 1) * F i := by
    intro i hi
    have h := hα _ (he i hi)
    have hJ := grA_J_Xpow (K := K) d i
    have h2 := mul_inv_cancel₀ (hN i)
    simp only [hG, hF, hg2a]
    rw [hJ, map_smul, smul_eq_mul, hωe] at h
    linear_combination ((d : K) + i + 1) * h - g ((X : K[X]) ^ (d + (i + 1))) * h2 +
      α * f ((X : K[X]) ^ (d + (i + 1))) * h2
  have hXq : ∀ (φ : K[X] →ₗ[K] K) (a : K) (q : K[X]), φ ((X - C a) * q) = φ (X * q) - a * φ q := by
    intro φ a q
    rw [sub_mul, map_sub, ← smul_eq_C_mul, map_smul, smul_eq_mul]
  have hC : ∀ i ≤ x, ((d : K) + i + 1) * G (i + 1) - c' * ((d : K) + i + 1) * G i =
      (-(α * (c - c'))) * ((d : K) + i + 1) * F i + (β - α * κ) * F (i + 1) := by
    intro i hi
    have hb := hβ _ (he i hi)
    have hk := hκ _ (he i hi)
    rw [hXq, hXe, hωe] at hb
    rw [hfXq, hXe, hωe] at hk
    have h2 := mul_inv_cancel₀ (hN i)
    simp only [hG, hF, hg2a]
    linear_combination ((d : K) + i + 1) * hb - α * ((d : K) + i + 1) * hk +
      (β - α * κ) * f ((X : K[X]) ^ (d + (i + 1))) * h2
  rcases grA_case2_alg hdim hc hc' hcc hA hB hC with hF0 | hG0
  · exact hfw₀ (grA_vanish_Pi (φ := f) (fun i hi => hF0 i hi) w₀ (hPi hw₀))
  · have h1 := grA_vanish_Pi (φ := g2) (fun i hi => hG0 i hi) w' (hPi hw'.1)
    rw [hg2a, LinearMap.mem_ker.1 hw'.2, mul_zero, sub_zero] at h1
    exact hgw' h1

/-- [G10] Lemma 2, by induction on `k + 1 - dim W`. -/
theorem grA_L2_core [CharZero K] (k : ℕ) : ∀ n : ℕ, ∀ W : Submodule K K[X], k + 1 - finrank K W = n →
    W ≤ grV k → 3 ≤ finrank K W → finrank K (grQ1 W) = finrank K W + 2 →
    ∀ c : K, c ≠ 0 → ∀ f ∈ grPhi W c, (∃ w ∈ W, f w ≠ 0) →
    ∀ c' ∈ grSigma (W ⊓ LinearMap.ker f), c' = 0 ∨ c' = c := by
  intro n
  induction n using Nat.strong_induction_on with
  | _ n ih =>
  intro W hn hW hdim hreg c hc f hf hfW c' hc'
  classical
  by_contra hcon
  push Not at hcon
  obtain ⟨hc'0, hc'c⟩ := hcon
  have hcc : c ≠ c' := Ne.symm hc'c
  obtain ⟨g0, hg0, w', hw', hgw'⟩ := hc'
  set x := finrank K W with hx
  haveI hWfd := grA_W_fd hW
  haveI : FiniteDimensional K (Polynomial.degreeLE K ((k + 1 : ℕ) : WithBot ℕ)) :=
    grA_degreeLE_fd (k + 1)
  haveI hQfd : FiniteDimensional K (grQ1 W) := Submodule.finiteDimensional_of_le (grA_Q1_le hW)
  obtain ⟨w₀, hw₀, hfw₀⟩ := hfW
  have hfX : ∀ w ∈ W, f ((X - C c') * w) = (c - c') * f w := by
    intro w hw
    rw [sub_mul, map_sub, grA_phi_X hf hw, ← smul_eq_C_mul, map_smul, smul_eq_mul]
    ring
  -- `g0 ∘ J` and `g0 ∘ (t - c')` are multiples of `f` on `W`
  obtain ⟨lam, hlam⟩ := grA_mult W (g0 ∘ₗ RK.polyJ) f ⟨w₀, hw₀, hfw₀⟩
    (fun y hy hfy => (hg0 y ⟨hy, LinearMap.mem_ker.2 hfy⟩).1)
  obtain ⟨mu, hmu⟩ := grA_mult W (g0 ∘ₗ LinearMap.mulLeft K (X - C c')) f ⟨w₀, hw₀, hfw₀⟩
    (fun y hy hfy => (hg0 y ⟨hy, LinearMap.mem_ker.2 hfy⟩).2)
  simp only [LinearMap.comp_apply, LinearMap.mulLeft_apply] at hlam hmu
  set κ := mu / (c - c') with hκ
  have hsub : c - c' ≠ 0 := sub_ne_zero.2 hcc
  set h0 : K[X] →ₗ[K] K := g0 - κ • f with hh0
  have hh0J : ∀ w ∈ W, h0 (RK.polyJ w) = lam * f w := by
    intro w hw
    simp only [hh0, LinearMap.sub_apply, LinearMap.smul_apply, smul_eq_mul, hlam w hw, (hf w hw).1,
      mul_zero, sub_zero]
  have hh0X : ∀ w ∈ W, h0 ((X - C c') * w) = 0 := by
    intro w hw
    simp only [hh0, LinearMap.sub_apply, LinearMap.smul_apply, smul_eq_mul, hmu w hw, hfX w hw, hκ]
    field_simp
    ring
  have hh0W' : ∀ w ∈ W ⊓ LinearMap.ker f, h0 w = g0 w := by
    intro w hw
    simp only [hh0, LinearMap.sub_apply, LinearMap.smul_apply, smul_eq_mul,
      LinearMap.mem_ker.1 hw.2, mul_zero, sub_zero]
  -- `λ ≠ 0`
  have hlam0 : lam ≠ 0 := by
    intro hl
    have hphi : h0 ∈ grPhi W c' := fun w hw => ⟨by rw [hh0J w hw, hl, zero_mul], hh0X w hw⟩
    by_cases hz : ∃ w ∈ W, h0 w ≠ 0
    · have h1 : c ∈ grSigma W := ⟨f, hf, w₀, hw₀, hfw₀⟩
      have h2 : c' ∈ grSigma W := ⟨h0, hphi, hz⟩
      have h3 := gr_L1_zero hW (fun hb => by rw [hb, finrank_bot] at hx; omega)
      rcases gr_L1_two hW (by omega) hreg h1 h2 h3 with h | h | h
      · exact hcc h
      · exact hc h
      · exact hc'0 h
    · push Not at hz
      exact hgw' (by rw [← hh0W' w' hw']; exact hz w' hw'.1)
  -- normalized `g`
  set g : K[X] →ₗ[K] K := lam⁻¹ • h0 with hg
  have hgJ : ∀ w ∈ W, g (RK.polyJ w) = f w := by
    intro w hw
    simp only [hg, LinearMap.smul_apply, smul_eq_mul, hh0J w hw]
    field_simp
  have hgX : ∀ w ∈ W, g ((X - C c') * w) = 0 := by
    intro w hw
    simp only [hg, LinearMap.smul_apply, smul_eq_mul, hh0X w hw, mul_zero]
  have hgw'' : g w' ≠ 0 := by
    simp only [hg, LinearMap.smul_apply, smul_eq_mul, hh0W' w' hw']
    exact mul_ne_zero (inv_ne_zero hlam0) hgw'
  -- the space `Y`
  set Y : Submodule K K[X] := W.comap RK.polyJ ⊓ W.comap (LinearMap.mulLeft K (X - C c')) with hY
  have hYJ : ∀ y ∈ Y, RK.polyJ y ∈ W := fun y hy => hy.1
  have hYX : ∀ y ∈ Y, (X - C c') * y ∈ W := fun y hy => hy.2
  have hfwy : ∀ y ∈ Y, f ((X - C c') * y) + f (RK.polyJ y) = 0 := by
    intro y hy
    have hwy : (X - C c') * y + RK.polyJ y ∈ W := add_mem (hYX y hy) (hYJ y hy)
    have := hgJ _ hwy
    rw [map_add, grA_J_comm, hgX _ (hYJ y hy), map_add] at this
    exact this.symm
  have hYgrV : ∀ y ∈ Y, y ∈ grV (K := K) k := by
    intro y hy
    have h1 := grA_mem_grV (hW (hYJ y hy))
    have h2 := (grA_mem_grV (hW (hYX y hy))).2
    refine ⟨?_, ?_⟩
    · show y ∈ Polynomial.degreeLE K (k : WithBot ℕ)
      rw [mem_degreeLE]
      refine natDegree_le_iff_degree_le.1 ?_
      rw [← grA_derivative_polyJ y]
      exact (natDegree_derivative_le _).trans (by omega)
    · show (Polynomial.lcoeff K 0) y = 0
      rw [lcoeff_apply]
      rw [sub_mul, coeff_sub, coeff_X_mul_zero, coeff_C_mul, zero_sub, neg_eq_zero] at h2
      exact (mul_eq_zero.1 h2).resolve_left hc'0
  by_cases hYW : Y ≤ W
  · -- Case 1
    have hfy : ∀ y ∈ Y, f y = 0 := by
      intro y hy
      have := hfwy y hy
      rw [hfX y (hYW hy), (hf y (hYW hy)).1, add_zero] at this
      exact (mul_eq_zero.1 this).resolve_left hsub
    set W' := W ⊓ LinearMap.ker f with hW'
    have hQY : grQ1 Y ≤ W' := by
      refine sup_le (sup_le (fun y hy => ⟨hYW hy, hfy y hy⟩)
        (Submodule.map_le_iff_le_comap.2 fun y (hy : y ∈ Y) => ?_))
        (Submodule.map_le_iff_le_comap.2 fun y (hy : y ∈ Y) => ⟨hYJ y hy, (hf y (hYW hy)).1⟩)
      show X * y ∈ W'
      have hXy : X * y = (X - C c') * y + c' • y := by rw [smul_eq_C_mul]; ring
      refine ⟨?_, ?_⟩
      · rw [hXy]; exact add_mem (hYX y hy) (Submodule.smul_mem _ _ (hYW hy))
      · show f (X * y) = 0
        rw [grA_phi_X hf (hYW hy), hfy y hy, mul_zero]
    -- dimensions
    have hW'lt : W' < W := by
      refine lt_of_le_of_ne inf_le_left fun heq => hfw₀ ?_
      have : w₀ ∈ W' := by rw [heq]; exact hw₀
      exact this.2
    have hW'dim : finrank K W' + 1 ≤ x := Submodule.finrank_lt_finrank_of_lt hW'lt
    -- `dim Y ≥ x - 2`
    set Z := W.map RK.polyJ ⊓ W.map (LinearMap.mulLeft K (X - C c')) with hZ
    have hXc : (X - C c' : K[X]) ≠ 0 := X_sub_C_ne_zero c'
    have hJle : W.map RK.polyJ ≤ grQ1 W := Submodule.map_le_iff_le_comap.2 fun q hq => grA_Q1_J hq
    have hXle : W.map (LinearMap.mulLeft K (X - C c')) ≤ grQ1 W := by
      refine Submodule.map_le_iff_le_comap.2 fun q (hq : q ∈ W) => ?_
      show (X - C c') * q ∈ grQ1 W
      rw [sub_mul, ← smul_eq_C_mul]
      exact sub_mem (grA_Q1_X hq) (Submodule.smul_mem _ _ (grA_Q1_left hq))
    haveI : FiniteDimensional K (W.map RK.polyJ) := Submodule.finiteDimensional_of_le hJle
    haveI : FiniteDimensional K (W.map (LinearMap.mulLeft K (X - C c'))) :=
      Submodule.finiteDimensional_of_le hXle
    have hJdim : finrank K (W.map RK.polyJ) = x :=
      ((Submodule.equivMapOfInjective _ grA_polyJ_injective W).finrank_eq).symm
    have hXdim : finrank K (W.map (LinearMap.mulLeft K (X - C c'))) = x :=
      ((Submodule.equivMapOfInjective _ (grA_mulLeft_injective hXc) W).finrank_eq).symm
    have hsupZ := Submodule.finrank_sup_add_finrank_inf_eq (W.map RK.polyJ)
      (W.map (LinearMap.mulLeft K (X - C c')))
    have hsupdim : finrank K ↥(W.map RK.polyJ ⊔ W.map (LinearMap.mulLeft K (X - C c'))) ≤ x + 2 :=
      (Submodule.finrank_mono (sup_le hJle hXle)).trans hreg.le
    have hZdim : x ≤ finrank K Z + 2 := by
      show x ≤ finrank K ↥(W.map RK.polyJ ⊓ W.map (LinearMap.mulLeft K (X - C c'))) + 2
      omega
    set ψ : K[X] →ₗ[K] K[X] := LinearMap.mulLeft K (X - C c') ∘ₗ RK.polyJ with hψ
    have hZY : Z ≤ Y.map ψ := by
      rintro z ⟨⟨w, hw, rfl⟩, ⟨z1, hz1, hz⟩⟩
      simp only [LinearMap.mulLeft_apply] at hz
      have hz1V := grA_mem_grV (hW hz1)
      have hJy : RK.polyJ (derivative z1) = z1 := grA_polyJ_derivative hz1V.2
      have hXy : (X - C c') * derivative z1 = w - z1 := by
        apply grA_polyJ_injective
        have := grA_J_comm c' (derivative z1)
        rw [hJy] at this
        rw [map_sub, ← hz]
        linear_combination this
      refine ⟨derivative z1, ⟨?_, ?_⟩, ?_⟩
      · show RK.polyJ (derivative z1) ∈ W
        rw [hJy]; exact hz1
      · show (LinearMap.mulLeft K (X - C c')) (derivative z1) ∈ W
        rw [LinearMap.mulLeft_apply, hXy]; exact sub_mem hw hz1
      · simp only [hψ, LinearMap.comp_apply, LinearMap.mulLeft_apply, hJy]
        exact hz
    haveI : FiniteDimensional K Y :=
      Submodule.finiteDimensional_of_le (fun y hy => hYW hy)
    haveI : FiniteDimensional K Z := Submodule.finiteDimensional_of_le inf_le_left
    have hYdim : x ≤ finrank K Y + 2 := by
      have h1 : finrank K Z ≤ finrank K (Y.map ψ) := Submodule.finrank_mono hZY
      have h2 := Submodule.finrank_map_le ψ Y
      omega
    have hYV : Y ≤ grV k := fun y hy => hYgrV y hy
    have hYne : Y ≠ ⊥ := by
      intro hb; rw [hb, finrank_bot] at hYdim; omega
    haveI : FiniteDimensional K W' := Submodule.finiteDimensional_of_le inf_le_left
    have hQYge := grA_Q1_ge hYV hYne
    have hQYle : finrank K (grQ1 Y) ≤ finrank K W' := Submodule.finrank_mono hQY
    obtain ⟨d, m, hd, hYeq⟩ := gr_monomial_block hYV hYne (by omega)
    have hm : finrank K Y = m + 1 := by rw [hYeq, grA_mono_finrank]
    have hQ2 := grA_Q1_mono (K := K) d m
    rw [← hYeq] at hQ2
    have hT := grA_mono_finrank (K := K) d (m + 1)
    haveI : FiniteDimensional K ((Polynomial.degreeLE K ((m + 1 : ℕ) : WithBot ℕ)).map
      (LinearMap.mulLeft K ((X : K[X]) ^ d))) := FiniteDimensional.of_finrank_pos (by omega)
    have hQeqT := Submodule.eq_of_le_of_finrank_le hQ2 (by omega)
    have hQeqW' := Submodule.eq_of_le_of_finrank_le hQY (by omega)
    have hW'eq : W' = (Polynomial.degreeLE K ((m + 1 : ℕ) : WithBot ℕ)).map
        (LinearMap.mulLeft K ((X : K[X]) ^ d)) := hQeqW'.symm.trans hQeqT
    have hgphi : g ∈ grPhi ((Polynomial.degreeLE K ((m + 1 : ℕ) : WithBot ℕ)).map
        (LinearMap.mulLeft K ((X : K[X]) ^ d))) c' := by
      rw [← hW'eq]
      intro w hw
      exact ⟨by rw [hgJ w hw.1]; exact hw.2, hgX w hw.1⟩
    have := grA_sigma_mono hc'0 hgphi w' (by rw [← hW'eq]; exact hw')
    exact hgw'' this
  · obtain ⟨y, hyY, hyW⟩ := SetLike.not_le_iff_exists.1 hYW
    have hyV := hYgrV y hyY
    have hXy : X * y = (X - C c') * y + c' • y := by rw [smul_eq_C_mul]; ring
    by_cases hyW1 : y ∈ grQ1 W
    · -- Case 2
      set Wt := W ⊔ K ∙ y with hWt
      have hWtle : grQ1 Wt ≤ grQ1 W := by
        refine sup_le (sup_le (sup_le (fun q hq => grA_Q1_left hq) ?_) ?_) ?_
        · rw [Submodule.span_singleton_le_iff_mem]; exact hyW1
        · refine Submodule.map_le_iff_le_comap.2 fun q hq => ?_
          obtain ⟨a, ha, b, hb, rfl⟩ := Submodule.mem_sup.1 hq
          obtain ⟨r, rfl⟩ := Submodule.mem_span_singleton.1 hb
          show X * (a + r • y) ∈ grQ1 W
          rw [mul_add, mul_smul_comm, hXy]
          refine add_mem (grA_Q1_X ha) (Submodule.smul_mem _ _ (add_mem (grA_Q1_left (hYX y hyY))
            (Submodule.smul_mem _ _ hyW1)))
        · refine Submodule.map_le_iff_le_comap.2 fun q hq => ?_
          obtain ⟨a, ha, b, hb, rfl⟩ := Submodule.mem_sup.1 hq
          obtain ⟨r, rfl⟩ := Submodule.mem_span_singleton.1 hb
          show RK.polyJ (a + r • y) ∈ grQ1 W
          rw [map_add, map_smul]
          exact add_mem (grA_Q1_J ha) (Submodule.smul_mem _ _ (grA_Q1_left (hYJ y hyY)))
      have hWtV : Wt ≤ grV k := sup_le hW (by rw [Submodule.span_singleton_le_iff_mem]; exact hyV)
      haveI := grA_W_fd hWtV
      have hWtdim : finrank K Wt = x + 1 := grA_finrank_sup_singleton hyW
      have hWtne : Wt ≠ ⊥ := by intro hb; rw [hb, finrank_bot] at hWtdim; omega
      have hQge : finrank K (grQ1 W) ≤ finrank K (grQ1 Wt) := by
        haveI : FiniteDimensional K (grQ1 Wt) := Submodule.finiteDimensional_of_le hWtle
        refine Submodule.finrank_mono (sup_le (sup_le ?_ ?_) ?_)
        · exact fun q hq => grA_Q1_left (Submodule.mem_sup_left hq)
        · exact Submodule.map_le_iff_le_comap.2 fun q hq => grA_Q1_X (Submodule.mem_sup_left hq)
        · exact Submodule.map_le_iff_le_comap.2 fun q hq => grA_Q1_J (Submodule.mem_sup_left hq)
      have hQle := Submodule.finrank_mono hWtle
      obtain ⟨d, m, hd, hWteq⟩ := gr_monomial_block hWtV hWtne (by omega)
      have hm : finrank K Wt = m + 1 := by rw [hWteq, grA_mono_finrank]
      have hPi : W ≤ (Polynomial.degreeLE K ((finrank K W : ℕ) : WithBot ℕ)).map
          (LinearMap.mulLeft K ((X : K[X]) ^ d)) := by
        rw [show finrank K W = m by omega, ← hWteq]
        exact le_sup_left
      exact grA_L2_case2 hW hdim hreg hc hc'0 hcc hf ⟨w₀, hw₀, hfw₀⟩ hgJ hgX ⟨w', hw', hgw''⟩ hPi
    · -- Case 3: induction
      set Wt := W ⊔ K ∙ y with hWt
      have hyW1' : y ∉ grQ1 W := hyW1
      have hWtV : Wt ≤ grV k := sup_le hW (by rw [Submodule.span_singleton_le_iff_mem]; exact hyV)
      haveI := grA_W_fd hWtV
      have hWtdim : finrank K Wt = x + 1 := grA_finrank_sup_singleton hyW
      have hQt : grQ1 Wt = grQ1 W ⊔ K ∙ y := by
        apply le_antisymm
        · refine sup_le (sup_le (sup_le (fun q hq => Submodule.mem_sup_left (grA_Q1_left hq))
            le_sup_right) ?_) ?_
          · refine Submodule.map_le_iff_le_comap.2 fun q hq => ?_
            obtain ⟨a, ha, b, hb, rfl⟩ := Submodule.mem_sup.1 hq
            obtain ⟨r, rfl⟩ := Submodule.mem_span_singleton.1 hb
            show X * (a + r • y) ∈ grQ1 W ⊔ K ∙ y
            rw [mul_add, mul_smul_comm, hXy, smul_add, ← add_assoc]
            exact add_mem (Submodule.mem_sup_left (add_mem (grA_Q1_X ha)
              (Submodule.smul_mem _ _ (grA_Q1_left (hYX y hyY)))))
              (Submodule.mem_sup_right (Submodule.smul_mem _ _
                (Submodule.smul_mem _ _ (Submodule.mem_span_singleton_self _))))
          · refine Submodule.map_le_iff_le_comap.2 fun q hq => ?_
            obtain ⟨a, ha, b, hb, rfl⟩ := Submodule.mem_sup.1 hq
            obtain ⟨r, rfl⟩ := Submodule.mem_span_singleton.1 hb
            show RK.polyJ (a + r • y) ∈ grQ1 W ⊔ K ∙ y
            rw [map_add, map_smul]
            exact Submodule.mem_sup_left (add_mem (grA_Q1_J ha)
              (Submodule.smul_mem _ _ (grA_Q1_left (hYJ y hyY))))
        · refine sup_le (sup_le (sup_le ?_ ?_) ?_) ?_
          · exact fun q hq => grA_Q1_left (Submodule.mem_sup_left hq)
          · exact Submodule.map_le_iff_le_comap.2 fun q hq => grA_Q1_X (Submodule.mem_sup_left hq)
          · exact Submodule.map_le_iff_le_comap.2 fun q hq => grA_Q1_J (Submodule.mem_sup_left hq)
          · rw [Submodule.span_singleton_le_iff_mem]
            exact grA_Q1_left (Submodule.mem_sup_right (Submodule.mem_span_singleton_self _))
      have hregt : finrank K (grQ1 Wt) = finrank K Wt + 2 := by
        rw [hQt, grA_finrank_sup_singleton hyW1', hreg, hWtdim]
      -- the functional `φ`: zero on `W1`, nonzero at `y`
      haveI : Module.Projective K (K[X] ⧸ grQ1 W) := inferInstance
      obtain ⟨φ, hφy, hφW1⟩ := Submodule.exists_dual_map_eq_bot_of_notMem hyW1' inferInstance
      have hφ0 : ∀ q ∈ grQ1 W, φ q = 0 := by
        intro q hq
        have : φ q ∈ (grQ1 W).map φ := ⟨q, hq, rfl⟩
        rw [hφW1] at this
        exact this
      have hφphi : φ ∈ grPhi Wt c' := by
        intro q hq
        obtain ⟨a, ha, b, hb, rfl⟩ := Submodule.mem_sup.1 hq
        obtain ⟨r, rfl⟩ := Submodule.mem_span_singleton.1 hb
        refine ⟨?_, ?_⟩
        · rw [map_add, map_smul, map_add, map_smul, hφ0 _ (grA_Q1_J ha),
            hφ0 _ (grA_Q1_left (hYJ y hyY)), smul_zero, add_zero]
        · rw [mul_add, mul_smul_comm, map_add, map_smul, hφ0 _ (grA_Q1_left (hYX y hyY)), smul_zero,
            add_zero]
          refine hφ0 _ ?_
          rw [sub_mul, ← smul_eq_C_mul]
          exact sub_mem (grA_Q1_X ha) (Submodule.smul_mem _ _ (grA_Q1_left ha))
      have hker : Wt ⊓ LinearMap.ker φ = W := by
        apply le_antisymm
        · rintro q ⟨hq, hqk⟩
          obtain ⟨a, ha, b, hb, rfl⟩ := Submodule.mem_sup.1 hq
          obtain ⟨r, rfl⟩ := Submodule.mem_span_singleton.1 hb
          have h1 : φ (a + r • y) = 0 := hqk
          rw [map_add, map_smul, hφ0 _ (grA_Q1_left ha), zero_add, smul_eq_mul] at h1
          rw [(mul_eq_zero.1 h1).resolve_right hφy, zero_smul, add_zero]
          exact ha
        · intro q hq
          exact ⟨Submodule.mem_sup_left hq, hφ0 _ (grA_Q1_left hq)⟩
      have hWtk : finrank K Wt ≤ k + 1 := by
        haveI := grA_degreeLE_fd (K := K) k
        have h := Submodule.finrank_mono (hWtV.trans (fun q hq => hq.1) :
          Wt ≤ Polynomial.degreeLE K (k : WithBot ℕ))
        rwa [grA_finrank_degreeLE] at h
      have hlt : k + 1 - finrank K Wt < n := by omega
      have hcS : c ∈ grSigma (Wt ⊓ LinearMap.ker φ) := by
        rw [hker]; exact ⟨f, hf, w₀, hw₀, hfw₀⟩
      rcases ih _ hlt Wt rfl hWtV (by omega) hregt c' hc'0 φ hφphi ⟨y, Submodule.mem_sup_right
        (Submodule.mem_span_singleton_self _), hφy⟩ c hcS with h | h
      · exact hc h
      · exact hcc h

/-- [G10] Lemma 2: for a regular `W` with `dim W ≥ 3`, `c ∈ Σ(W)`, `c ≠ 0` and `f ∈ Φ_c(W)` not zero
on `W`, `Σ(W ∩ ker f) ⊆ {0, c}`. -/
theorem gr_L2 [CharZero K] {k : ℕ} {W : Submodule K K[X]} (hW : W ≤ grV k)
    (hdim : 3 ≤ finrank K W) (hreg : finrank K (grQ1 W) = finrank K W + 2) {c : K} (hc : c ≠ 0)
    {f : K[X] →ₗ[K] K} (hf : f ∈ grPhi W c) (hfW : ∃ w ∈ W, f w ≠ 0) :
    grSigma (W ⊓ LinearMap.ker f) ⊆ {0, c} := by
  intro c' hc'
  rcases grA_L2_core k _ W rfl hW hdim hreg c hc f hf hfW c' hc' with h | h
  · exact Or.inl h
  · exact Or.inr h

end RKShort

end
