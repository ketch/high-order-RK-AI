import RKGen.Pipeline
import RKShort.Bridge
import RKShort.Poly
import RKGen.JoinCore
import RKGen.JoinOrdinary

/-!
# The linear milestone: weights, joining, rescaling (part bpL)

Sources: LOWER (`realization/quadratic/lower/NOTES.md`), Section 4 "Weights" (line 83); CONSTRUCT
(`realization/quadratic/construct/NOTES.md`), Theorem 2 (lines 71–82); ORDINARY
(`realization/quadratic/construct/ORDINARY.md`), "Joining" (line 23) and its check
(`realization/checks/quadratic_construct/CHECK.md`, lines 56–58). Blueprint: `lean/notes/gen/linear_blueprint.md`,
Section 5.

Two milestone results:
* `gL_linear_single` (pipeline only, on the critical path of PROOF): caterpillar order `k + 1` with
  `1 + Δ(0,k) + τ(0,k)` stages, about `0.943 k^{3/2}`;
* `gL_linear_joined` (CONSTRUCT Theorem 2 + ORDINARY): caterpillar order `e + e' + 2` with
  `(1 + Δ(0,e) + τ(0,e)) + (1 + Δ(0,e') + e')` stages, about `(2/3) p^{3/2}`. Not needed for PROOF's theorem.

The joining part (`gL_rescale`, `gL_join`, `gL_join_ordinary`, `gL_linear_joined`) rests on `RKGen/JoinCore.lean` (the
joined system and its start vector η in closed form) and `RKGen/JoinOrdinary.lean` (ORDINARY's claim that generic scales
give all η_s ≠ 0, as a polynomial argument in place of the limit h1 → 0 of the sources; checked in
`lean/notes/gen/CHECK-join-ordinary.md`).
-/

open Polynomial Finset Matrix

noncomputable section

namespace RKGen

variable {K : Type*} [Field K]

/-! ## Exact values and the matrix bridge -/

/-- `J(c t^k) = c/(k+1) t^{k+1}` (part pipe2). -/
theorem gQ_polyJ_C_mul_X_pow (c : K) (k : ℕ) :
    RK.polyJ (C c * X ^ k) = C (((k : K) + 1)⁻¹ * c) * X ^ (k + 1) := by
  rw [C_mul_X_pow_eq_monomial, RK.polyJ_monomial, C_mul_X_pow_eq_monomial]

/-- `⟨c t^k⟩ = c/(k+1)` (part pipe2). -/
theorem gQ_ang_C_mul_X_pow (c : K) (k : ℕ) : RKShort.ang (C c * X ^ k) = ((k : K) + 1)⁻¹ * c := by
  rw [C_mul_X_pow_eq_monomial]
  simp [RKShort.ang, Polynomial.lsum_apply, Polynomial.sum_monomial_index]

/-- `w(J,t)1 = ((|w|+1)/γ(τ_w)) t^{|w|}` (part pipe2). -/
theorem gQ_wpoly_one [CharZero K] (w : RK.Word) :
    RK.wpoly w (1 : K[X]) = C (((w.length : K) + 1) / ((RKShort.tau w).gamma : K)) * X ^ w.length := by
  induction w with
  | nil => simp [RK.wpoly, RKShort.tau, RK.gamma_leaf]
  | cons Z w ih =>
    have hg : ((RKShort.tau w).gamma : K) ≠ 0 := by exact_mod_cast (RKShort.gamma_tau_pos w).ne'
    have hk : (w.length : K) + 1 ≠ 0 := Nat.cast_add_one_ne_zero _
    cases Z with
    | A =>
      have h2 : (w.length : K) + 2 ≠ 0 := by
        have : ((w.length + 2 : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.2 (by omega)
        exact_mod_cast this
      rw [RK.wpoly, ih, gQ_polyJ_C_mul_X_pow, RKShort.gamma_tau_A, List.length_cons]
      congr 2
      push_cast
      field_simp
      ring
    | C =>
      have hgC : ((RKShort.tau (RK.Letter.C :: w)).gamma : K) ≠ 0 := by
        exact_mod_cast (RKShort.gamma_tau_pos _).ne'
      have hid : ((RKShort.tau (RK.Letter.C :: w)).gamma : K) * ((w.length : K) + 1) =
          ((w.length : K) + 2) * ((RKShort.tau w).gamma : K) := by
        exact_mod_cast RKShort.gamma_tau_C w
      have e : ((w.length : K) + 1) / ((RKShort.tau w).gamma : K) =
          (((w.length + 1 : ℕ) : K) + 1) / ((RKShort.tau (RK.Letter.C :: w)).gamma : K) := by
        rw [div_eq_div_iff hg hgC]
        push_cast
        linear_combination hid
      rw [RK.wpoly, ih, List.length_cons, e]
      ring

/-- `∫₀¹ w(J,t)1 = 1/γ(τ_w)`. -/
theorem gL_ang_wpoly [CharZero K] (w : RK.Word) :
    RKShort.ang (RK.wpoly w (1 : K[X])) = 1 / ((RKShort.tau w).gamma : K) := by
  have hg : ((RKShort.tau w).gamma : K) ≠ 0 := by exact_mod_cast (RKShort.gamma_tau_pos w).ne'
  have hk : (w.length : K) + 1 ≠ 0 := Nat.cast_add_one_ne_zero _
  rw [gQ_wpoly_one, gQ_ang_C_mul_X_pow]
  field_simp

/-- The elementary weights of `τ_w` are the word columns `w 𝟙` of the matrix (part pipe2). -/
theorem gQ_mEw_tau {s : ℕ} (M : Matrix (Fin s) (Fin s) K) (w : RK.Word) :
    RK.mEw M (RKShort.tau w) = RK.mAct M w (fun _ => 1) := by
  induction w with
  | nil => funext i; simp [RKShort.tau, RK.leaf, RK.mEw, RK.mEwL, RK.mAct]
  | cons Z w ih =>
    cases Z with
    | A => rw [RKShort.tau, RKShort.base_mEw_node_single, ih]; rfl
    | C => funext i; rw [RKShort.tau, RKShort.base_mEw_addLeaf, ih]; rfl

/-- The word columns of the normalized tableau `a` and of its matrix `RK.ofTab N a` agree. -/
theorem gL_mEw_ofTab (a : RK.Tab K) (N : ℕ) (w : RK.Word) (i : Fin N) :
    RK.mEw (RK.ofTab N a) (RKShort.tau w) i = RK.act a w (fun _ => 1) i := by
  rw [gQ_mEw_tau, RK.mAct_eq (RK.strictLower_ofTab a) w (u := fun _ => 1) (fun _ => rfl) i]
  exact RK.act_congr (fun i j hji hi => RK.toTab_ofTab a hji hi) w (fun _ _ => rfl) i i.isLt

/-- Rows `B_d` of order `e` for the coefficients of `t^d`, `d ≤ e` (from (a)); they define the map
`φ(v) = Σ_d (B_d v) t^d` with `φ(w(A,C)𝟙) = w(J,t)1` for `|w| ≤ e` (CONSTRUCT line 73). -/
theorem gL_coeffRows {a : RK.Tab K} {S : Finset ℕ} {e : ℕ} (hA : FrontA gL_linNotion a S e) :
    ∃ B : ℕ → ℕ →₀ K, (∀ d, (B d).support ⊆ S) ∧
      ∀ w : RK.Word, w.length ≤ e →
        ∑ d ∈ range (e + 1), C (gL_pair (B d) (RK.act a w (fun _ => 1))) * X ^ d = RK.wpoly w 1 := by
  choose B hBS hB using fun d => hA (Polynomial.lcoeff K d)
  refine ⟨B, hBS, fun w hw => ?_⟩
  have hB' : ∀ d, gL_pair (B d) (RK.act a w (fun _ => 1)) = (RK.wpoly w (1 : K[X])).coeff d := fun d => by
    have h : gL_LinRow a (B d) e (Polynomial.lcoeff K d) := hB d
    rw [h w hw, Polynomial.lcoeff_apply]
  simp only [hB']
  exact (as_sum_range_C_mul_X_pow' _ (by have := gL_natDegree_wpoly_le (K := K) w; omega)).symm

/-! ## One system: weights (LOWER Section 4, "Weights") -/

/-- **Linear milestone, one system.** Caterpillar order `k + 1` with `1 + Δ(0, k) + τ(0, k)` stages: the pipeline
(PROOF step 3', linear sense, from one stage) and the weights `b` = the row of order `k` with functional `∫₀¹`. -/
theorem gL_linear_single [CharZero K] (k : ℕ) :
    ∃ (M : Matrix (Fin (1 + (Delta 0 k + tauCnt 0 k))) (Fin (1 + (Delta 0 k + tauCnt 0 k))) K)
      (b : Fin (1 + (Delta 0 k + tauCnt 0 k)) → K),
      RK.StrictLower M ∧ RK.MCaterpillarOrder M b (k + 1) := by
  -- a tableau with (a) at `k` on stages `< 1 + Δ(0,k) + τ(0,k)`
  obtain ⟨a, T, hT, hA⟩ : ∃ (a : RK.Tab K) (T : Finset ℕ), T ⊆ range (1 + (Delta 0 k + tauCnt 0 k)) ∧
      FrontA gL_linNotion a T k := by
    rcases Nat.eq_zero_or_pos k with rfl | hk
    · exact ⟨fun _ _ => 0, {0}, singleton_subset_iff.2 (mem_range.2 (by omega)), gL_start_frontA _ _⟩
    · obtain ⟨a', -, -, -, hA'⟩ := gL_pipeline_tri (gL_linNotion (K := K)) (a := fun _ _ => 0) (N := 1)
        (q := 0) (K' := k) (L := 0) (S := {0}) ∅ hk (mem_singleton_self 0) (by simp) (by simp)
        (fun _ _ => trivial) le_rfl trivial (gL_start_frontA _ _) (fun h => absurd h (by omega))
      refine ⟨a', _, ?_, hA'⟩
      intro i hi
      simp only [mem_union, mem_singleton, mem_Ico] at hi
      rw [mem_range]
      omega
  -- the weights: the row of order `k` with functional `∫₀¹`
  obtain ⟨r, hrT, hr⟩ := hA RKShort.ang
  have hr' : gL_LinRow a r k RKShort.ang := hr
  refine ⟨RK.ofTab _ a, fun i => r i, RK.strictLower_ofTab a, ?_⟩
  rw [← RKShort.hasOrder_classicalTab_iff _ (RK.strictLower_ofTab a)]
  intro w hw
  show (fun i : Fin (1 + (Delta 0 k + tauCnt 0 k)) => r i) ⬝ᵥ
    ((RKShort.classicalTab (RK.ofTab _ a) (RK.strictLower_ofTab a)
      (fun i : Fin (1 + (Delta 0 k + tauCnt 0 k)) => r i)).word w *ᵥ fun _ => 1) = _
  rw [RKShort.classicalTab_word_mulVec_one, ← gL_ang_wpoly, ← hr' w (by omega)]
  simp only [dotProduct, gL_mEw_ofTab]
  unfold gL_pair
  rw [Finsupp.sum_of_support_subset r (hrT.trans hT) (fun i c => c * RK.act a w (fun _ => 1) i)
    (fun _ _ => zero_mul _)]
  exact Fin.sum_univ_eq_sum_range (fun i => r i * RK.act a w (fun _ => 1) i) _

/-! ## Rescaling (LOWER line 32; ORDINARY) -/

/-- A generalized tableau with all `η_s ≠ 0` gives a classical method with `c = M𝟙` and the same order:
`M = D A D⁻¹`, `b' = b D⁻¹`, `D = diag(1/η)`. -/
theorem gL_rescale {n : ℕ} (T : RKShort.GTab K n) (hη : ∀ s, T.η s ≠ 0) (p : ℕ) (hT : T.HasOrder p) :
    ∃ (M : Matrix (Fin n) (Fin n) K) (b : Fin n → K), RK.StrictLower M ∧ RK.MCaterpillarOrder M b p := by
  classical
  let D : Matrix (Fin n) (Fin n) K := diagonal fun i => (T.η i)⁻¹
  let Di : Matrix (Fin n) (Fin n) K := diagonal T.η
  have h1 : D * Di = 1 := by
    rw [diagonal_mul_diagonal, ← diagonal_one]
    congr 1
    funext i
    exact inv_mul_cancel₀ (hη i)
  have h2 : Di * D = 1 := by
    rw [diagonal_mul_diagonal, ← diagonal_one]
    congr 1
    funext i
    exact mul_inv_cancel₀ (hη i)
  have hM : RK.StrictLower (D * T.A * Di) := by
    intro i j hij
    simp only [D, Di, mul_diagonal, diagonal_mul, T.strictLower i j hij, mul_zero, zero_mul]
  have hDi : Di *ᵥ (fun _ => (1 : K)) = T.η := by
    funext j
    simp [Di, mulVec_diagonal]
  refine ⟨D * T.A * Di, fun i => T.b i * T.η i, hM, ?_⟩
  rw [← RKShort.hasOrder_classicalTab_iff _ hM]
  have hc : (D * T.A * Di) *ᵥ (fun _ => 1) = T.c := by
    funext i
    rw [← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, hDi, T.eta]
    simp only [D, mulVec_diagonal]
    field_simp [hη i]
  have hlet : (RKShort.classicalTab (D * T.A * Di) hM (fun i => T.b i * T.η i)).letter =
      fun Z => D * T.letter Z * Di := by
    funext Z
    cases Z with
    | A => rfl
    | C =>
      show diagonal ((D * T.A * Di) *ᵥ fun _ => 1) = D * diagonal T.c * Di
      rw [hc, diagonal_mul_diagonal, diagonal_mul_diagonal]
      congr 1
      funext i
      field_simp [hη i]
  have hb : (fun i => T.b i * T.η i) ᵥ* D = T.b := by
    funext i
    simp [D, vecMul_diagonal, mul_assoc, mul_inv_cancel₀ (hη i)]
  intro w hw
  show (fun i => T.b i * T.η i) ⬝ᵥ
    ((RKShort.classicalTab (D * T.A * Di) hM (fun i => T.b i * T.η i)).word w *ᵥ fun _ => 1) = _
  rw [gJ_word_eq, hlet, gJ_wd_conj T.letter h1 h2, ← gJ_word_eq T w, ← Matrix.mulVec_mulVec,
    ← Matrix.mulVec_mulVec, dotProduct_mulVec, hDi, hb]
  exact hT w hw

/-! ## Joining (CONSTRUCT Theorem 2) -/

/-- **CONSTRUCT Theorem 2.** Two systems admissible at `e` and `e'` (in the form (a) of the linear sense on all their
stages) give a generalized tableau of order `e + e' + 2` with `N1 + N2` stages: the first system scaled by `h1`, the
reflection of the second scaled by `h2`, joined by `L'(x,s) = (L1 x, y(L^ φ(x) - φ(L1 x)) + L2 s)` and made diagonal
by the Sylvester change of coordinates. -/
theorem gL_join [CharZero K] {N1 N2 e e' : ℕ} {a1 a2 : RK.Tab K} (hN1 : 1 ≤ N1) (hN2 : 1 ≤ N2)
    (h1 : FrontA gL_linNotion a1 (range N1) e) (h2 : FrontA gL_linNotion a2 (range N2) e') :
    ∃ T : RKShort.GTab K (N1 + N2), T.HasOrder (e + e' + 2) := by
  classical
  -- coefficient rows of both systems (FrontA with the functionals `f ↦ f_d`)
  choose B0 hB0S hB0 using fun d => h1 (Polynomial.lcoeff K d)
  choose Bt0 hBt0S hBt0 using fun d => h2 (Polynomial.lcoeff K d)
  -- one scale `h` for both systems with `h (c_v + ct_s) ≠ 1`
  obtain ⟨h, hh⟩ := Infinite.exists_notMem_finset (insert (0 : K)
    (((range N1) ×ˢ (range N2)).image fun p => (RK.nodes a1 p.1 + RK.nodes a2 (N2 - 1 - p.2))⁻¹))
  have h0 : h ≠ 0 := fun h0 => hh (by rw [h0]; exact mem_insert_self _ _)
  have hnode : ∀ v < N1, ∀ σ < N2,
      RK.nodes (gJ_smulTab h a1) v ≠ 1 - RK.nodes (gJ_smulTab h a2) (N2 - 1 - σ) := by
    intro v hv σ hσ heq
    rw [gJ_nodes_smulTab, gJ_nodes_smulTab] at heq
    have hs : h * (RK.nodes a1 v + RK.nodes a2 (N2 - 1 - σ)) = 1 := by linear_combination heq
    exact hh (mem_insert_of_mem (mem_image.2 ⟨(v, σ), mem_product.2 ⟨mem_range.2 hv, mem_range.2 hσ⟩,
      (eq_inv_of_mul_eq_one_left hs).symm⟩))
  obtain ⟨T, hT, -⟩ := gJ_core (N1 := N1) (N2 := N2) (e := e) (e' := e')
    (b1 := gJ_smulTab h a1) (b2 := gJ_smulTab h a2)
    (B := fun d => (h ^ d)⁻¹ • B0 d) (Bt := fun d => (h ^ d)⁻¹ • Bt0 d)
    (fun d _ => Finsupp.support_smul.trans (hB0S d))
    (fun d _ => gJ_coeffRow_smulTab h0 (hB0 d))
    (fun d _ => Finsupp.support_smul.trans (hBt0S d))
    (fun d _ => gJ_coeffRow_smulTab h0 (hBt0 d)) hnode
  exact ⟨T, hT⟩

/-- **Joining with all `η_s ≠ 0`** (ORDINARY line 23; the limit `h1 → 0` of CHECK.md lines 56–58): if the second
system also has (b) at `e'`, generic scales give `η_s ≠ 0` at every stage. -/
theorem gL_join_ordinary [CharZero K] {N1 N2 e e' : ℕ} {a1 a2 : RK.Tab K} (hN1 : 1 ≤ N1) (hN2 : 1 ≤ N2)
    (h1 : FrontA gL_linNotion a1 (range N1) e) (h2 : FrontA gL_linNotion a2 (range N2) e')
    (hB2 : FrontB gL_linNotion a2 (range N2) e') :
    ∃ T : RKShort.GTab K (N1 + N2), T.HasOrder (e + e' + 2) ∧ ∀ s, T.η s ≠ 0 :=
  gK_join_ordinary h1 h2 hB2

/-- **Linear milestone, joined.** Caterpillar order `e + e' + 2` with `(1 + Δ(0,e) + τ(0,e)) + (1 + Δ(0,e') + e')`
stages. -/
theorem gL_linear_joined [CharZero K] (e e' : ℕ) (he : 1 ≤ e) (he' : 1 ≤ e') :
    ∃ (M : Matrix (Fin ((1 + (Delta 0 e + tauCnt 0 e)) + (1 + (Delta 0 e' + e'))))
        (Fin ((1 + (Delta 0 e + tauCnt 0 e)) + (1 + (Delta 0 e' + e')))) K)
      (b : Fin ((1 + (Delta 0 e + tauCnt 0 e)) + (1 + (Delta 0 e' + e'))) → K),
      RK.StrictLower M ∧ RK.MCaterpillarOrder M b (e + e' + 2) := by
  -- first system: the refined pipeline from one stage, (a) at `e`, enlarged to all its stages
  obtain ⟨a1, hA1⟩ : ∃ a : RK.Tab K, FrontA gL_linNotion a (range (1 + (Delta 0 e + tauCnt 0 e))) e := by
    obtain ⟨a', -, -, -, hA'⟩ := gL_pipeline_tri (gL_linNotion (K := K)) (a := fun _ _ => 0) (N := 1)
      (q := 0) (K' := e) (L := 0) (S := {0}) ∅ (by omega) (mem_singleton_self 0) (by simp) (by simp)
      (fun _ _ => trivial) le_rfl trivial (gL_start_frontA _ _) (fun h => absurd h (by omega))
    refine ⟨a', fun ν => ?_⟩
    obtain ⟨r, hr, hrow⟩ := hA' ν
    refine ⟨r, hr.trans fun i hi => ?_, hrow⟩
    simp only [mem_union, mem_singleton, mem_Ico] at hi
    rw [mem_range]
    omega
  -- second system: (a) and (b) at `e'` on all its stages
  obtain ⟨a2, -, -, hA2, hB2, -⟩ := gL_linear_system (K := K) e' he' ∅
  obtain ⟨T, hT, hη⟩ := gL_join_ordinary (by omega) (by omega) hA1 hA2 hB2
  exact gL_rescale T hη _ hT

end RKGen

end
