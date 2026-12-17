import RKGen.Lemma3
import RKGen.PipeIndex

/-!
# One layer, one free stage, the surplus null row (part bpL)

Source: `realization/nonlinear/PROOF.md` (PROOF), step 3 (lines 43–59) and step 3' (line 62); ORDINARY =
`realization/quadratic/construct/ORDINARY.md` (free stages, lines 10–19). Blueprint:
`lean/notes/gen/linear_blueprint.md`, Sections 4.2–4.6.

* `FrontA`, `FrontB`, `FrontC`: hypotheses (a), (b), (c) of PROOF step 3 on a stage set `S`.
* `gL_layerRec`: the rows `r_u` and numbers `z_u` of a layer as functions of the start row `ρ` (PROOF line 55);
  `gL_layer_slope`: `z_u(ρ + θ ε) = z_u(ρ) - θ φ(x_u)/∏_{v<u}(x_u - x_v)`.
* `gL_layer`: adding one layer (stages `f+1..n` with functionals `ψ p_i`), with all `z_u ≠ 0`.
* `gL_free_stage`: a free stage of order `f` (PROOF line 52; ORDINARY "Free stages").
* `gL_surplus`: a null row from more than `f + 1` triangular rows (PROOF step 3').
-/

open Polynomial Finset

noncomputable section

namespace RKGen

variable {K : Type*} [Field K]

/-! ## Helpers on rows (prefix `gP_`) -/

theorem gP_scale_apply (r : ℕ →₀ K) (w : ℕ → K) (i : ℕ) : gL_scale r w i = r i * w i := by
  simp [gL_scale]

theorem gP_scale_support (r : ℕ →₀ K) (w : ℕ → K) : (gL_scale r w).support ⊆ r.support := by
  unfold gL_scale
  exact Finsupp.support_onFinset_subset

theorem gP_pair_eq_sum (r : ℕ →₀ K) (v : ℕ → K) {U : Finset ℕ} (h : r.support ⊆ U) :
    gL_pair r v = ∑ i ∈ U, r i * v i := by
  unfold gL_pair
  exact Finsupp.sum_of_support_subset r h _ (fun i _ => zero_mul _)

theorem gP_pair_add (r r' : ℕ →₀ K) (v : ℕ → K) : gL_pair (r + r') v = gL_pair r v + gL_pair r' v := by
  classical
  rw [gP_pair_eq_sum (r + r') v (U := r.support ∪ r'.support) Finsupp.support_add,
    gP_pair_eq_sum r v (U := r.support ∪ r'.support) subset_union_left,
    gP_pair_eq_sum r' v (U := r.support ∪ r'.support) subset_union_right, ← sum_add_distrib]
  refine sum_congr rfl fun i _ => ?_
  simp [add_mul]

theorem gP_pair_smul (θ : K) (r : ℕ →₀ K) (v : ℕ → K) : gL_pair (θ • r) v = θ * gL_pair r v := by
  rw [gP_pair_eq_sum (θ • r) v (U := r.support) Finsupp.support_smul,
    gP_pair_eq_sum r v (U := r.support) subset_rfl, mul_sum]
  refine sum_congr rfl fun i _ => ?_
  simp [mul_assoc]

theorem gP_pair_neg (r : ℕ →₀ K) (v : ℕ → K) : gL_pair (-r) v = -gL_pair r v := by
  rw [← neg_one_smul K r, gP_pair_smul, neg_one_mul]

theorem gP_scale_add (r r' : ℕ →₀ K) (w : ℕ → K) : gL_scale (r + r') w = gL_scale r w + gL_scale r' w := by
  ext i
  simp [gP_scale_apply, add_mul]

theorem gP_scale_smul (θ : K) (r : ℕ →₀ K) (w : ℕ → K) : gL_scale (θ • r) w = θ • gL_scale r w := by
  ext i
  simp [gP_scale_apply, mul_assoc]

theorem gP_scale_neg (r : ℕ →₀ K) (w : ℕ → K) : gL_scale (-r) w = -gL_scale r w := by
  ext i
  simp [gP_scale_apply]

/-- The nodes `RK.nodes a i` only depend on row `i` of the tableau. -/
theorem gP_nodes_congr {a a' : RK.Tab K} {i : ℕ} (h : ∀ k, k < i → a' i k = a i k) :
    RK.nodes a' i = RK.nodes a i := by
  unfold RK.nodes RK.mulA
  exact sum_congr rfl fun k hk => by rw [h k (mem_range.mp hk)]

theorem gP_nodes_zero (a : RK.Tab K) : RK.nodes a 0 = 0 := by
  simp [RK.nodes, RK.mulA]

/-! ## Hypotheses (a), (b), (c) of PROOF step 3 -/

/-- (a): every functional on `P_q` belongs to a row of order `q` on `S`. -/
def FrontA (R : RowNotion K) (a : RK.Tab K) (S : Finset ℕ) (q : ℕ) : Prop :=
  ∀ ν : Fnl K, ∃ r : ℕ →₀ K, r.support ⊆ S ∧ R.IsRow a r q ν

/-- (b): for every stage `v ∈ S` some row of order `q` on `S` is nonzero at `v`. -/
def FrontB (R : RowNotion K) (a : RK.Tab K) (S : Finset ℕ) (q : ℕ) : Prop :=
  ∀ v ∈ S, ∃ (r : ℕ →₀ K) (ν : Fnl K), r.support ⊆ S ∧ R.IsRow a r q ν ∧ r v ≠ 0

/-- (c): there is a row `ε ≠ 0` of order `q` on `S` with functional 0 (a null row). -/
def FrontC (R : RowNotion K) (a : RK.Tab K) (S : Finset ℕ) (q : ℕ) : Prop :=
  ∃ ε : ℕ →₀ K, ε ≠ 0 ∧ ε.support ⊆ S ∧ R.IsRow a ε q 0

/-! ## Polynomial and linear-algebra tools -/

/-- `p_i = ∏_{i < u ≤ n} (t - x_u)` (PROOF line 46). -/
def gL_layerPoly (x : ℕ → K) (i n : ℕ) : K[X] := ∏ u ∈ Ioc i n, (X - C (x u))

theorem gL_layerPoly_monic (x : ℕ → K) (i n : ℕ) : (gL_layerPoly x i n).Monic := by
  exact monic_prod_of_monic _ _ fun u _ => monic_X_sub_C (x u)

theorem gL_layerPoly_natDegree (x : ℕ → K) (i n : ℕ) : (gL_layerPoly x i n).natDegree = n - i := by
  unfold gL_layerPoly
  rw [natDegree_prod_of_monic (h := fun u _ => monic_X_sub_C (x u))]
  simp

/-- `p_{i-1} = p_i (t - x_i)` for `i ≤ n`. -/
theorem gL_layerPoly_pred (x : ℕ → K) {i n : ℕ} (hi : 1 ≤ i) (hin : i ≤ n) :
    gL_layerPoly x (i - 1) n = gL_layerPoly x i n * (X - C (x i)) := by
  unfold gL_layerPoly
  have h : Ioc (i - 1) n = insert i (Ioc i n) := by
    ext u
    simp only [mem_Ioc, mem_insert]
    omega
  rw [h, prod_insert (by simp), mul_comm]

theorem gP_derivative_polyJ [CharZero K] (P : K[X]) : derivative (RK.polyJ P) = P := by
  induction P using Polynomial.induction_on' with
  | add P Q hP hQ => rw [map_add, derivative_add, hP, hQ]
  | monomial k c =>
    have hk : (k : K) + 1 ≠ 0 := Nat.cast_add_one_ne_zero k
    rw [RK.polyJ_monomial, derivative_monomial, Nat.add_sub_cancel]
    congr 1
    push_cast
    field_simp

theorem gP_polyJ_eval_zero (f : K[X]) : (RK.polyJ f).eval 0 = 0 := by
  induction f using Polynomial.induction_on' with
  | add p q hp hq => rw [map_add, eval_add, hp, hq, add_zero]
  | monomial k c => rw [RK.polyJ_monomial, eval_monomial, zero_pow (Nat.succ_ne_zero k), mul_zero]

theorem gP_eq_polyJ_derivative [CharZero K] (G : K[X]) (h0 : G.eval 0 = 0) :
    G = RK.polyJ (derivative G) := by
  have hd : derivative (G - RK.polyJ (derivative G)) = 0 := by
    rw [derivative_sub, gP_derivative_polyJ, sub_self]
  have hH := eq_C_of_derivative_eq_zero hd
  have h0' : (G - RK.polyJ (derivative G)).eval 0 = 0 := by
    rw [eval_sub, h0, gP_polyJ_eval_zero, sub_self]
  rw [hH, eval_C] at h0'
  rw [h0', C_0] at hH
  exact sub_eq_zero.mp hH

theorem gP_mul_polyJ_step [CharZero K] (p f : K[X]) :
    p * RK.polyJ f = RK.polyJ (p * f) + RK.polyJ (derivative p * RK.polyJ f) := by
  have h := gP_eq_polyJ_derivative (p * RK.polyJ f) (by rw [eval_mul, gP_polyJ_eval_zero, mul_zero])
  rw [h, derivative_mul, gP_derivative_polyJ, map_add, add_comm]

theorem gP_mul_polyJ_le [CharZero K] (f : K[X]) : ∀ (N : ℕ) (p : K[X]), p.natDegree ≤ N →
    p * RK.polyJ f = ∑ u ∈ range (N + 1), (RK.polyJ ^ (u + 1)) (derivative^[u] p * f) := by
  intro N
  induction N with
  | zero =>
    intro p hp
    rw [eq_C_of_natDegree_le_zero hp]
    simp only [sum_range_one, Function.iterate_zero, id, zero_add, pow_one, C_mul', map_smul]
  | succ N ih =>
    intro p hp
    rw [gP_mul_polyJ_step, ih (derivative p) (by have := natDegree_derivative_le p; omega),
      sum_range_succ' _ (N + 1), map_sum, add_comm (RK.polyJ (p * f))]
    congr 1
    · refine sum_congr rfl fun u _ => ?_
      rw [Function.iterate_succ_apply, pow_succ' RK.polyJ (u + 1)]
      rfl

/-- `p J = Σ_{u ≥ 0} J^{1+u} p^{(u)}` as operators (PROOF line 49; LOWER line 58). -/
theorem gL_mul_polyJ [CharZero K] (p f : K[X]) :
    p * RK.polyJ f = ∑ u ∈ range (p.natDegree + 1), (RK.polyJ ^ (u + 1)) (derivative^[u] p * f) := by
  exact gP_mul_polyJ_le f _ p le_rfl

/-- Monic polynomials of each degree `0..D` span `P_D`. -/
theorem gL_monic_combo (P : ℕ → K[X]) (D : ℕ) (hP : ∀ d ≤ D, (P d).Monic ∧ (P d).natDegree = d)
    (a : K[X]) (ha : a.natDegree ≤ D) : ∃ c : ℕ → K, a = ∑ d ∈ range (D + 1), C (c d) * P d := by
  induction D generalizing a with
  | zero =>
    refine ⟨fun _ => a.coeff 0, ?_⟩
    have h1 : P 0 = 1 := eq_one_of_monic_natDegree_zero (hP 0 le_rfl).1 (hP 0 le_rfl).2
    rw [sum_range_one, h1, mul_one]
    exact eq_C_of_natDegree_le_zero ha
  | succ D ih =>
    obtain ⟨hm, hd⟩ := hP (D + 1) le_rfl
    have h1 : (P (D + 1)).coeff (D + 1) = 1 := by
      have := hm.coeff_natDegree
      rwa [hd] at this
    have hdeg : (a - C (a.coeff (D + 1)) * P (D + 1)).natDegree ≤ D := by
      rw [natDegree_le_iff_coeff_eq_zero]
      intro N hN
      rw [coeff_sub, coeff_C_mul]
      rcases (show N = D + 1 ∨ D + 1 < N by omega) with h | h
      · subst h
        rw [h1]
        ring
      · rw [coeff_eq_zero_of_natDegree_lt (p := a) (by omega),
          coeff_eq_zero_of_natDegree_lt (p := P (D + 1)) (by omega)]
        ring
    obtain ⟨c, hc⟩ := ih (fun d hd => hP d (by omega)) _ hdeg
    refine ⟨Function.update c (D + 1) (a.coeff (D + 1)), ?_⟩
    rw [sum_range_succ, Function.update_self]
    have hs : ∑ d ∈ range (D + 1), C (Function.update c (D + 1) (a.coeff (D + 1)) d) * P d =
        ∑ d ∈ range (D + 1), C (c d) * P d :=
      sum_congr rfl fun d hd => by
        rw [Function.update_of_ne (by simp only [mem_range] at hd; omega)]
    rw [hs, ← hc]
    ring

/-- Rows with "top" stages: distinct tops, nonzero at the top, zero above it ⇒ linearly independent. -/
theorem gL_linIndep_of_top {ι : Type*} (v : ι → ℕ →₀ K) (t : ι → ℕ) (ht : Function.Injective t)
    (hne : ∀ k, v k (t k) ≠ 0) (hle : ∀ k, ∀ i ∈ (v k).support, i ≤ t k) : LinearIndependent K v := by
  classical
  rw [linearIndependent_iff']
  intro s g hg
  by_contra hcon
  push Not at hcon
  obtain ⟨i0, hi0s, hi0⟩ := hcon
  have hs' : (s.filter (fun i => g i ≠ 0)).Nonempty := ⟨i0, by simp [hi0s, hi0]⟩
  obtain ⟨k, hk, hkmax⟩ := (s.filter (fun i => g i ≠ 0)).exists_max_image t hs'
  rw [mem_filter] at hk
  have hval := congrArg (fun F => F (t k)) hg
  simp only [Finsupp.finsetSum_apply, Finsupp.smul_apply, smul_eq_mul, Finsupp.coe_zero,
    Pi.zero_apply] at hval
  rw [sum_eq_single k] at hval
  · exact mul_ne_zero hk.2 (hne k) hval
  · intro b hb hbk
    by_cases hgb : g b = 0
    · simp [hgb]
    · have hb' : t b ≤ t k := hkmax b (by simp [hb, hgb])
      have hlt : t b < t k := lt_of_le_of_ne hb' (fun h => hbk (ht h))
      have h0 : v b (t k) = 0 := by
        by_contra h
        have := hle b (t k) (Finsupp.mem_support_iff.mpr h)
        omega
      simp [h0]
  · intro h
    exact absurd hk.1 h

/-- `φ(y) = ε (C - y)⁻¹ 𝟙 = Σ_i ε_i/(c_i - y)` (PROOF line 55). -/
def gL_phi (c : ℕ → K) (ε : ℕ →₀ K) (y : K) : K := gL_pair (gL_scale ε (fun i => (c i - y)⁻¹)) (fun _ => 1)

theorem gP_phi_eq_sum (c : ℕ → K) (ε : ℕ →₀ K) (y : K) {U : Finset ℕ} (hU : ε.support ⊆ U) :
    gL_phi c ε y = ∑ i ∈ U, ε i * (c i - y)⁻¹ := by
  unfold gL_phi
  rw [gP_pair_eq_sum _ _ ((gP_scale_support _ _).trans hU)]
  simp [gP_scale_apply]

theorem gP_phi_congr {c c' : ℕ → K} (ε : ℕ →₀ K) (y : K) (h : ∀ i ∈ ε.support, c i = c' i) :
    gL_phi c ε y = gL_phi c' ε y := by
  rw [gP_phi_eq_sum c ε y subset_rfl, gP_phi_eq_sum c' ε y subset_rfl]
  exact sum_congr rfl fun i hi => by rw [h i hi]

/-- `φ` is not the zero function when `ε ≠ 0` and the nodes on its support are distinct: it vanishes at only
finitely many points. -/
theorem gL_phi_ne_zero_cofinite (c : ℕ → K) (ε : ℕ →₀ K) (hε : ε ≠ 0) (hinj : Set.InjOn c ↑ε.support) :
    ∃ B : Finset K, ∀ y ∉ B, gL_phi c ε y ≠ 0 := by
  classical
  obtain ⟨i0, hi0⟩ : ε.support.Nonempty := Finsupp.support_nonempty_iff.mpr hε
  let Q : K[X] := ∑ i ∈ ε.support, C (ε i) * ∏ k ∈ ε.support.erase i, (C (c k) - X)
  have hQ0 : Q.eval (c i0) ≠ 0 := by
    simp only [Q, eval_finsetSum, eval_mul, eval_C, eval_prod, eval_sub, eval_X]
    rw [sum_eq_single i0]
    · refine mul_ne_zero (Finsupp.mem_support_iff.mp hi0) ?_
      rw [prod_ne_zero_iff]
      intro k hk
      rw [sub_ne_zero]
      intro h
      exact (mem_erase.mp hk).1 (hinj (mem_erase.mp hk).2 hi0 h)
    · intro b _ hbi
      rw [prod_eq_zero (i := i0) (mem_erase.mpr ⟨Ne.symm hbi, hi0⟩) (sub_self _), mul_zero]
    · intro h
      exact absurd hi0 h
  have hQ : Q ≠ 0 := fun h => hQ0 (by rw [h, eval_zero])
  refine ⟨Q.roots.toFinset ∪ ε.support.image c, fun y hy => ?_⟩
  rw [mem_union, not_or, Multiset.mem_toFinset, mem_roots hQ, IsRoot.def] at hy
  obtain ⟨hyQ, hyc⟩ := hy
  have hne : ∀ i ∈ ε.support, c i - y ≠ 0 := fun i hi =>
    sub_ne_zero.mpr (fun h => hyc (mem_image.mpr ⟨i, hi, h⟩))
  intro h0
  apply hyQ
  rw [gP_phi_eq_sum c ε y subset_rfl] at h0
  have key : Q.eval y = (∑ i ∈ ε.support, ε i * (c i - y)⁻¹) * ∏ k ∈ ε.support, (c k - y) := by
    simp only [Q, eval_finsetSum, eval_mul, eval_C, eval_prod, eval_sub, eval_X, sum_mul]
    refine sum_congr rfl fun i hi => ?_
    rw [← mul_prod_erase ε.support (fun k => c k - y) hi, mul_assoc, ← mul_assoc ((c i - y)⁻¹),
      inv_mul_cancel₀ (hne i hi), one_mul]
  rw [key, h0, zero_mul]

/-- In an infinite field, an affine function with nonzero slope has one zero: all `θ` outside a finite set make
finitely many such functions nonzero at once. -/
theorem gL_exists_avoid_affine [Infinite K] (s : Finset ℕ) (z0 z1 : ℕ → K) (h1 : ∀ u ∈ s, z1 u ≠ 0)
    (B : Finset K) : ∃ θ : K, θ ∉ B ∧ ∀ u ∈ s, z0 u + θ * z1 u ≠ 0 := by
  classical
  obtain ⟨θ, hθ⟩ := Infinite.exists_notMem_finset (B ∪ s.image (fun u => -z0 u / z1 u))
  refine ⟨θ, fun h => hθ (mem_union_left _ h), fun u hu h => hθ (mem_union_right _ (mem_image.mpr ⟨u, hu, ?_⟩))⟩
  rw [div_eq_iff (h1 u hu)]
  linear_combination -h

/-- A generic combination `Σ_k θ^k R_k` of rows that cover a finite set of stages is nonzero on all of it. -/
theorem gL_exists_generic_combo [Infinite K] {ι : Type*} (s : Finset ι) (R : ι → ℕ →₀ K) (T : Finset ℕ)
    (hcov : ∀ v ∈ T, ∃ k ∈ s, R k v ≠ 0) :
    ∃ c : ι → K, ∀ v ∈ T, (∑ k ∈ s, c k • R k) v ≠ 0 := by
  classical
  induction s using Finset.induction_on generalizing T with
  | empty =>
    exact ⟨fun _ => 0, fun v hv => by
      obtain ⟨k, hk, _⟩ := hcov v hv
      simp at hk⟩
  | insert k s hks ih =>
    obtain ⟨c', hc'⟩ := ih (T.filter fun v => ∃ k' ∈ s, R k' v ≠ 0) (fun v hv => (mem_filter.mp hv).2)
    obtain ⟨l, hl⟩ := Infinite.exists_notMem_finset
      (insert 0 (T.image fun v => -(∑ k' ∈ s, c' k' • R k') v / R k v))
    refine ⟨Function.update c' k l, fun v hv => ?_⟩
    rw [sum_insert hks, Function.update_self]
    have hs : ∑ k' ∈ s, Function.update c' k l k' • R k' = ∑ k' ∈ s, c' k' • R k' :=
      sum_congr rfl fun k' hk' => by
        rw [Function.update_of_ne (show k' ≠ k from fun h => hks (h ▸ hk'))]
    rw [hs, Finsupp.add_apply, Finsupp.smul_apply, smul_eq_mul]
    have hl0 : l ≠ 0 := fun h => hl (h ▸ mem_insert_self _ _)
    by_cases hv' : ∃ k' ∈ s, R k' v ≠ 0
    · have hold := hc' v (mem_filter.mpr ⟨hv, hv'⟩)
      intro h
      by_cases hR : R k v = 0
      · rw [hR, mul_zero, zero_add] at h
        exact hold h
      · apply hl
        refine mem_insert_of_mem (mem_image.mpr ⟨v, hv, ?_⟩)
        rw [div_eq_iff hR]
        linear_combination -h
    · push Not at hv'
      have hold : (∑ k' ∈ s, c' k' • R k') v = 0 := by
        rw [Finsupp.finsetSum_apply]
        exact sum_eq_zero fun k' hk' => by simp [hv' k' hk']
      obtain ⟨k'', hk'', hR⟩ := hcov v hv
      rcases mem_insert.mp hk'' with h | h
      · rw [h] at hR
        rw [hold, add_zero]
        exact mul_ne_zero hl0 hR
      · exact absurd (hv' k'' h) hR

/-! ## The rows of a layer as functions of the start row -/

/-- PROOF line 55: `r_0 = ρ`, `z_{u+1} = P_{u+1} - r_u (C - x_{u+1})⁻¹ 𝟙`,
`r_{u+1} = z_{u+1} δ_{s0+u} + r_u (C - x_{u+1})⁻¹`. Relative labels `u = 1, …` (PROOF's `f_{n-1} + u`); stage
`s0 + u - 1`; `P u = ψ_n(p_u)`; `c` the nodes (with `c (s0 + u - 1) = x u`). Returns `(r_u, z_u)`. -/
def gL_layerRec (c : ℕ → K) (P x : ℕ → K) (s0 : ℕ) (ρ : ℕ →₀ K) : ℕ → (ℕ →₀ K) × K
  | 0 => (ρ, 0)
  | u + 1 =>
    let rr := gL_scale (gL_layerRec c P x s0 ρ u).1 (fun i => (c i - x (u + 1))⁻¹)
    let z := P (u + 1) - gL_pair rr (fun _ => 1)
    (z • Finsupp.single (s0 + u) 1 + rr, z)

/-- One step of the layer recursion, written with `gL_phi`. -/
theorem gP_rec_succ (c : ℕ → K) (P x : ℕ → K) (s0 : ℕ) (ρ : ℕ →₀ K) (u : ℕ) :
    gL_layerRec c P x s0 ρ (u + 1) =
      ((P (u + 1) - gL_phi c (gL_layerRec c P x s0 ρ u).1 (x (u + 1))) • Finsupp.single (s0 + u) 1 +
        gL_scale (gL_layerRec c P x s0 ρ u).1 (fun i => (c i - x (u + 1))⁻¹),
       P (u + 1) - gL_phi c (gL_layerRec c P x s0 ρ u).1 (x (u + 1))) := rfl

theorem gP_rec_zero (c : ℕ → K) (P x : ℕ → K) (s0 : ℕ) (ρ : ℕ →₀ K) :
    gL_layerRec c P x s0 ρ 0 = (ρ, 0) := rfl

/-- The recursion is affine in the start row: `rec(ρ + θ ε) = rec(ρ) + θ rec_0(ε)` (`rec_0`: with `P = 0`). -/
theorem gP_layerRec_affine (c : ℕ → K) (P x : ℕ → K) (s0 : ℕ) (ρ ε : ℕ →₀ K) (θ : K) (u : ℕ) :
    gL_layerRec c P x s0 (ρ + θ • ε) u =
      ((gL_layerRec c P x s0 ρ u).1 + θ • (gL_layerRec c 0 x s0 ε u).1,
       (gL_layerRec c P x s0 ρ u).2 + θ * (gL_layerRec c 0 x s0 ε u).2) := by
  induction u with
  | zero => simp [gP_rec_zero]
  | succ u ih =>
    simp only [gP_rec_succ]
    rw [ih]
    dsimp only
    simp only [gL_phi, gP_scale_add, gP_scale_smul, gP_pair_add, gP_pair_smul, Pi.zero_apply]
    refine Prod.ext ?_ ?_
    · ext i
      simp only [Finsupp.add_apply, Finsupp.smul_apply, smul_eq_mul]
      ring
    · dsimp only
      ring

/-- The rows of the recursion live on the support of the start row and the new stages. -/
theorem gP_layerRec_supp (c : ℕ → K) (P x : ℕ → K) (s0 : ℕ) (ρ : ℕ →₀ K) (u i : ℕ)
    (h : (gL_layerRec c P x s0 ρ u).1 i ≠ 0) : ρ i ≠ 0 ∨ (s0 ≤ i ∧ i < s0 + u) := by
  induction u with
  | zero => exact Or.inl h
  | succ u ih =>
    rw [gP_rec_succ] at h
    dsimp only at h
    simp only [Finsupp.add_apply, Finsupp.smul_apply, smul_eq_mul, Finsupp.single_apply,
      gP_scale_apply] at h
    by_cases hi : s0 + u = i
    · right
      omega
    · simp only [hi, ↓reduceIte, mul_zero, zero_add] at h
      rcases ih (left_ne_zero_of_mul h) with h' | h'
      · exact Or.inl h'
      · right
        omega

/-- One step of `φ` along the homogeneous recursion (partial fractions). -/
theorem gP_phi_step (c : ℕ → K) (r : ℕ →₀ K) {U : Finset ℕ} (hU : r.support ⊆ U) {j : ℕ} (hj : j ∈ U)
    (x y h : K) (hcj : c j = x) (hnode : ∀ i, r i ≠ 0 → c i ≠ x ∧ c i ≠ y) (hxy : x ≠ y) :
    gL_phi c (h • Finsupp.single j 1 + gL_scale r (fun i => (c i - x)⁻¹)) y =
      h * (x - y)⁻¹ + (gL_phi c r x - gL_phi c r y) / (x - y) := by
  classical
  have hU' : (h • Finsupp.single j 1 + gL_scale r (fun i => (c i - x)⁻¹)).support ⊆ U := by
    intro i hi
    rw [Finsupp.mem_support_iff] at hi
    by_contra hiU
    apply hi
    have hr : r i = 0 := Finsupp.notMem_support_iff.mp (fun h' => hiU (hU h'))
    have hji : j ≠ i := fun h' => hiU (h' ▸ hj)
    simp [hji, gP_scale_apply, hr]
  rw [gP_phi_eq_sum c _ y hU', gP_phi_eq_sum c r x hU, gP_phi_eq_sum c r y hU]
  simp only [Finsupp.add_apply, Finsupp.smul_apply, smul_eq_mul, Finsupp.single_apply, gP_scale_apply,
    add_mul, sum_add_distrib, mul_ite, mul_one, mul_zero, ite_mul, zero_mul, sum_ite_eq, hj, ↓reduceIte, hcj]
  congr 1
  rw [← sum_sub_distrib, sum_div]
  refine sum_congr rfl fun i _ => ?_
  by_cases hri : r i = 0
  · simp [hri]
  · obtain ⟨h1, h2⟩ := hnode i hri
    have h1' : c i - x ≠ 0 := sub_ne_zero.mpr h1
    have h2' : c i - y ≠ 0 := sub_ne_zero.mpr h2
    have h3 : x - y ≠ 0 := sub_ne_zero.mpr hxy
    field_simp
    ring

/-- Along the homogeneous recursion, `φ_u(y) = φ(y)/∏_{v ≤ u}(y - x_v)`. -/
theorem gP_hom_phi (c x : ℕ → K) (s0 k : ℕ) (ε : ℕ →₀ K)
    (hc : ∀ v < k, c (s0 + v) = x (v + 1))
    (hxε : ∀ u, 1 ≤ u → u ≤ k → ∀ i ∈ ε.support, c i ≠ x u)
    (hxx : ∀ u v, 1 ≤ u → u ≤ k → 1 ≤ v → v ≤ k → x u = x v → u = v) :
    ∀ u ≤ k, ∀ y : K, (∀ i ∈ ε.support, c i ≠ y) → (∀ v, 1 ≤ v → v ≤ u → x v ≠ y) →
      gL_phi c (gL_layerRec c 0 x s0 ε u).1 y = gL_phi c ε y / ∏ v ∈ Ioc 0 u, (y - x v) := by
  classical
  intro u
  induction u with
  | zero =>
    intro _ y _ _
    simp [gP_rec_zero]
  | succ u ih =>
    intro hu y hyε hyx
    have hsupp : ∀ w, w ≤ k →
        (gL_layerRec c 0 x s0 ε w).1.support ⊆ ε.support ∪ Ico s0 (s0 + k) := by
      intro w hw i hi
      rcases gP_layerRec_supp c 0 x s0 ε w i (Finsupp.mem_support_iff.mp hi) with h | h
      · exact mem_union_left _ (Finsupp.mem_support_iff.mpr h)
      · exact mem_union_right _ (mem_Ico.mpr ⟨h.1, by omega⟩)
    have hnode : ∀ i, (gL_layerRec c 0 x s0 ε u).1 i ≠ 0 → c i ≠ x (u + 1) ∧ c i ≠ y := by
      intro i hi
      rcases gP_layerRec_supp c 0 x s0 ε u i hi with h | h
      · have hm := Finsupp.mem_support_iff.mpr h
        exact ⟨hxε (u + 1) (by omega) hu i hm, hyε i hm⟩
      · have hci : c i = x (i - s0 + 1) := by
          have := hc (i - s0) (by omega)
          rwa [show s0 + (i - s0) = i by omega] at this
        rw [hci]
        refine ⟨fun h' => ?_, hyx _ (by omega) (by omega)⟩
        have := hxx _ _ (by omega) (by omega) (by omega) hu h'
        omega
    have hxy : x (u + 1) ≠ y := hyx (u + 1) (by omega) le_rfl
    rw [gP_rec_succ]
    dsimp only
    rw [Pi.zero_apply, zero_sub,
      gP_phi_step c _ (hsupp u (by omega)) (j := s0 + u)
        (mem_union_right _ (mem_Ico.mpr ⟨by omega, by omega⟩)) _ _ _ (hc u (by omega)) hnode hxy,
      ih (by omega) y hyε (fun v hv1 hv2 => hyx v hv1 (by omega)), prod_Ioc_succ_top (Nat.zero_le u),
      show y - x (u + 1) = -(x (u + 1) - y) by ring, mul_neg, div_neg, ← div_div]
    ring

/-- The homogeneous `z_{u+1} = -φ(x_{u+1})/∏_{v ≤ u}(x_{u+1} - x_v)`. -/
theorem gP_hom_z (c x : ℕ → K) (s0 k : ℕ) (ε : ℕ →₀ K)
    (hc : ∀ v < k, c (s0 + v) = x (v + 1))
    (hxε : ∀ u, 1 ≤ u → u ≤ k → ∀ i ∈ ε.support, c i ≠ x u)
    (hxx : ∀ u v, 1 ≤ u → u ≤ k → 1 ≤ v → v ≤ k → x u = x v → u = v) (u : ℕ) (hu : u + 1 ≤ k) :
    (gL_layerRec c 0 x s0 ε (u + 1)).2 = -(gL_phi c ε (x (u + 1)) / ∏ v ∈ Ioc 0 u, (x (u + 1) - x v)) := by
  rw [gP_rec_succ]
  dsimp only
  rw [Pi.zero_apply, zero_sub, gP_hom_phi c x s0 k ε hc hxε hxx u (by omega) (x (u + 1))
    (hxε (u + 1) (by omega) hu) (fun v hv1 hv2 h => by
      have := hxx v (u + 1) hv1 (by omega) (by omega) hu h
      omega)]

/-- **The θ-slope** (PROOF line 55–56): `z_u(ρ + θ ε) = z_u(ρ) - θ φ(x_u)/∏_{1 ≤ v < u}(x_u - x_v)`. -/
theorem gL_layer_slope (c : ℕ → K) (P x : ℕ → K) (s0 k : ℕ) (ρ ε : ℕ →₀ K) (θ : K)
    (hc : ∀ v < k, c (s0 + v) = x (v + 1)) (hε : ∀ i ∈ ε.support, i < s0)
    (hxε : ∀ u, 1 ≤ u → u ≤ k → ∀ i ∈ ε.support, c i ≠ x u)
    (hxx : ∀ u v, 1 ≤ u → u ≤ k → 1 ≤ v → v ≤ k → x u = x v → u = v)
    (u : ℕ) (hu1 : 1 ≤ u) (huk : u ≤ k) :
    (gL_layerRec c P x s0 (ρ + θ • ε) u).2 =
      (gL_layerRec c P x s0 ρ u).2 - θ * (gL_phi c ε (x u) / ∏ v ∈ Ico 1 u, (x u - x v)) := by
  obtain ⟨u', rfl⟩ : ∃ u', u = u' + 1 := ⟨u - 1, by omega⟩
  rw [gP_layerRec_affine]
  dsimp only
  rw [gP_hom_z c x s0 k ε hc hxε hxx u' huk]
  have hI : Ico 1 (u' + 1) = Ioc 0 u' := by
    ext v
    simp only [mem_Ico, mem_Ioc]
    omega
  rw [hI]
  ring

/-! ## The tableaux of a layer -/

/-- The tableaux of a layer: stage `M + t` is added at step `t + 1` (PROOF step 2 each time). -/
def gP_tabSeq (a : RK.Tab K) (M : ℕ) (ν : ℕ → Fnl K) (g m : ℕ → ℕ →₀ K) (x : ℕ → K) : ℕ → RK.Tab K
  | 0 => a
  | t + 1 => gL_stepTab (gP_tabSeq a M ν g m x t) (M + t) (ν (t + 1)) (g (t + 1)) (m (t + 1)) (x (t + 1))

theorem gP_tabSeq_agree (a : RK.Tab K) (M : ℕ) (ν : ℕ → Fnl K) (g m : ℕ → ℕ →₀ K) (x : ℕ → K)
    (t d : ℕ) : ∀ i k, k < i → i < M + t →
      gP_tabSeq a M ν g m x (t + d) i k = gP_tabSeq a M ν g m x t i k := by
  induction d with
  | zero => intro i k _ _; rfl
  | succ d ih =>
    intro i k hki hi
    show gL_stepTab (gP_tabSeq a M ν g m x (t + d)) (M + (t + d)) _ _ _ _ i k = _
    rw [gL_stepTab_agree _ _ _ _ _ _ i k hki (by omega), ih i k hki hi]

/-- **Core of one layer**, for fixed nodes `x`, start row `ρ` and rows `g`, assuming all `z ≠ 0`. Relative labels
`t = 1, …, n - f` (label `f + t`, stage `M + t - 1`); `c` are the nodes after the layer, `P t = ψ(p_{f+t})`. -/
theorem gP_layer_core (R : RowNotion K) {a : RK.Tab K} {M f n K' L : ℕ} {S : Finset ℕ}
    (ψ : Fnl K) (x : ℕ → K) (ρ : ℕ →₀ K) (g : ℕ → ℕ →₀ K) (c P y : ℕ → K)
    (hc1 : ∀ i < M, c i = RK.nodes a i) (hc2 : ∀ t, c (M + t) = x (f + t + 1))
    (hP : ∀ t, P t = gL_mulFn ψ (gL_layerPoly x (f + t) n) 1) (hy : ∀ t, y t = x (f + t))
    (hSM : ∀ i ∈ S, i < M) (hinj : Set.InjOn (RK.nodes a) ↑S) (hacc : ∀ i ∈ S, R.Acc a i L)
    (hfn : f < n) (hfK : f < K') (hLf : L ≤ f) (hfit : R.Fits K' L)
    (hxS : ∀ u, f < u → u ≤ n → ∀ i ∈ S, RK.nodes a i ≠ x u)
    (hxx : ∀ u v, f < u → u ≤ n → f < v → v ≤ n → x u = x v → u = v)
    (hρ : ρ.support ⊆ S) (hρr : R.IsRow a ρ f (gL_mulFn ψ (gL_layerPoly x f n)))
    (hgS : ∀ t, 1 ≤ t → t ≤ n - f → (g t).support ⊆ S)
    (hgr : ∀ t, 1 ≤ t → t ≤ n - f →
      R.IsRow a (g t) (min (f + t) K' - 1) (gL_jFn (gL_mulFn ψ (gL_layerPoly x (f + t) n))))
    (hz : ∀ t, 1 ≤ t → t ≤ n - f → (gL_layerRec c P y M ρ t).2 ≠ 0) :
    ∃ (a' : RK.Tab K) (r : ℕ → ℕ →₀ K),
      (∀ i k, k < i → i < M → a' i k = a i k) ∧
      (∀ u, f < u → u ≤ n → RK.nodes a' (M + (u - f - 1)) = x u) ∧
      Set.InjOn (RK.nodes a') ↑(S ∪ Ico M (M + (n - f))) ∧
      (∀ i ∈ Ico M (M + (n - f)), R.Acc a' i L) ∧
      (∀ u, f < u → u ≤ n →
        (r u).support ⊆ S ∪ Ico M (M + (u - f)) ∧
        R.IsRow a' (r u) (min u K') (gL_mulFn ψ (gL_layerPoly x u n)) ∧
        (∀ i ∈ Ico M (M + (u - f)), r u i ≠ 0)) := by
  classical
  obtain ⟨ν, hν⟩ : ∃ ν : ℕ → Fnl K, ν = fun t => gL_mulFn ψ (gL_layerPoly x (f + t) n) := ⟨_, rfl⟩
  obtain ⟨m, hm⟩ : ∃ m : ℕ → ℕ →₀ K, m = fun t => -(gL_layerRec c P y M ρ (t - 1)).1 := ⟨_, rfl⟩
  obtain ⟨A, hA⟩ : ∃ A : ℕ → RK.Tab K, A = gP_tabSeq a M ν g m y := ⟨_, rfl⟩
  have hA0 : A 0 = a := by rw [hA]; rfl
  have hAs : ∀ t, A (t + 1) = gL_stepTab (A t) (M + t) (ν (t + 1)) (g (t + 1)) (m (t + 1)) (y (t + 1)) := by
    intro t; rw [hA]; rfl
  have hmt : ∀ t, m (t + 1) = -(gL_layerRec c P y M ρ t).1 := by intro t; rw [hm]; rfl
  have hνt : ∀ t, ν t = gL_mulFn ψ (gL_layerPoly x (f + t) n) := by intro t; rw [hν]
  have hAagree : ∀ t d, ∀ i k, k < i → i < M + t → A (t + d) i k = A t i k := by
    intro t d; rw [hA]; exact gP_tabSeq_agree a M ν g m y t d
  have hAa : ∀ t, ∀ i k, k < i → i < M → A t i k = a i k := by
    intro t i k hki hi
    have := hAagree 0 t i k hki (by omega)
    rwa [Nat.zero_add, hA0] at this
  -- supports and nodes along the recursion
  have hsupp : ∀ t i, (gL_layerRec c P y M ρ t).1 i ≠ 0 → i ∈ S ∨ (M ≤ i ∧ i < M + t) := by
    intro t i hi
    rcases gP_layerRec_supp c P y M ρ t i hi with h | h
    · exact Or.inl (hρ (Finsupp.mem_support_iff.mpr h))
    · exact Or.inr h
  have hcnew : ∀ i, M ≤ i → c i = x (f + (i - M) + 1) := by
    intro i hi
    have := hc2 (i - M)
    rwa [show M + (i - M) = i by omega] at this
  -- the nodes on the support of row `t` differ from the node of label `f + t'`, `t < t'`
  have hdist : ∀ t t', t < t' → t' ≤ n - f → ∀ i, (gL_layerRec c P y M ρ t).1 i ≠ 0 → c i ≠ x (f + t') := by
    intro t t' htt' ht' i hi
    rcases hsupp t i hi with h | h
    · rw [hc1 i (hSM i h)]
      exact hxS (f + t') (by omega) (by omega) i h
    · rw [hcnew i h.1]
      intro h'
      have := hxx _ _ (by omega) (by omega) (by omega) (by omega) h'
      omega
  -- nonzero entries
  have hnz : ∀ t, t ≤ n - f → ∀ i ∈ Ico M (M + t), (gL_layerRec c P y M ρ t).1 i ≠ 0 := by
    intro t
    induction t with
    | zero => intro _ i hi; simp at hi
    | succ t ih =>
      intro ht i hi
      have hzt := hz (t + 1) (by omega) ht
      rw [gP_rec_succ] at hzt ⊢
      dsimp only at hzt ⊢
      simp only [Finsupp.add_apply, Finsupp.smul_apply, smul_eq_mul, Finsupp.single_apply, gP_scale_apply]
      rw [mem_Ico] at hi
      by_cases hi' : M + t = i
      · have h0 : (gL_layerRec c P y M ρ t).1 i = 0 := by
          by_contra h
          rcases hsupp t i h with h1 | h1
          · have := hSM i h1; omega
          · omega
        simp only [hi', ↓reduceIte, mul_one, h0, zero_mul, add_zero]
        exact hzt
      · simp only [hi', ↓reduceIte, mul_zero, zero_add]
        have hne := ih (by omega) i (mem_Ico.mpr ⟨hi.1, by omega⟩)
        refine mul_ne_zero hne (inv_ne_zero (sub_ne_zero.mpr ?_))
        rw [hy]
        exact hdist t (t + 1) (by omega) ht i hne
  -- the main induction over the stages of the layer
  have hmain : ∀ t, t ≤ n - f →
      (∀ i < M + t, RK.nodes (A t) i = c i) ∧
      R.IsRow (A t) (gL_layerRec c P y M ρ t).1 (min (f + t) K') (ν t) ∧
      (∀ i ∈ S ∪ Ico M (M + t), R.Acc (A t) i L) := by
    intro t
    induction t with
    | zero =>
      intro _
      refine ⟨fun i hi => ?_, ?_, fun i hi => ?_⟩
      · rw [hA0, hc1 i (by omega)]
      · rw [hA0, hνt, Nat.add_zero, min_eq_left hfK.le]
        exact hρr
      · rw [hA0]
        rcases mem_union.mp hi with h | h
        · exact hacc i h
        · simp at h
    | succ t ih =>
      intro ht
      obtain ⟨ihn, ihr, iha⟩ := ih (by omega)
      have hj1 : 1 ≤ min (f + (t + 1)) K' := by omega
      have hLj : L ≤ min (f + (t + 1)) K' := by omega
      have hfitj : R.Fits (min (f + (t + 1)) K') L := R.fits_mono (by omega) hfit
      have hgN : ∀ i ∈ (g (t + 1)).support, i < M + t := fun i hi =>
        lt_of_lt_of_le (hSM i (hgS (t + 1) (by omega) ht hi)) (by omega)
      have hmN : ∀ i ∈ (m (t + 1)).support, i < M + t := by
        intro i hi
        rw [hmt, Finsupp.support_neg] at hi
        rcases hsupp t i (Finsupp.mem_support_iff.mp hi) with h | h
        · have := hSM i h; omega
        · omega
      have hmx : ∀ i ∈ (m (t + 1)).support, RK.nodes (A t) i ≠ y (t + 1) := by
        intro i hi
        have hi' := hmN i hi
        rw [hmt, Finsupp.support_neg] at hi
        rw [ihn i hi', hy]
        exact hdist t (t + 1) (by omega) ht i (Finsupp.mem_support_iff.mp hi)
      have hmacc : ∀ i ∈ (m (t + 1)).support, R.Acc (A t) i L := by
        intro i hi
        have hi' := hmN i hi
        rw [hmt, Finsupp.support_neg] at hi
        apply iha
        rcases hsupp t i (Finsupp.mem_support_iff.mp hi) with h | h
        · exact mem_union_left _ h
        · exact mem_union_right _ (mem_Ico.mpr h)
      have hgr' : R.IsRow (A t) (g (t + 1)) (min (f + (t + 1)) K' - 1) (gL_jFn (ν (t + 1))) := by
        rw [hνt]
        exact R.congr_tab (N := M) (fun i k hki hi => hAa t i k hki hi)
          (fun i hi => hSM i (hgS (t + 1) (by omega) ht hi)) (hgr (t + 1) (by omega) ht)
      have hmr : R.IsRow (A t) (m (t + 1)) (min (f + (t + 1)) K' - 1)
          (gL_shiftFn (ν (t + 1)) (y (t + 1))) := by
        have h1 := R.mono (show min (f + (t + 1)) K' - 1 ≤ min (f + t) K' by omega) (R.smul (-1) ihr)
        rw [neg_one_smul, ← hmt] at h1
        refine R.congr_fn (fun F _ => ?_) h1
        have hpred := gL_layerPoly_pred x (i := f + (t + 1)) (n := n) (by omega) (by omega)
        rw [show f + (t + 1) - 1 = f + t by omega] at hpred
        simp only [hνt, hy, gL_shiftFn, gL_mulFn, LinearMap.neg_apply, LinearMap.smul_apply,
          LinearMap.comp_apply, LinearMap.mulLeft_apply, smul_eq_mul, hpred]
        rw [mul_assoc]
        ring
      have hresolv : gL_resolv (A t) (m (t + 1)) (y (t + 1)) =
          -gL_scale (gL_layerRec c P y M ρ t).1 (fun i => (c i - y (t + 1))⁻¹) := by
        ext i
        simp only [gL_resolv, hmt, gP_scale_apply, Finsupp.neg_apply, neg_mul]
        by_cases h : (gL_layerRec c P y M ρ t).1 i = 0
        · simp [h]
        · have hi : i ∈ (m (t + 1)).support := by
            rw [hmt, Finsupp.support_neg]; exact Finsupp.mem_support_iff.mpr h
          rw [ihn i (hmN i hi)]
      have hZ : gL_stepZ (A t) (ν (t + 1)) (m (t + 1)) (y (t + 1)) = (gL_layerRec c P y M ρ (t + 1)).2 := by
        rw [gP_rec_succ]
        dsimp only
        rw [gL_stepZ, hresolv, gP_pair_neg, hP, hνt, sub_eq_add_neg]
        rfl
      have hz' : gL_stepZ (A t) (ν (t + 1)) (m (t + 1)) (y (t + 1)) ≠ 0 := by
        rw [hZ]; exact hz (t + 1) (by omega) ht
      have hRow : gL_stepRow (A t) (M + t) (ν (t + 1)) (m (t + 1)) (y (t + 1)) =
          (gL_layerRec c P y M ρ (t + 1)).1 := by
        rw [gL_stepRow, hresolv, sub_neg_eq_add, hZ, gP_rec_succ]
      obtain ⟨hrow', hacc'⟩ := R.add_stage (N := M + t) hj1 hLj hfitj hgN hmN hmx hmacc hgr' hmr hz'
      rw [← hAs, hRow] at hrow'
      rw [← hAs] at hacc'
      have hagree1 : ∀ i k, k < i → i < M + t → A (t + 1) i k = A t i k := fun i k hki hi =>
        hAagree t 1 i k hki hi
      refine ⟨fun i hi => ?_, hrow', fun i hi => ?_⟩
      · by_cases hit : i < M + t
        · rw [gP_nodes_congr (fun k hk => hagree1 i k hk hit), ihn i hit]
        · have hi' : i = M + t := by omega
          subst hi'
          rw [hAs, gL_nodes_stepTab R hj1 hgN hmN hmx hgr' hmr hz', hy, hc2]
          exact congrArg x (by omega)
      · by_cases hit : i < M + t
        · refine R.acc_congr hagree1 hit (iha i ?_)
          rcases mem_union.mp hi with h | h
          · exact mem_union_left _ h
          · exact mem_union_right _ (mem_Ico.mpr ⟨(mem_Ico.mp h).1, hit⟩)
        · have hi' : i = M + t := by
            rcases mem_union.mp hi with h | h
            · have := hSM i h; omega
            · have := (mem_Ico.mp h).2; omega
          rw [hi']
          exact hacc'
  -- conclusions
  obtain ⟨hn, hr, ha⟩ := hmain (n - f) le_rfl
  refine ⟨A (n - f), fun u => (gL_layerRec c P y M ρ (u - f)).1, fun i k hki hi => hAa _ i k hki hi,
    fun u hu1 hu2 => ?_, ?_, fun i hi => ha i (mem_union_right _ hi), fun u hu1 hu2 => ⟨?_, ?_, ?_⟩⟩
  · rw [hn _ (by omega), hcnew _ (by omega)]
    congr 1
    omega
  · intro i hi j hj hij
    simp only [coe_union, Set.mem_union, mem_coe, coe_Ico, Set.mem_Ico] at hi hj
    have hci : ∀ i, (i ∈ S ∨ M ≤ i ∧ i < M + (n - f)) → RK.nodes (A (n - f)) i = c i := by
      intro i hi
      rcases hi with h | h
      · exact hn i (by have := hSM i h; omega)
      · exact hn i h.2
    rw [hci i hi, hci j hj] at hij
    rcases hi with hi | hi <;> rcases hj with hj | hj
    · rw [hc1 i (hSM i hi), hc1 j (hSM j hj)] at hij
      exact hinj hi hj hij
    · rw [hc1 i (hSM i hi), hcnew j hj.1] at hij
      exact absurd hij (hxS _ (by omega) (by omega) i hi)
    · rw [hcnew i hi.1, hc1 j (hSM j hj)] at hij
      exact absurd hij.symm (hxS _ (by omega) (by omega) j hj)
    · rw [hcnew i hi.1, hcnew j hj.1] at hij
      have := hxx _ _ (by omega) (by omega) (by omega) (by omega) hij
      omega
  · intro i hi
    rcases hsupp (u - f) i (Finsupp.mem_support_iff.mp hi) with h | h
    · exact mem_union_left _ h
    · exact mem_union_right _ (mem_Ico.mpr h)
  · obtain ⟨_, hr', _⟩ := hmain (u - f) (by omega)
    obtain ⟨d, hd⟩ : ∃ d, n - f = (u - f) + d := ⟨n - f - (u - f), by omega⟩
    have hr'' := R.congr_tab (N := M + (u - f)) (a' := A (n - f))
      (fun i k hki hi => by rw [hd]; exact hAagree (u - f) d i k hki hi)
      (fun i hi => by
        rcases hsupp (u - f) i (Finsupp.mem_support_iff.mp hi) with h | h
        · have := hSM i h; omega
        · omega) hr'
    rw [hνt, show f + (u - f) = u by omega] at hr''
    exact hr''
  · exact hnz (u - f) (by omega)

/-! ## Adding a layer (PROOF step 3, "For n = q+1, …, h' add layer n", and "z ≠ 0 in layer n") -/

/-- **One layer.** On a system whose front is `f` on `S` (FrontA), with a null row at `f` if `f ≥ 1` (FrontC) and
`ψ(t) ≠ 0` if `f = 0` (then the start row is `ψ(t - x_1) δ_0`, so `0 ∈ S` is needed), add the stages `f+1, …, n` (global stages `M, …, M + n - f - 1`) with new distinct nodes
`x_u` outside `Avoid`, orders `min(u, K')` and functionals `ψ p_u`, `p_u = ∏_{u < v ≤ n}(t - x_v)`. The rows `g`
for the functionals `ψ p_i J`, `i ≥ f + 2`, are supplied by `hg` (from the earlier layers, PROOF line 49). -/
theorem gL_layer [CharZero K] (R : RowNotion K) {a : RK.Tab K} {M f n K' L : ℕ} {S : Finset ℕ}
    (ψ : Fnl K) (Avoid : Finset K)
    (hS0 : 0 ∈ S) (hSM : ∀ i ∈ S, i < M) (hinj : Set.InjOn (RK.nodes a) ↑S) (hacc : ∀ i ∈ S, R.Acc a i L)
    (hfn : f < n) (hfK : f < K') (hLf : L ≤ f) (hfit : R.Fits K' L)
    (hA : FrontA R a S f) (hC : 1 ≤ f → FrontC R a S f) (h0 : f = 0 → n = 1 ∧ ψ X ≠ 0)
    (hg : ∀ x : ℕ → K, ∀ i, f + 1 < i → i ≤ n → ∃ g : ℕ →₀ K, g.support ⊆ S ∧
      R.IsRow a g (min i K' - 1) (gL_jFn (gL_mulFn ψ (gL_layerPoly x i n)))) :
    ∃ (a' : RK.Tab K) (x : ℕ → K) (r : ℕ → ℕ →₀ K),
      (∀ i k, k < i → i < M → a' i k = a i k) ∧
      (∀ u, f < u → u ≤ n → RK.nodes a' (M + (u - f - 1)) = x u) ∧
      Set.InjOn (RK.nodes a') ↑(S ∪ Ico M (M + (n - f))) ∧
      (∀ u, f < u → u ≤ n → x u ∉ Avoid) ∧
      (∀ i ∈ Ico M (M + (n - f)), R.Acc a' i L) ∧
      (∀ u, f < u → u ≤ n →
        (r u).support ⊆ S ∪ Ico M (M + (u - f)) ∧
        R.IsRow a' (r u) (min u K') (gL_mulFn ψ (gL_layerPoly x u n)) ∧
        (∀ i ∈ Ico M (M + (u - f)), r u i ≠ 0)) := by
  classical
  have hM : 0 < M := hSM 0 hS0
  -- (1) the null row `ε` (zero if `f = 0`)
  obtain ⟨ε, hεS, hεr, hε0⟩ : ∃ ε : ℕ →₀ K, ε.support ⊆ S ∧ R.IsRow a ε f 0 ∧ (1 ≤ f → ε ≠ 0) := by
    by_cases hf : 1 ≤ f
    · obtain ⟨ε, hne, hS, hr⟩ := hC hf
      exact ⟨ε, hS, hr, fun _ => hne⟩
    · exact ⟨0, by simp, R.zero a f, fun h => absurd h hf⟩
  -- (2) the finitely many zeros of `φ`
  obtain ⟨Bφ, hBφ⟩ : ∃ B : Finset K, 1 ≤ f → ∀ y ∉ B, gL_phi (RK.nodes a) ε y ≠ 0 := by
    by_cases hf : 1 ≤ f
    · obtain ⟨B, hB⟩ := gL_phi_ne_zero_cofinite (RK.nodes a) ε (hε0 hf)
        (hinj.mono (by exact_mod_cast hεS))
      exact ⟨B, fun _ => hB⟩
    · exact ⟨∅, fun h => absurd h hf⟩
  -- (3) the nodes: distinct naturals outside a finite set
  obtain ⟨N0, hN0⟩ : ∃ N0 : ℕ, ∀ m : ℕ, N0 ≤ m → ((m : ℕ) : K) ∉ Avoid ∪ S.image (RK.nodes a) ∪ Bφ := by
    obtain ⟨b, hb⟩ := (Set.Finite.preimage (Nat.cast_injective (R := K)).injOn
      (Avoid ∪ S.image (RK.nodes a) ∪ Bφ).finite_toSet).bddAbove
    refine ⟨b + 1, fun m hm hmB => ?_⟩
    have := hb (show m ∈ (Nat.cast ⁻¹' ((Avoid ∪ S.image (RK.nodes a) ∪ Bφ : Finset K) : Set K)) from hmB)
    omega
  obtain ⟨x, hx⟩ : ∃ x : ℕ → K, x = fun u => ((N0 + u : ℕ) : K) := ⟨_, rfl⟩
  have hxBad : ∀ u, x u ∉ Avoid ∪ S.image (RK.nodes a) ∪ Bφ := fun u => by
    rw [hx]; exact hN0 _ (by omega)
  have hxinj : ∀ u v, x u = x v → u = v := fun u v h => by
    rw [hx] at h
    have := Nat.cast_injective (R := K) h
    omega
  have hxA : ∀ u, x u ∉ Avoid := fun u h => hxBad u (mem_union_left _ (mem_union_left _ h))
  have hxS : ∀ u, ∀ i ∈ S, RK.nodes a i ≠ x u := fun u i hi h =>
    hxBad u (mem_union_left _ (mem_union_right _ (mem_image.mpr ⟨i, hi, h⟩)))
  have hxφ : 1 ≤ f → ∀ u, gL_phi (RK.nodes a) ε (x u) ≠ 0 := fun hf u =>
    hBφ hf _ (fun h => hxBad u (mem_union_right _ h))
  -- (4) the rows `g`
  have hg' : ∀ t, 1 ≤ t → t ≤ n - f → ∃ g : ℕ →₀ K, g.support ⊆ S ∧
      R.IsRow a g (min (f + t) K' - 1) (gL_jFn (gL_mulFn ψ (gL_layerPoly x (f + t) n))) := by
    intro t ht1 htn
    by_cases ht : t = 1
    · subst ht
      obtain ⟨g, hgS, hgr⟩ := hA (gL_jFn (gL_mulFn ψ (gL_layerPoly x (f + 1) n)))
      exact ⟨g, hgS, R.mono (by omega) hgr⟩
    · exact hg x (f + t) (by omega) (by omega)
  choose! g hgS hgr using hg'
  -- (5) the start row `ρ0`
  obtain ⟨ρ0, hρ0S, hρ0r, hρ00⟩ : ∃ ρ0 : ℕ →₀ K, ρ0.support ⊆ S ∧
      R.IsRow a ρ0 f (gL_mulFn ψ (gL_layerPoly x f n)) ∧
      (f = 0 → ρ0 = ψ (X - C (x 1)) • Finsupp.single 0 1) := by
    by_cases hf : f = 0
    · obtain ⟨hn1, _⟩ := h0 hf
      subst hf hn1
      refine ⟨ψ (X - C (x 1)) • Finsupp.single 0 1, ?_, ?_, fun _ => rfl⟩
      · intro i hi
        have := Finsupp.support_single_subset (Finsupp.support_smul hi)
        rw [mem_singleton] at this
        rw [this]; exact hS0
      · refine R.congr_fn (fun F hF => ?_) (R.smul (ψ (X - C (x 1))) (R.delta a 0))
        have hp : gL_layerPoly x 0 1 = X - C (x 1) := by
          simp [gL_layerPoly]
        rw [eq_C_of_natDegree_le_zero hF]
        simp only [LinearMap.smul_apply, gL_evalFn, Polynomial.leval_apply, eval_C, smul_eq_mul,
          gL_mulFn, LinearMap.comp_apply, LinearMap.mulLeft_apply, hp]
        rw [mul_comm (X - C (x 1)), C_mul', map_smul, smul_eq_mul, mul_comm]
    · obtain ⟨ρ0, hS, hr⟩ := hA (gL_mulFn ψ (gL_layerPoly x f n))
      exact ⟨ρ0, hS, hr, fun h => absurd h hf⟩
  -- the data of the layer recursion
  obtain ⟨c, hc⟩ : ∃ c : ℕ → K, c = fun i => if M ≤ i then x (f + (i - M) + 1) else RK.nodes a i :=
    ⟨_, rfl⟩
  have hc1 : ∀ i < M, c i = RK.nodes a i := fun i hi => by rw [hc]; simp [show ¬ M ≤ i by omega]
  have hc2 : ∀ t, c (M + t) = x (f + t + 1) := fun t => by rw [hc]; simp
  have hcS : ∀ i ∈ ε.support, c i = RK.nodes a i := fun i hi => hc1 i (hSM i (hεS hi))
  -- (6) θ with all `z ≠ 0`
  obtain ⟨θ, hθ⟩ : ∃ θ : K, ∀ t, 1 ≤ t → t ≤ n - f →
      (gL_layerRec c (fun t => gL_mulFn ψ (gL_layerPoly x (f + t) n) 1) (fun t => x (f + t)) M
        (ρ0 + θ • ε) t).2 ≠ 0 := by
    by_cases hf : 1 ≤ f
    · have hslope : ∀ t, 1 ≤ t → t ≤ n - f → ∀ θ : K,
          (gL_layerRec c (fun t => gL_mulFn ψ (gL_layerPoly x (f + t) n) 1) (fun t => x (f + t)) M
            (ρ0 + θ • ε) t).2 =
          (gL_layerRec c (fun t => gL_mulFn ψ (gL_layerPoly x (f + t) n) 1) (fun t => x (f + t)) M
            ρ0 t).2 - θ * (gL_phi c ε (x (f + t)) / ∏ v ∈ Ico 1 t, (x (f + t) - x (f + v))) := by
        intro t ht1 ht2 θ
        refine gL_layer_slope c _ (fun t => x (f + t)) M (n - f) ρ0 ε θ (fun v hv => ?_)
          (fun i hi => hSM i (hεS hi)) (fun u hu1 hu2 i hi => ?_) (fun u v hu1 hu2 hv1 hv2 h => ?_) t ht1 ht2
        · rw [hc2]
          exact congrArg x (by omega)
        · rw [hcS i hi]
          exact hxS _ i (hεS hi)
        · have := hxinj _ _ h
          omega
      obtain ⟨θ, -, hθ⟩ := gL_exists_avoid_affine (Icc 1 (n - f))
        (fun t => (gL_layerRec c (fun t => gL_mulFn ψ (gL_layerPoly x (f + t) n) 1) (fun t => x (f + t)) M
          ρ0 t).2)
        (fun t => -(gL_phi c ε (x (f + t)) / ∏ v ∈ Ico 1 t, (x (f + t) - x (f + v))))
        (fun t ht => by
          rw [mem_Icc] at ht
          refine neg_ne_zero.mpr (div_ne_zero ?_ ?_)
          · rw [gP_phi_congr ε _ hcS]
            exact hxφ hf _
          · rw [prod_ne_zero_iff]
            intro v hv
            rw [mem_Ico] at hv
            refine sub_ne_zero.mpr (fun h => ?_)
            have := hxinj _ _ h
            omega) ∅
      refine ⟨θ, fun t ht1 ht2 => ?_⟩
      rw [hslope t ht1 ht2 θ]
      have := hθ t (mem_Icc.mpr ⟨ht1, ht2⟩)
      rw [sub_eq_add_neg, ← mul_neg]
      exact this
    · have hf0 : f = 0 := by omega
      obtain ⟨hn1, hψ⟩ := h0 hf0
      refine ⟨0, fun t ht1 ht2 => ?_⟩
      have ht : t = 1 := by omega
      subst ht
      rw [zero_smul, add_zero, gP_rec_succ]
      dsimp only
      rw [gP_rec_zero, hρ00 hf0]
      subst hf0 hn1
      have hx1 : x 1 ≠ 0 := by
        have := hxS 1 0 hS0
        rw [gP_nodes_zero] at this
        exact Ne.symm this
      have hφ : gL_phi c (ψ (X - C (x 1)) • Finsupp.single 0 1) (x (0 + 1)) =
          ψ (X - C (x 1)) * (0 - x 1)⁻¹ := by
        rw [gP_phi_eq_sum c _ _ (U := {0}) (Finsupp.support_smul.trans Finsupp.support_single_subset),
          sum_singleton, hc1 0 hM, gP_nodes_zero]
        simp
      have hp : gL_layerPoly x (0 + 1) 1 = 1 := by simp [gL_layerPoly]
      have hψC : ψ (C (x 1)) = x 1 * ψ 1 := by
        rw [← mul_one (C (x 1)), C_mul', map_smul, smul_eq_mul]
      rw [hφ, gL_mulFn, LinearMap.comp_apply, LinearMap.mulLeft_apply, hp, mul_one, map_sub, hψC]
      have : ψ 1 - (ψ X - x 1 * ψ 1) * (0 - x 1)⁻¹ = ψ X / x 1 := by
        field_simp
        ring
      rw [this]
      exact div_ne_zero hψ hx1
  -- (7) the layer
  have hρS : (ρ0 + θ • ε).support ⊆ S := fun i hi => by
    rcases mem_union.mp (Finsupp.support_add hi) with h | h
    · exact hρ0S h
    · exact hεS (Finsupp.support_smul h)
  have hρr : R.IsRow a (ρ0 + θ • ε) f (gL_mulFn ψ (gL_layerPoly x f n)) := by
    have := R.add hρ0r (R.smul θ hεr)
    rwa [smul_zero, add_zero] at this
  obtain ⟨a', r, h1, h2, h3, h4, h5⟩ := gP_layer_core R ψ x (ρ0 + θ • ε) g c
    (fun t => gL_mulFn ψ (gL_layerPoly x (f + t) n) 1) (fun t => x (f + t)) hc1 hc2 (fun _ => rfl)
    (fun _ => rfl) hSM hinj hacc hfn hfK hLf hfit (fun u _ _ => hxS u) (fun u v _ _ _ _ h => hxinj u v h)
    hρS hρr hgS hgr hθ
  exact ⟨a', x, r, h1, h2, h3, fun u _ _ => hxA u, h4, h5⟩

/-! ## A free stage (PROOF line 52; ORDINARY lines 10–16) -/

/-- **Free stage of order `f`.** Given any row `m'` of order `f - 1` on `S` (for (b): a generic one; for step 3':
`m' = 0`), add one stage `M` with a new node outside `Avoid`. Its row `r` has order `f`, is nonzero at `M` and
exactly where `m'` is on `S`, and the difference with an older row of the same functional is a null row (c). -/
theorem gL_free_stage (R : RowNotion K) [Infinite K] {a : RK.Tab K} {M f L : ℕ} {S : Finset ℕ} (Avoid : Finset K)
    (hSM : ∀ i ∈ S, i < M) (hinj : Set.InjOn (RK.nodes a) ↑S) (hacc : ∀ i ∈ S, R.Acc a i L)
    (hf : 1 ≤ f) (hLf : L ≤ f) (hfit : R.Fits f L) (hA : FrontA R a S f)
    (m' : ℕ →₀ K) (μ : Fnl K) (hm' : m'.support ⊆ S) (hm'r : R.IsRow a m' (f - 1) μ) :
    ∃ a' : RK.Tab K,
      (∀ i k, k < i → i < M → a' i k = a i k) ∧
      RK.nodes a' M ∉ Avoid ∧ (∀ i ∈ S, RK.nodes a' M ≠ RK.nodes a i) ∧ R.Acc a' M L ∧
      (∃ (r : ℕ →₀ K) (ν : Fnl K), r.support ⊆ insert M S ∧ R.IsRow a' r f ν ∧ r M ≠ 0 ∧
        ∀ i ∈ S, (r i ≠ 0 ↔ m' i ≠ 0)) ∧
      FrontC R a' (insert M S) f := by
  classical
  -- (1) the node
  obtain ⟨x, hx⟩ := Infinite.exists_notMem_finset (Avoid ∪ S.image (RK.nodes a))
  have hxA : x ∉ Avoid := fun h => hx (mem_union_left _ h)
  have hxS : ∀ i ∈ S, RK.nodes a i ≠ x := fun i hi h => hx (mem_union_right _ (mem_image.mpr ⟨i, hi, h⟩))
  -- (2) the functional `ν'(F) = β F(x) - μ(F /ₘ (t - x))`
  let D : K[X] →ₗ[K] K[X] :=
    { toFun := fun F => F /ₘ (X - C x)
      map_add' := fun F G => add_divByMonic F G
      map_smul' := fun c F => smul_divByMonic c F }
  obtain ⟨β, hβ⟩ : ∃ β : K, β = 1 - gL_pair (gL_resolv a m' x) (fun _ => 1) := ⟨_, rfl⟩
  obtain ⟨ν', hν'⟩ : ∃ ν' : Fnl K, ν' = β • gL_evalFn x - μ.comp D := ⟨_, rfl⟩
  have hν'1 : ν' 1 = β := by
    have h1 : (1 : K[X]) /ₘ (X - C x) = 0 :=
      (divByMonic_eq_zero_iff (monic_X_sub_C x)).mpr (by rw [degree_one, degree_X_sub_C]; exact zero_lt_one)
    rw [hν']
    simp [D, gL_evalFn, h1]
  have hshift : ∀ F, gL_shiftFn ν' x F = μ F := by
    intro F
    rw [hν']
    simp [gL_shiftFn, gL_mulFn, D, gL_evalFn, mul_divByMonic_cancel_left F (monic_X_sub_C x)]
  have hm'r' : R.IsRow a m' (f - 1) (gL_shiftFn ν' x) := R.congr_fn (fun F _ => (hshift F).symm) hm'r
  -- (3) the row `g`
  obtain ⟨g, hgS, hgr⟩ := hA (gL_jFn ν')
  have hgr' : R.IsRow a g (f - 1) (gL_jFn ν') := R.mono (by omega) hgr
  -- (4) `z = 1`
  have hz : gL_stepZ a ν' m' x = 1 := by
    unfold gL_stepZ
    rw [hν'1, hβ]
    ring
  have hz0 : gL_stepZ a ν' m' x ≠ 0 := by rw [hz]; exact one_ne_zero
  have hgN : ∀ i ∈ g.support, i < M := fun i hi => hSM i (hgS hi)
  have hmN : ∀ i ∈ m'.support, i < M := fun i hi => hSM i (hm' hi)
  have hmx : ∀ i ∈ m'.support, RK.nodes a i ≠ x := fun i hi => hxS i (hm' hi)
  have hmacc : ∀ i ∈ m'.support, R.Acc a i L := fun i hi => hacc i (hm' hi)
  -- (5) the stage
  obtain ⟨hrow, hacc'⟩ := R.add_stage (N := M) hf hLf hfit hgN hmN hmx hmacc hgr' hm'r' hz0
  have hagree := gL_stepTab_agree a M ν' g m' x
  have hnode : RK.nodes (gL_stepTab a M ν' g m' x) M = x :=
    gL_nodes_stepTab R hf hgN hmN hmx hgr' hm'r' hz0
  have hrM : gL_stepRow a M ν' m' x M = 1 := by
    rw [gL_stepRow_apply a M ν' m' x hmN]
    simp only [↓reduceIte, hz]
  have hrS : ∀ i ∈ S, gL_stepRow a M ν' m' x i = -(m' i * (RK.nodes a i - x)⁻¹) := by
    intro i hi
    have hiM : i ≠ M := by have := hSM i hi; omega
    rw [gL_stepRow_apply a M ν' m' x hmN]
    simp only [hiM, ↓reduceIte]
  have hrsupp : (gL_stepRow a M ν' m' x).support ⊆ insert M S := by
    intro i hi
    rw [Finsupp.mem_support_iff, gL_stepRow_apply a M ν' m' x hmN] at hi
    by_cases him : i = M
    · exact mem_insert.mpr (Or.inl him)
    · simp only [him, ↓reduceIte] at hi
      refine mem_insert_of_mem (hm' (Finsupp.mem_support_iff.mpr ?_))
      intro h0
      apply hi
      rw [h0, zero_mul, neg_zero]
  refine ⟨gL_stepTab a M ν' g m' x, hagree, by rw [hnode]; exact hxA,
    fun i hi => by rw [hnode]; exact (hxS i hi).symm, hacc',
    ⟨gL_stepRow a M ν' m' x, ν', hrsupp, hrow, by rw [hrM]; exact one_ne_zero, fun i hi => ?_⟩, ?_⟩
  · rw [hrS i hi, neg_ne_zero]
    constructor
    · intro h h0
      exact h (by rw [h0, zero_mul])
    · intro h
      exact mul_ne_zero h (inv_ne_zero (sub_ne_zero.mpr (hxS i hi)))
  · -- (6) the null row: the new row minus an older row with the same functional
    obtain ⟨r0, hr0S, hr0⟩ := hA ν'
    have hr0' : R.IsRow (gL_stepTab a M ν' g m' x) r0 f ν' :=
      R.congr_tab hagree (fun i hi => hSM i (hr0S hi)) hr0
    have hr0M : r0 M = 0 := by
      by_contra h
      have := hSM M (hr0S (Finsupp.mem_support_iff.mpr h))
      omega
    have hε := R.add hrow (R.smul (-1) hr0')
    refine ⟨gL_stepRow a M ν' m' x + (-1 : K) • r0, ?_, ?_, R.congr_fn (fun F _ => by simp) hε⟩
    · intro h
      have := congrArg (fun F => F M) h
      simp only [Finsupp.add_apply, Finsupp.smul_apply, smul_eq_mul, hrM, hr0M, mul_zero, add_zero,
        Finsupp.coe_zero, Pi.zero_apply] at this
      exact one_ne_zero this
    · intro i hi
      rcases mem_union.mp (Finsupp.support_add hi) with h | h
      · exact hrsupp h
      · exact mem_insert_of_mem (hr0S (Finsupp.support_smul h))

/-! ## The surplus null row (PROOF step 3') -/

/-- **Surplus.** If `δ_0` and `f + 1` further rows of order `f` on `S` have distinct "top" stages `≥ 1` (nonzero
there, zero above), some nonzero combination of them has functional 0 on `P_f`: (c) at `f`. -/
theorem gL_surplus (R : RowNotion K) {a : RK.Tab K} {S : Finset ℕ} {f : ℕ} {ι : Type*} [Fintype ι]
    (rows : ι → ℕ →₀ K) (fns : ι → Fnl K) (top : ι → ℕ) (hcard : f + 1 ≤ Fintype.card ι)
    (h0 : 0 ∈ S) (hrow : ∀ k, R.IsRow a (rows k) f (fns k)) (hsupp : ∀ k, (rows k).support ⊆ S)
    (htop : Function.Injective top) (htop1 : ∀ k, 1 ≤ top k) (hne : ∀ k, rows k (top k) ≠ 0)
    (hle : ∀ k, ∀ i ∈ (rows k).support, i ≤ top k) :
    FrontC R a S f := by
  classical
  let rowsO : Option ι → ℕ →₀ K := fun o => o.elim (Finsupp.single 0 1) rows
  let fnsO : Option ι → Fnl K := fun o => o.elim (gL_evalFn 0) fns
  let topO : Option ι → ℕ := fun o => o.elim 0 top
  have hrowO : ∀ o, R.IsRow a (rowsO o) f (fnsO o) := by
    intro o
    cases o with
    | none => exact R.delta a f
    | some k => exact hrow k
  have hsuppO : ∀ o, (rowsO o).support ⊆ S := by
    intro o
    cases o with
    | none =>
      intro i hi
      have := Finsupp.support_single_subset hi
      rw [mem_singleton] at this
      rw [this]; exact h0
    | some k => exact hsupp k
  have htopO : Function.Injective topO := by
    intro o1 o2 h
    cases o1 with
    | none =>
      cases o2 with
      | none => rfl
      | some k2 =>
        have h1 := htop1 k2
        have h2 : 0 = top k2 := h
        omega
    | some k1 =>
      cases o2 with
      | none =>
        have h1 := htop1 k1
        have h2 : top k1 = 0 := h
        omega
      | some k2 => exact congrArg some (htop h)
  have hneO : ∀ o, rowsO o (topO o) ≠ 0 := by
    intro o
    cases o with
    | none => simp [rowsO, topO]
    | some k => exact hne k
  have hleO : ∀ o, ∀ i ∈ (rowsO o).support, i ≤ topO o := by
    intro o
    cases o with
    | none =>
      intro i hi
      have := Finsupp.support_single_subset hi
      rw [mem_singleton] at this
      simp [topO, this]
    | some k => exact hle k
  have hindep : LinearIndependent K rowsO := gL_linIndep_of_top rowsO topO htopO hneO hleO
  -- the restricted functionals are dependent: `card (Option ι) > f + 1 = dim P_f^*`
  let Φ : Option ι → (Fin (f + 1) → K) := fun o d => fnsO o (X ^ (d : ℕ))
  have hdep : ¬ LinearIndependent K Φ := by
    intro h
    have := h.fintype_card_le_finrank
    rw [Fintype.card_option, Module.finrank_fin_fun] at this
    omega
  obtain ⟨w, hw, o0, ho0⟩ := Fintype.not_linearIndependent_iff.mp hdep
  refine ⟨∑ o, w o • rowsO o, ?_, ?_, ?_⟩
  · intro h
    exact ho0 (linearIndependent_iff'.mp hindep univ w h o0 (mem_univ _))
  · intro i hi
    rw [Finsupp.mem_support_iff, Finsupp.finsetSum_apply] at hi
    obtain ⟨o, _, ho⟩ := exists_ne_zero_of_sum_ne_zero hi
    rw [Finsupp.smul_apply, smul_eq_mul] at ho
    exact hsuppO o (Finsupp.mem_support_iff.mpr (right_ne_zero_of_mul ho))
  · have hrowS : R.IsRow a (∑ o, w o • rowsO o) f (∑ o, w o • fnsO o) :=
      gL_row_sum R univ (fun o => w o • rowsO o) (fun o => w o • fnsO o)
        (fun o _ => R.smul (w o) (hrowO o))
    refine R.congr_fn (fun F hF => ?_) hrowS
    have hcol : ∀ d < f + 1, ∑ o, w o * fnsO o (X ^ d) = 0 := by
      intro d hd
      have := congrFun hw ⟨d, hd⟩
      simpa [Φ, Finset.sum_apply] using this
    rw [as_sum_range_C_mul_X_pow' F (show F.natDegree < f + 1 by omega), map_sum, LinearMap.zero_apply]
    refine sum_eq_zero fun d hd => ?_
    rw [LinearMap.sum_apply]
    simp only [LinearMap.smul_apply, smul_eq_mul, C_mul', map_smul]
    rw [← mul_sum, hcol d (mem_range.mp hd), mul_zero]

end RKGen

end
