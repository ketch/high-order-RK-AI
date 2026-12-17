import RKGen.NonlinRows
import RKGen.Pipeline
import RKGen.Count

/-!
# Dense order (PROOF.md step 4; part bpN)

Blueprint: `lean/notes/gen/nonlinear_blueprint.md`, Section 4. Source: `realization/nonlinear/PROOF.md`
lines 64–67.

A method has dense order `n` (`IsDense`, `Series.lean`) if `Y = y₀ + ∑ bᵢ(τ) kᵢ`, `deg bᵢ ≤ n`,
`bᵢ(0) = 0`, `Y = y mod h^(n+1)`. Step 4: from dense order `q ≥ 1` with `s₀` stages to dense order
`K' + 1` (`q < K' ≤ 2q + 1`) with `s₀ + (q + 1) + Δ(q, K') + τ(q, K')` stages:
1. predictor stages `U = Y(x_s)` at `q + 1` distinct nonzero nodes (`predictor_*`);
2. `S` = these and stage 1: (a) by interpolation, (c) by the divided difference (`predictor_a`,
   `predictor_c`);
3. step 3' in the nonlinear sense: bpL's `gL_pipeline_tri` for `gN_nlNotion` with level `L = q`;
4. the new dense output `y₀ + J ∑_{d ≤ K'} t^d B_d k` (`dense_of_rows`, by (1)).
The recursion `D(n)` of step 4/7 is the arith part's `Dcount` (`RKGen/Count.lean`).
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RKGen

open RK (RTree Tab Vec Word Letter)

variable {K : Type*} [Field K]

/-- Some method with `s` stages has dense order `n`. -/
def HasDense (K : Type*) [Field K] (n s : ℕ) : Prop :=
  ∃ (a : Tab K) (bp : ℕ → K[X]), IsDense a s bp n

/-! ## Helpers (prefix `gS_`) -/

theorem gS_order_le_one {t : RTree} (ht : t.order ≤ 1) : t = RK.leaf := by
  obtain ⟨ts⟩ := t
  rw [gS_order_node] at ht
  rcases ts with _ | ⟨u, us⟩
  · rfl
  · rw [gS_orderL_cons] at ht
    have := RK.RTree.order_pos u
    omega

theorem gS_order_le_two {t : RTree} (ht : t.order ≤ 2) :
    t = RK.leaf ∨ t = RTree.node [RK.leaf] := by
  obtain ⟨ts⟩ := t
  rw [gS_order_node] at ht
  rcases ts with _ | ⟨u, us⟩
  · left; rfl
  · rw [gS_orderL_cons] at ht
    have hu := RK.RTree.order_pos u
    rcases us with _ | ⟨w, ws⟩
    · right; rw [gS_order_le_one (by simp [RK.RTree.orderL] at ht; omega : u.order ≤ 1)]
    · rw [gS_orderL_cons] at ht
      have := RK.RTree.order_pos w
      omega

theorem gS_polyJ_eval_zero (f : K[X]) : (RK.polyJ f).eval 0 = 0 := by
  induction f using Polynomial.induction_on' with
  | add p q hp hq => rw [map_add, eval_add, hp, hq, add_zero]
  | monomial k c => rw [RK.polyJ_monomial, eval_monomial, zero_pow (Nat.succ_ne_zero k), mul_zero]

theorem gS_natDegree_polyJ_le (P : K[X]) : (RK.polyJ P).natDegree ≤ P.natDegree + 1 := by
  conv_lhs => rw [P.as_sum_range_C_mul_X_pow]
  rw [map_sum]
  refine Polynomial.natDegree_sum_le_of_forall_le _ _ fun i hi => ?_
  have hi' : i ≤ P.natDegree := Nat.lt_succ_iff.mp (Finset.mem_range.mp hi)
  rw [← smul_eq_C_mul, map_smul, RK.polyJ_X_pow]
  exact (natDegree_smul_le _ _).trans ((natDegree_C_mul_le _ _).trans
    ((natDegree_X_pow_le _).trans (by omega)))

theorem gS_polyJ_mul_C (P : K[X]) (c : K) : RK.polyJ P * C c = RK.polyJ (P * C c) := by
  rw [mul_comm, ← smul_eq_C_mul, ← map_smul, smul_eq_C_mul, mul_comm]

/-- Finite sums of rows in the nonlinear sense. -/
theorem gS_row_sum {ι : Type*} (s : Finset ι) {a : Tab K} {j : ℕ} (r : ι → ℕ →₀ K) (ν : ι → Fnl K)
    (h : ∀ k ∈ s, gN_IsRowN a (r k) j (ν k)) : gN_IsRowN a (∑ k ∈ s, r k) j (∑ k ∈ s, ν k) := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using gN_nl_zero a j
  | insert k s hk ih =>
    rw [Finset.sum_insert hk, Finset.sum_insert hk]
    exact gN_nl_add (h k (Finset.mem_insert_self k s))
      (ih (fun k' hk' => h k' (Finset.mem_insert_of_mem hk')))

theorem gS_sum_single_support {n : ℕ} (f : ℕ → K) :
    ∀ k ∈ (∑ j ∈ range n, Finsupp.single j (f j)).support, k < n := by
  intro k hk
  by_contra hkn
  rw [Finsupp.mem_support_iff, Finsupp.finsetSum_apply] at hk
  apply hk
  refine Finset.sum_eq_zero (fun j hj => ?_)
  rw [Finsupp.single_apply, ite_eq_right]
  have := Finset.mem_range.mp hj
  omega

/-! ## Base cases (`D(1) = 1`, `D(2) = 2`, PROOF line 67: `E(1) = 0`, `E(2) = -1`) -/

/-- Euler: `Y = y₀ + τ k₁`. -/
theorem gN_hasDense_one : HasDense K 1 1 := by
  refine ⟨fun _ _ => 0, fun i => if i = 0 then X else 0, ⟨fun i => ?_, fun i => ?_, fun t ht => ?_⟩⟩
  · split_ifs
    · exact natDegree_X_le
    · simp
  · split_ifs <;> simp
  · rw [gS_order_le_one ht]
    simp [Yser, ysol, RK.ew_leaf, RK.order_leaf, RK.gamma_leaf]

/-- Two stages, `c₂ = 1`: `Y = y₀ + (τ - τ²/2) k₁ + (τ²/2) k₂`. -/
theorem gN_hasDense_two [CharZero K] : HasDense K 2 2 := by
  refine ⟨fun i k => if i = 1 ∧ k = 0 then 1 else 0,
    fun i => if i = 0 then X - C (1 / 2 : K) * X ^ 2 else if i = 1 then C (1 / 2 : K) * X ^ 2 else 0,
    ⟨fun i => ?_, fun i => ?_, fun t ht => ?_⟩⟩
  · split_ifs
    · compute_degree
    · compute_degree
    · simp
  · split_ifs <;> simp
  · rcases gS_order_le_two ht with rfl | rfl
    · simp only [Yser, Finset.sum_range_succ, Finset.sum_range_zero, RK.ew_leaf, ysol, RK.order_leaf,
        RK.gamma_leaf]
      simp
    · have hew : ∀ i, RK.RTree.ew (fun i k => if i = 1 ∧ k = 0 then (1 : K) else 0)
          (RTree.node [RK.leaf]) i = if i = 1 then 1 else 0 := by
        intro i
        simp only [RK.RTree.ew, RK.RTree.ewL, RK.ew_leaf, RK.mulA, mul_one]
        rcases i with _ | _ | i
        · simp
        · simp
        · simp only [Finset.sum_range_succ']
          simp
      have hg : (RTree.node [RK.leaf]).gamma = 2 := by
        simp [RK.RTree.gamma, RK.RTree.gammaL, RK.RTree.order, RK.RTree.orderL, RK.gamma_leaf,
          RK.order_leaf]
      have ho : (RTree.node [RK.leaf]).order = 2 := by
        simp [RK.RTree.order, RK.RTree.orderL, RK.order_leaf]
      simp only [Yser, Finset.sum_range_succ, Finset.sum_range_zero, hew, ysol, hg, ho]
      simp

/-! ## Predictor stages (PROOF line 66) -/

/-- The `A`-row of the predictor stage `U = Y(x)`: `bⱼ(x)` on the dense stages `j < s₀`. -/
def gN_predRow (s₀ : ℕ) (bp : ℕ → K[X]) (x : K) : ℕ →₀ K :=
  ∑ j ∈ range s₀, Finsupp.single j ((bp j).eval x)

/-- A predictor stage `U = Y(x)` (added at index `N ≥ s₀`) has node `x` (this needs `q ≥ 1`: the one-vertex
tree), `U = Y(x)` exactly, and `v ≥ q + 1`. -/
theorem gN_predictor_stage {a : Tab K} {s₀ q N : ℕ} {bp : ℕ → K[X]} (hY : IsDense a s₀ bp q)
    (hq : 1 ≤ q) (hN : s₀ ≤ N) (x : K) :
    let a' := gL_extend a N (gN_predRow s₀ bp x)
    RK.nodes a' N = x ∧ user a' N = evalSer x (Yser a s₀ bp) ∧ gN_Acc a' N q := by
  intro a'
  have hagree : ∀ i k, k < i → i < N → a' i k = a i k := fun i k _ hi => by
    simp only [a', gL_extend, ite_eq_right (Nat.ne_of_lt hi)]
  have hrow : ∀ k ∈ (gN_predRow s₀ bp x).support, k < N := fun k hk =>
    lt_of_lt_of_le (gS_sum_single_support _ k hk) hN
  have hU : user a' N = evalSer x (Yser a s₀ bp) := by
    funext t
    have e : user a' N t = gL_pair (gN_predRow s₀ bp x) (fun k => RK.RTree.ew a t k) := by
      rw [gS_pair_range hrow]
      simp only [user, RK.mulA]
      refine Finset.sum_congr rfl (fun k hk => ?_)
      have hk' := Finset.mem_range.mp hk
      rw [ew_congr (fun i j _ hi => hagree i j ‹_› hi) t hk']
      simp only [a', gL_extend, ite_true]
    rw [e, gN_predRow, gS_pair_finset_sum]
    simp only [gS_pair_single, evalSer, Yser, eval_finsetSum, eval_mul, eval_C]
  have hq1 : RK.leaf.order ≤ q := by rw [RK.order_leaf]; exact hq
  have hc : RK.nodes a' N = x := by
    rw [gS_nodes_eq_user_leaf, hU, evalSer, hY.order _ hq1]
    simp [ysol, RK.order_leaf, RK.gamma_leaf]
  refine ⟨hc, hU, fun t ht => ?_⟩
  rw [serr, hU, hc, evalSer, hY.order t (by omega), sub_self]

/-- A stage with `v ≥ q + 1` gives the row `δ_s` of order `q` with the functional `f ↦ f(c_s)`. -/
theorem gN_unit_row {a : Tab K} {q s : ℕ} (hv : gN_Acc a s q) :
    gN_IsRowN a (Finsupp.single s 1) q (gL_evalFn (RK.nodes a s)) := by
  refine ⟨fun d _ => ?_, fun l t hl => ?_, fun s' hs' t ht => ?_⟩
  · rw [gS_pair_single]; simp [gL_evalFn]
  · rw [gS_pair_single, hv t (by omega)]; simp
  · have : s' = s := by simpa using Finsupp.support_single_subset hs'
    rw [this]; exact hv t (by omega)

/-- (a) for `S` = stage 0 and `q + 1` predictor stages with distinct nodes: every functional on `P_q` is a
combination of the evaluations at `q + 1` distinct nodes (Lagrange: `Lagrange.interpolate`,
`Lagrange.eq_interpolate`). -/
theorem gN_predictor_frontA [CharZero K] {a : Tab K} {q : ℕ} (S : Finset ℕ) (hcard : q + 1 ≤ S.card)
    (hnodes : Set.InjOn (RK.nodes a) ↑S) (hv : ∀ s ∈ S, gN_Acc a s q) :
    FrontA gN_nlNotion a S q := by
  intro ν
  obtain ⟨T, hTS, hT⟩ := Finset.exists_subset_card_eq hcard
  have hinjT : Set.InjOn (RK.nodes a) ↑T := hnodes.mono (by exact_mod_cast hTS)
  refine ⟨∑ s ∈ T, ν (Lagrange.basis T (RK.nodes a) s) • Finsupp.single s 1, ?_, ?_⟩
  · intro k hk
    classical
    obtain ⟨s, hs, hk'⟩ := Finset.mem_biUnion.mp (Finsupp.support_finsetSum hk)
    have : k = s := by simpa using Finsupp.support_single_subset (Finsupp.support_smul hk')
    rw [this]; exact hTS hs
  · show gN_IsRowN a _ q ν
    have h1 := gS_row_sum T (fun s => ν (Lagrange.basis T (RK.nodes a) s) • Finsupp.single s 1)
      (fun s => ν (Lagrange.basis T (RK.nodes a) s) • gL_evalFn (RK.nodes a s))
      (fun s hs => gN_nl_smul _ (gN_unit_row (hv s (hTS hs))))
    refine gN_nl_congr_fn (fun f hf => ?_) h1
    have hdeg : f.degree < (T.card : WithBot ℕ) :=
      (Polynomial.degree_le_natDegree).trans_lt (by exact_mod_cast (by omega : f.natDegree < T.card))
    rw [LinearMap.sum_apply]
    simp only [LinearMap.smul_apply, gL_evalFn, Polynomial.leval_apply, smul_eq_mul]
    conv_rhs => rw [Lagrange.eq_interpolate hinjT hdeg]
    rw [Lagrange.interpolate_apply, map_sum]
    refine Finset.sum_congr rfl (fun s _ => ?_)
    rw [gS_fnl_C_mul]
    ring

/-- (c): `q + 2` stages with `v ≥ q + 1` carry a null row of order `q`: the `q + 2` evaluations `f ↦ f(c_s)` are
dependent on `P_q` (distinct nodes are not needed), and a nonzero dependency (with distinct nodes, the divided
difference) is a null row (`LinearMap.ker_ne_bot_of_finrank_lt` for `(S → K) → K^(q+1)`, `w ↦ (∑ w_s c_s^d)_{d ≤ q}`). -/
theorem gN_predictor_frontC [CharZero K] {a : Tab K} {q : ℕ} (S : Finset ℕ) (hcard : q + 2 ≤ S.card)
    (hv : ∀ s ∈ S, gN_Acc a s q) :
    FrontC gN_nlNotion a S q := by
  obtain ⟨T, hTS, hT⟩ := Finset.exists_subset_card_eq hcard
  let Φ : (T → K) →ₗ[K] (Fin (q + 1) → K) :=
    { toFun := fun w d => ∑ s : T, w s * RK.nodes a s ^ (d : ℕ)
      map_add' := fun w w' => by
        funext d; simp only [Pi.add_apply, add_mul, Finset.sum_add_distrib]
      map_smul' := fun c w => by
        funext d; simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply, Finset.mul_sum, mul_assoc] }
  have hker : LinearMap.ker Φ ≠ ⊥ := LinearMap.ker_ne_bot_of_finrank_lt (by simp [hT])
  obtain ⟨w, hw, hw0⟩ := (Submodule.ne_bot_iff _).mp hker
  have hΦ : ∀ d ≤ q, ∑ s : T, w s * RK.nodes a s ^ d = 0 := fun d hd =>
    congrFun (LinearMap.mem_ker.mp hw) ⟨d, by omega⟩
  obtain ⟨s₁, hs₁⟩ := Function.ne_iff.mp hw0
  refine ⟨∑ s : T, Finsupp.single (s : ℕ) (w s), ?_, ?_, ?_⟩
  · intro h0
    apply hs₁
    have := congrArg (fun e : ℕ →₀ K => e (s₁ : ℕ)) h0
    simp only [Finsupp.finsetSum_apply, Finsupp.single_apply, Finsupp.coe_zero, Pi.zero_apply] at this
    rw [Finset.sum_eq_single s₁ (fun b _ hb => by rw [ite_eq_right (fun h => hb (Subtype.ext h))])
      (fun h => absurd (Finset.mem_univ _) h), ite_eq_left rfl] at this
    exact this
  · intro k hk
    classical
    obtain ⟨s, -, hk'⟩ := Finset.mem_biUnion.mp (Finsupp.support_finsetSum hk)
    have : k = s := Finset.mem_singleton.mp (Finsupp.support_single_subset hk')
    rw [this]; exact hTS s.2
  · show gN_IsRowN a _ q 0
    have hsupp : ∀ i ∈ (∑ s : T, Finsupp.single (s : ℕ) (w s)).support, i ∈ S := by
      intro k hk
      classical
      obtain ⟨s, -, hk'⟩ := Finset.mem_biUnion.mp (Finsupp.support_finsetSum hk)
      have : k = s := Finset.mem_singleton.mp (Finsupp.support_single_subset hk')
      rw [this]; exact hTS s.2
    refine ⟨fun d hd => ?_, fun l t hl => ?_, fun s hs t ht => hv s (hsupp s hs) t (by omega)⟩
    · rw [gS_pair_finset_sum]
      simp only [gS_pair_single, LinearMap.zero_apply]
      exact hΦ d hd
    · rw [gS_pair_finset_sum]
      refine Finset.sum_eq_zero (fun s _ => ?_)
      rw [gS_pair_single, hv s (hTS s.2) t (by omega), mul_zero, mul_zero]

/-! ## The new dense output (PROOF line 66, last sentence) -/

/-- The weights `J ∑_{d ≤ K'} t^d (B_d)ᵢ` of the new dense output. -/
def gN_denseFromRows (K' : ℕ) (B : ℕ → ℕ →₀ K) : ℕ → K[X] :=
  fun i => RK.polyJ (∑ d ∈ range (K' + 1), C (B d i) * X ^ d)

/-- If `B_d` (on the stages `< N`) is a row of order `K'` for the coefficient of `t^d` (`d ≤ K'`), then
`Y = y₀ + J ∑ t^d B_d k` has dense order `K' + 1`, by (1) (`gN_kdot`): `B_d k` is the coefficient of `t^d` in
`y'` modulo `h^(K'+2)`. -/
theorem gN_dense_of_rows [CharZero K] {a : Tab K} {N K' : ℕ} {B : ℕ → ℕ →₀ K}
    (hB : ∀ d ≤ K', gN_IsRowN a (B d) K' (Polynomial.lcoeff K d))
    (hsupp : ∀ d ≤ K', ∀ i ∈ (B d).support, i < N) :
    IsDense a N (gN_denseFromRows K' B) (K' + 1) := by
  refine ⟨fun i => ?_, fun i => gS_polyJ_eval_zero _, fun t ht => ?_⟩
  · unfold gN_denseFromRows
    refine (gS_natDegree_polyJ_le _).trans (Nat.add_le_add_right ?_ 1)
    refine Polynomial.natDegree_sum_le_of_forall_le _ _ (fun d hd => ?_)
    exact (natDegree_C_mul_le _ _).trans ((natDegree_X_pow_le d).trans
      (by have := Finset.mem_range.mp hd; omega))
  · have e1 : Yser a N (gN_denseFromRows K' B) t = RK.polyJ (∑ d ∈ range (K' + 1),
        ∑ i ∈ range N, C (B d i * RK.RTree.ew a t i) * X ^ d) := by
      unfold Yser gN_denseFromRows
      simp only [gS_polyJ_mul_C]
      rw [← map_sum, Finset.sum_comm]
      congr 1
      refine Finset.sum_congr rfl (fun i _ => ?_)
      rw [Finset.sum_mul]
      refine Finset.sum_congr rfl (fun d _ => ?_)
      rw [C_mul]; ring
    have e2 : ∀ d ∈ range (K' + 1), ∑ i ∈ range N, C (B d i * RK.RTree.ew a t i) * X ^ d =
        C ((derivative (ysol t)).coeff d) * X ^ d := by
      intro d hd
      have hd' : d ≤ K' := Nat.lt_succ_iff.mp (Finset.mem_range.mp hd)
      rw [← Finset.sum_mul, ← map_sum]
      congr 2
      rw [show (∑ i ∈ range N, B d i * RK.RTree.ew a t i) = gL_pair (B d) (fun s => kser a s t) from
        (gS_pair_range (hsupp d hd') _).symm, gN_kdot (hB d hd') t (by omega), Polynomial.lcoeff_apply]
    have hdeg : (derivative (ysol (K := K) t)).natDegree < K' + 1 := by
      have := natDegree_derivative_le (ysol (K := K) t)
      have h2 : (ysol (K := K) t).natDegree ≤ t.order := by
        simp only [ysol]; exact (natDegree_C_mul_le _ _).trans (natDegree_X_pow_le _)
      omega
    rw [e1, Finset.sum_congr rfl e2, ← as_sum_range_C_mul_X_pow' _ hdeg, gS_polyJ_derivative_ysol]

/-! ## Step 4 and the recursion -/

/-- **Step 4** (PROOF lines 65–66): dense order `q ≥ 1` with `s₀` stages gives dense order
`K' + 1` with `s₀ + (q + 1) + Δ(q, K') + τ(q, K')` stages, for `q < K' ≤ 2q + 1`. -/
theorem gN_dense_step [CharZero K] {q K' s₀ : ℕ} (hq : 1 ≤ q) (hK : q < K') (hK2 : K' ≤ 2 * q + 1)
    (h : HasDense K q s₀) :
    HasDense K (K' + 1) (s₀ + (q + 1) + (Delta q K' + tauCnt q K')) := by
  obtain ⟨a, bp, hY⟩ := h
  have hs0 : 1 ≤ s₀ := by
    by_contra h0
    have := hY.order RK.leaf (by rw [RK.order_leaf]; omega)
    rw [show s₀ = 0 by omega] at this
    have h1 := congrArg (Polynomial.eval 1) this
    simp [Yser, ysol, RK.order_leaf, RK.gamma_leaf] at h1
  set N := s₀ + (q + 1) with hNdef
  set x : ℕ → K := fun i => ((i - s₀ : ℕ) : K) + 1 with hxdef
  set a1 : Tab K := fun i k => if s₀ ≤ i ∧ i < N then gN_predRow s₀ bp (x i) k else a i k with ha1
  have hY1 : IsDense a1 s₀ bp q := by
    have e : Yser a1 s₀ bp = Yser a s₀ bp := by
      funext t
      unfold Yser
      refine Finset.sum_congr rfl (fun i hi => ?_)
      have hi' := Finset.mem_range.mp hi
      rw [ew_congr (fun i' k _ hi'' => by simp only [a1]; rw [ite_eq_right (by omega)]) t hi']
    exact ⟨hY.deg, hY.zero, fun t ht => by rw [e]; exact hY.order t ht⟩
  have hpred : ∀ i, s₀ ≤ i → i < N → RK.nodes a1 i = x i ∧ gN_Acc a1 i q := by
    intro i hi1 hi2
    have e : gL_extend a1 i (gN_predRow s₀ bp (x i)) = a1 := by
      funext i' k
      simp only [gL_extend]
      split_ifs with h
      · subst h; simp only [a1]; rw [ite_eq_left ⟨hi1, hi2⟩]
      · rfl
    obtain ⟨hn, -, hacc⟩ := gN_predictor_stage hY1 hq hi1 (x i)
    rw [e] at hn hacc
    exact ⟨hn, hacc⟩
  set S : Finset ℕ := insert 0 (Ico s₀ N) with hSdef
  have h0S : (0 : ℕ) ∉ Ico s₀ N := by simp; omega
  have hcard : S.card = q + 2 := by
    rw [hSdef, Finset.card_insert_of_notMem h0S, Nat.card_Ico]; omega
  have hSN : ∀ i ∈ S, i < N := by
    intro i hi
    rcases Finset.mem_insert.mp hi with rfl | hi
    · omega
    · exact (Finset.mem_Ico.mp hi).2
  have hxne : ∀ i, x i ≠ 0 := fun i => Nat.cast_add_one_ne_zero (i - s₀)
  have hinj : Set.InjOn (RK.nodes a1) ↑S := by
    intro i hi i' hi' heq
    rcases Finset.mem_insert.mp hi with rfl | hi <;> rcases Finset.mem_insert.mp hi' with rfl | hi'
    · rfl
    · have h2 := Finset.mem_Ico.mp hi'
      rw [RK.nodes_zero, (hpred i' h2.1 h2.2).1] at heq
      exact absurd heq.symm (hxne i')
    · have h2 := Finset.mem_Ico.mp hi
      rw [RK.nodes_zero, (hpred i h2.1 h2.2).1] at heq
      exact absurd heq (hxne i)
    · have h2 := Finset.mem_Ico.mp hi
      have h3 := Finset.mem_Ico.mp hi'
      rw [(hpred i h2.1 h2.2).1, (hpred i' h3.1 h3.2).1] at heq
      simp only [x, add_left_inj, Nat.cast_inj] at heq
      omega
  have hacc : ∀ i ∈ S, gN_Acc a1 i q := by
    intro i hi
    rcases Finset.mem_insert.mp hi with rfl | hi
    · intro t _; exact gS_serr_zero a1 t
    · have h2 := Finset.mem_Ico.mp hi
      exact (hpred i h2.1 h2.2).2
  have hA := gN_predictor_frontA S (by omega) hinj hacc
  have hC : 1 ≤ q → FrontC gN_nlNotion a1 S q := fun _ => gN_predictor_frontC S (by omega) hacc
  obtain ⟨a', -, -, -, hFA⟩ := gL_pipeline_tri (gN_nlNotion (K := K)) (∅ : Finset K) hK
    (Finset.mem_insert_self 0 _) hSN hinj hacc le_rfl hK2 hA hC
  choose B hBS hB using fun d => hFA (Polynomial.lcoeff K d)
  have hsupp : ∀ d ≤ K', ∀ i ∈ (B d).support, i < N + (Delta q K' + tauCnt q K') := by
    intro d _ i hi
    rcases Finset.mem_union.mp (hBS d hi) with hi | hi
    · have := hSN i hi; omega
    · exact (Finset.mem_Ico.mp hi).2
  exact ⟨a', _, gN_dense_of_rows (fun d _ => hB d) hsupp⟩

/-- **D(n) ≤ Dcount n** (PROOF line 67 and step 7): dense order `n ≥ 1` with exactly `Dcount n`
stages, by strong induction on `n` (`K' = n - 1`, `q = ⌊(n+1)/2⌋ - 1`). -/
theorem gN_hasDense_Dcount [CharZero K] (n : ℕ) (hn : 1 ≤ n) : HasDense K n (Dcount n) := by
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    by_cases h2 : n ≤ 2
    · rw [Dcount, dite_eq_left h2]
      interval_cases n
      · exact gN_hasDense_one
      · exact gN_hasDense_two
    · rw [Dcount, dite_eq_right h2]
      have hq1 : 1 ≤ (n + 1) / 2 - 1 := by omega
      have hqn : (n + 1) / 2 - 1 < n := by omega
      have := gN_dense_step (K' := n - 1) hq1 (by omega) (by omega) (ih _ hqn hq1)
      rw [show n - 1 + 1 = n by omega] at this
      convert this using 1
      omega

end RKGen

end
