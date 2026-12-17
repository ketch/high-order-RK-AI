import RKGen.Series
import RKGen.Rows

/-!
# Rows in the nonlinear sense and adding a stage (PROOF.md steps 1 and 2; part bpN)

Blueprint: `lean/notes/gen/nonlinear_blueprint.md`, Sections 2 and 3.
Source: `realization/nonlinear/PROOF.md` lines 32–41.

Conventions of bpL's interface (`RKGen/Rows.lean`): 0-based stages (PROOF's stage 1 is `0`), a system is a
tableau `a : RK.Tab K` with `c = A 1 = RK.nodes a`, a row is `r : ℕ →₀ K`, `r v` is `gL_pair r v`, and a
functional is `ν : Fnl K = K[X] →ₗ[K] K` of which only the values on `P_j` matter.

**Row of order `j` in the nonlinear sense** (`gN_IsRowN`, PROOF line 34), with `e_s = serr a s`:
* (R1) `r C^d 1 = ν(t^d)` for `d ≤ j`;
* (R2) `r C^l e = 0 mod h^(j+1-l)`, i.e. `∑_s r_s c_s^l e_s(t) = 0` whenever `l + |t| ≤ j`;
* (R3) `2 v_s ≥ j + 1` on the support of `r`, i.e. `e_s(t) = 0` whenever `2|t| ≤ j`.

The instance `gN_nlNotion : RowNotion K` has `Acc a s L := (v_s ≥ L + 1)` and `Fits j L := (j ≤ 2L + 1)`
(PROOF line 44).
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RKGen

open RK (RTree Tab Vec Word Letter)

variable {K : Type*} [Field K]

/-! ## Rows in the nonlinear sense (PROOF line 34) -/

/-- `r` is a row of order `j` with functional `ν` in the nonlinear sense (PROOF line 34: (R1), (R2), (R3)). -/
structure gN_IsRowN (a : Tab K) (r : ℕ →₀ K) (j : ℕ) (ν : Fnl K) : Prop where
  R1 : ∀ d ≤ j, gL_pair r (fun s => RK.nodes a s ^ d) = ν (X ^ d)
  R2 : ∀ (l : ℕ) (t : RTree), l + t.order ≤ j →
    gL_pair r (fun s => RK.nodes a s ^ l * serr a s t) = 0
  R3 : ∀ s ∈ r.support, ∀ t : RTree, 2 * t.order ≤ j → serr a s t = 0

/-- Accuracy at level `L`: `v_s ≥ L + 1`. -/
def gN_Acc (a : Tab K) (s L : ℕ) : Prop := VanBelow (L + 1) (serr a s)

/-! ## Helpers: the pairing, the exact solution, the new stage (prefix `gS_`) -/

theorem gS_pair_eq (r : ℕ →₀ K) (v : ℕ → K) : gL_pair r v = ∑ i ∈ r.support, r i * v i := rfl

theorem gS_pair_congr {r : ℕ →₀ K} {v w : ℕ → K} (h : ∀ i ∈ r.support, v i = w i) :
    gL_pair r v = gL_pair r w := by
  simp only [gS_pair_eq]
  exact Finset.sum_congr rfl (fun i hi => by rw [h i hi])

theorem gS_pair_add_right (r : ℕ →₀ K) (v w : ℕ → K) :
    gL_pair r (fun i => v i + w i) = gL_pair r v + gL_pair r w := by
  simp only [gS_pair_eq, mul_add, Finset.sum_add_distrib]

theorem gS_pair_mul_right (r : ℕ →₀ K) (k : K) (v : ℕ → K) :
    gL_pair r (fun i => k * v i) = k * gL_pair r v := by
  simp only [gS_pair_eq, Finset.mul_sum]
  exact Finset.sum_congr rfl (fun i _ => by ring)

theorem gS_pair_zero_right (r : ℕ →₀ K) : gL_pair r (fun _ => (0 : K)) = 0 := by
  simp [gS_pair_eq]

theorem gS_pair_zero_left (v : ℕ → K) : gL_pair (0 : ℕ →₀ K) v = 0 := by
  unfold gL_pair; exact Finsupp.sum_zero_index

theorem gS_pair_add_left (r r' : ℕ →₀ K) (v : ℕ → K) :
    gL_pair (r + r') v = gL_pair r v + gL_pair r' v := by
  unfold gL_pair
  exact Finsupp.sum_add_index' (fun _ => zero_mul _) (fun _ _ _ => add_mul _ _ _)

theorem gS_pair_sub_left (r r' : ℕ →₀ K) (v : ℕ → K) :
    gL_pair (r - r') v = gL_pair r v - gL_pair r' v := by
  unfold gL_pair
  exact Finsupp.sum_sub_index (fun _ _ _ => sub_mul _ _ _)

theorem gS_pair_smul_left (c : K) (r : ℕ →₀ K) (v : ℕ → K) :
    gL_pair (c • r) v = c * gL_pair r v := by
  unfold gL_pair
  rw [Finsupp.sum_smul_index (fun _ => zero_mul _), Finsupp.mul_sum]
  exact Finsupp.sum_congr (fun _ _ => by ring)

theorem gS_pair_single (i : ℕ) (c : K) (v : ℕ → K) : gL_pair (Finsupp.single i c) v = c * v i := by
  unfold gL_pair; exact Finsupp.sum_single_index (zero_mul _)

theorem gS_pair_finset_sum {ι : Type*} (s : Finset ι) (r : ι → ℕ →₀ K) (v : ℕ → K) :
    gL_pair (∑ k ∈ s, r k) v = ∑ k ∈ s, gL_pair (r k) v := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [gS_pair_zero_left]
  | insert k s hk ih => rw [Finset.sum_insert hk, Finset.sum_insert hk, gS_pair_add_left, ih]

theorem gS_pair_range {r : ℕ →₀ K} {N : ℕ} (h : ∀ i ∈ r.support, i < N) (v : ℕ → K) :
    gL_pair r v = ∑ i ∈ range N, r i * v i := by
  unfold gL_pair
  exact Finsupp.sum_of_support_subset r (fun i hi => Finset.mem_range.mpr (h i hi)) _
    (fun _ _ => zero_mul _)

/-- `ν(C k · p) = k ν(p)`. -/
theorem gS_fnl_C_mul (ν : Fnl K) (k : K) (p : K[X]) : ν (C k * p) = k * ν p := by
  rw [← smul_eq_C_mul, map_smul, smul_eq_mul]

/-- `ν(y(t)) = ν(τ^|t|)/γ(t)`. -/
theorem gS_fnl_ysol (ν : Fnl K) (t : RTree) : ν (ysol t) = (t.gamma : K)⁻¹ * ν (X ^ t.order) := by
  simp only [ysol]; exact gS_fnl_C_mul ν _ _

/-- `J y' = y` on every tree (`y(0) = 0` since `|t| ≥ 1`). -/
theorem gS_polyJ_derivative_ysol [CharZero K] (t : RTree) :
    RK.polyJ (derivative (ysol (K := K) t)) = ysol t := by
  obtain ⟨m, hm⟩ : ∃ m, t.order = m + 1 := ⟨t.order - 1, by have := RK.RTree.order_pos t; omega⟩
  rw [gS_derivative_ysol, hm, Nat.add_sub_cancel, ← smul_eq_C_mul, map_smul, RK.polyJ_X_pow,
    smul_eq_C_mul, ← mul_assoc, ← C_mul]
  simp only [ysol, hm]
  have h : ((m : K) + 1) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero m
  have e : ((t.gamma : K))⁻¹ * ((m + 1 : ℕ) : K) * ((m : K) + 1)⁻¹ = (t.gamma : K)⁻¹ := by
    push_cast
    rw [mul_assoc, mul_inv_cancel₀ h, mul_one]
  rw [e]

/-- `∏ y(c)(tᵢ) = c^(∑|tᵢ|) / ∏ γ(tᵢ)`. -/
theorem gS_prod_evalSer (c : K) : ∀ ts : List RTree,
    (ts.map (evalSer c (ysol (K := K)))).prod = ((RK.RTree.gammaL ts : K))⁻¹ * c ^ RK.RTree.orderL ts
  | [] => by simp [RK.RTree.gammaL, RK.RTree.orderL]
  | t :: ts => by
    rw [List.map_cons, List.prod_cons, gS_prod_evalSer c ts, gS_orderL_cons]
    simp only [evalSer, gS_eval_ysol, RK.RTree.gammaL, Nat.cast_mul, mul_inv, pow_add]
    ring

theorem gS_nodes_eq_user_leaf (a : Tab K) (s : ℕ) : RK.nodes a s = user a s RK.leaf := by
  simp [user, RK.ew_leaf, RK.nodes]

theorem gS_serr_zero (a : Tab K) (t : RTree) : serr a 0 t = 0 := by
  have h := RK.RTree.order_pos t
  rw [serr, user_zero, RK.nodes_zero, gS_eval_ysol, zero_pow (by omega)]
  simp

theorem gS_nodes_congr {a a' : Tab K} {N : ℕ} (ha : ∀ i k, k < i → i < N → a' i k = a i k) {s : ℕ}
    (hs : s < N) : RK.nodes a' s = RK.nodes a s := by
  simp only [RK.nodes, RK.mulA]
  exact Finset.sum_congr rfl (fun k hk => by rw [ha s k (Finset.mem_range.mp hk) hs])

theorem gS_user_congr {a a' : Tab K} {N : ℕ} (ha : ∀ i k, k < i → i < N → a' i k = a i k) {s : ℕ}
    (hs : s < N) : user a' s = user a s := by
  funext t
  simp only [user, RK.mulA]
  refine Finset.sum_congr rfl (fun k hk => ?_)
  have hk' := Finset.mem_range.mp hk
  rw [ha s k hk' hs, ew_congr ha t (by omega : k < N)]

/-! ### The new stage of step 2 -/

theorem gS_resolv_apply (a : Tab K) (m' : ℕ →₀ K) (x : K) (i : ℕ) :
    gL_resolv a m' x i = m' i * (RK.nodes a i - x)⁻¹ := by
  simp [gL_resolv, gL_scale]

theorem gS_pair_resolv (a : Tab K) (m' : ℕ →₀ K) (x : K) (v : ℕ → K) :
    gL_pair (gL_resolv a m' x) v = ∑ i ∈ m'.support, m' i * (RK.nodes a i - x)⁻¹ * v i := by
  unfold gL_pair gL_resolv gL_scale
  rw [Finsupp.onFinset_sum _ (fun _ => zero_mul _)]

theorem gS_pair_stepRow (a : Tab K) (N : ℕ) (ν : Fnl K) (m' : ℕ →₀ K) (x : K) (v : ℕ → K) :
    gL_pair (gL_stepRow a N ν m' x) v =
      gL_stepZ a ν m' x * v N - ∑ i ∈ m'.support, m' i * (RK.nodes a i - x)⁻¹ * v i := by
  rw [gL_stepRow, gS_pair_sub_left, gS_pair_smul_left, gS_pair_single, gS_pair_resolv, one_mul]

theorem gS_stepZ_eq (a : Tab K) (ν : Fnl K) (m' : ℕ →₀ K) (x : K) :
    gL_stepZ a ν m' x = ν 1 + ∑ i ∈ m'.support, m' i * (RK.nodes a i - x)⁻¹ := by
  rw [gL_stepZ, gS_pair_resolv]
  simp only [mul_one]

theorem gS_stepTab_lt (a : Tab K) (N : ℕ) (ν : Fnl K) (g m' : ℕ →₀ K) (x : K) {i : ℕ} (hi : i < N)
    (k : ℕ) : gL_stepTab a N ν g m' x i k = a i k := by
  unfold gL_stepTab gL_extend
  rw [ite_eq_right (Nat.ne_of_lt hi)]

theorem gS_stepTab_N (a : Tab K) (N : ℕ) (ν : Fnl K) (g m' : ℕ →₀ K) (x : K) (k : ℕ) :
    gL_stepTab a N ν g m' x N k =
      ((gL_stepZ a ν m' x)⁻¹ • (g + gL_rowA a (gL_resolv a m' x))) k := by
  unfold gL_stepTab gL_extend
  rw [ite_eq_left rfl]

theorem gS_pair_tabRow (a : Tab K) (i : ℕ) (v : ℕ → K) : gL_pair (gL_tabRow a i) v = RK.mulA a v i := by
  unfold gL_tabRow
  rw [gS_pair_finset_sum]
  simp only [gS_pair_single, RK.mulA]

theorem gS_pair_rowA (a : Tab K) (r : ℕ →₀ K) (v : ℕ → K) :
    gL_pair (gL_rowA a r) v = gL_pair r (RK.mulA a v) := by
  unfold gL_rowA
  rw [Finsupp.sum, gS_pair_finset_sum]
  simp only [gS_pair_smul_left, gS_pair_tabRow]
  rfl

theorem gS_tabRow_apply_eq_zero (a : Tab K) {i k : ℕ} (hk : i ≤ k) : gL_tabRow a i k = 0 := by
  unfold gL_tabRow
  rw [Finsupp.finsetSum_apply]
  refine Finset.sum_eq_zero (fun j hj => ?_)
  rw [Finsupp.single_apply, ite_eq_right]
  have := Finset.mem_range.mp hj
  omega

theorem gS_rowA_support (a : Tab K) {r : ℕ →₀ K} {N : ℕ} (h : ∀ i ∈ r.support, i < N) :
    ∀ k ∈ (gL_rowA a r).support, k < N := by
  intro k hk
  by_contra hkN
  rw [Finsupp.mem_support_iff] at hk
  apply hk
  unfold gL_rowA
  rw [Finsupp.sum, Finsupp.finsetSum_apply]
  refine Finset.sum_eq_zero (fun i hi => ?_)
  rw [Finsupp.smul_apply, gS_tabRow_apply_eq_zero a (by have := h i hi; omega), smul_zero]

/-- `U_N = (g k + m U)/z` for the new stage `N`. -/
theorem gS_user_stepTab_N (a : Tab K) (N : ℕ) (ν : Fnl K) (g m' : ℕ →₀ K) (x : K)
    (hg : ∀ i ∈ g.support, i < N) (hm : ∀ i ∈ m'.support, i < N) (t : RTree) :
    user (gL_stepTab a N ν g m' x) N t = (gL_stepZ a ν m' x)⁻¹ *
      (gL_pair g (fun s => kser a s t) + gL_pair (gL_resolv a m' x) (fun s => user a s t)) := by
  have hres : ∀ i ∈ (gL_resolv a m' x).support, i < N := by
    intro i hi
    refine hm i ?_
    by_contra h0
    rw [Finsupp.mem_support_iff, gS_resolv_apply, Finsupp.notMem_support_iff.mp h0, zero_mul] at hi
    exact hi rfl
  have hrow : ∀ k ∈ ((gL_stepZ a ν m' x)⁻¹ • (g + gL_rowA a (gL_resolv a m' x))).support, k < N := by
    intro k hk
    rcases Finset.mem_union.mp (Finsupp.support_add (Finsupp.support_smul hk)) with hk | hk
    · exact hg k hk
    · exact gS_rowA_support a hres k hk
  have e : user (gL_stepTab a N ν g m' x) N t =
      gL_pair ((gL_stepZ a ν m' x)⁻¹ • (g + gL_rowA a (gL_resolv a m' x))) (fun k => RK.RTree.ew a t k) := by
    rw [gS_pair_range hrow]
    simp only [user, RK.mulA]
    refine Finset.sum_congr rfl (fun k hk => ?_)
    have hk' := Finset.mem_range.mp hk
    rw [gS_stepTab_N, ew_congr (fun i j _ hi => gS_stepTab_lt a N ν g m' x hi j) t hk']
  rw [e, gS_pair_smul_left, gS_pair_add_left, gS_pair_rowA]
  rfl

/-- `m (C f) = x m f + m' f` for `m = m'(C - x)⁻¹`. -/
theorem gS_sum_resolv_C (a : Tab K) (m' : ℕ →₀ K) (x : K) (hx : ∀ i ∈ m'.support, RK.nodes a i ≠ x)
    (f : ℕ → K) :
    ∑ i ∈ m'.support, m' i * (RK.nodes a i - x)⁻¹ * (RK.nodes a i * f i) =
      x * ∑ i ∈ m'.support, m' i * (RK.nodes a i - x)⁻¹ * f i + gL_pair m' f := by
  rw [gS_pair_eq, Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl (fun i hi => ?_)
  have h : RK.nodes a i - x ≠ 0 := sub_ne_zero.mpr (hx i hi)
  field_simp
  ring

/-- `r (C f) = x r f - m' f` for the row `r = z δ_N - m` (`r (C - x) = -m'`). -/
theorem gS_pair_stepRow_mul (a : Tab K) (N : ℕ) (ν : Fnl K) (m' : ℕ →₀ K) (x : K)
    (hx : ∀ i ∈ m'.support, RK.nodes a i ≠ x) (c' : ℕ → K) (hcN : c' N = x)
    (hc : ∀ i ∈ m'.support, c' i = RK.nodes a i) (f : ℕ → K) :
    gL_pair (gL_stepRow a N ν m' x) (fun i => c' i * f i) =
      x * gL_pair (gL_stepRow a N ν m' x) f - gL_pair m' f := by
  rw [gS_pair_stepRow, gS_pair_stepRow, hcN]
  have e : ∑ i ∈ m'.support, m' i * (RK.nodes a i - x)⁻¹ * (c' i * f i) =
      ∑ i ∈ m'.support, m' i * (RK.nodes a i - x)⁻¹ * (RK.nodes a i * f i) :=
    Finset.sum_congr rfl (fun i hi => by rw [hc i hi])
  rw [e, gS_sum_resolv_C a m' x hx]
  ring

variable {a : Tab K} {j : ℕ} {r r' : ℕ →₀ K} {ν ν' : Fnl K}

/-- First-order part of (1): `∑_s r_s c_s^l (h f'(y(c_s)) e_s)(node ts) = 0` when `l + ∑|tᵢ| ≤ j`, by (R2). -/
theorem gS_linL_pair (h : gN_IsRowN a r j ν) :
    ∀ (ts : List RTree) (l : ℕ), l + RK.RTree.orderL ts ≤ j →
      gL_pair r (fun s => RK.nodes a s ^ l * linL (evalSer (RK.nodes a s) ysol) (serr a s) ts) = 0
  | [] => fun l _ => by simp only [linL, mul_zero]; exact gS_pair_zero_right r
  | t :: ts => fun l hl => by
    rw [gS_orderL_cons] at hl
    have e : (fun s => RK.nodes a s ^ l * linL (evalSer (RK.nodes a s) ysol) (serr a s) (t :: ts)) =
        fun s => ((RK.RTree.gammaL ts : K))⁻¹ * (RK.nodes a s ^ (l + RK.RTree.orderL ts) * serr a s t) +
          ((t.gamma : K))⁻¹ * (RK.nodes a s ^ (l + t.order) *
            linL (evalSer (RK.nodes a s) ysol) (serr a s) ts) := by
      funext s
      rw [linL, gS_prod_evalSer]
      simp only [evalSer, gS_eval_ysol, pow_add]
      ring
    rw [e, gS_pair_add_right, gS_pair_mul_right, gS_pair_mul_right, h.R2 _ t (by omega),
      gS_linL_pair h ts (l + t.order) (by omega)]
    ring

/-! ### Statement (1) (PROOF lines 36–37) -/

/-- **(1)**: `r k = ν(y') mod h^(j+2)`. Proof (PROOF line 37): `k_s = hf(y(c_s) + e_s)` (`kser_eq_hf`,
`user_eq`); for `s` in the support, `e_s = O(h^v)` with `2v ≥ j + 1` (R3), so `hf_add_eq` applies on trees with
`|t| ≤ j + 1`: the zeroth-order term `c_s^(|t|-1) |t|/γ(t)` is handled by (R1) with `d = |t| - 1`, the
first-order term `∑_i e_s(t_i) ∏_{k≠i} c_s^|t_k|/γ(t_k)` by (R2) with `l = |t| - 1 - |t_i|`. -/
theorem gN_kdot [CharZero K] (h : gN_IsRowN a r j ν) (t : RTree) (ht : t.order ≤ j + 1) :
    gL_pair r (fun s => kser a s t) = ν (derivative (ysol t)) := by
  obtain ⟨ts⟩ := t
  have hto := gS_order_node ts
  have hk : ∀ s ∈ r.support, kser a s (.node ts) =
      ((RK.RTree.gammaL ts : K))⁻¹ * RK.nodes a s ^ RK.RTree.orderL ts +
        RK.nodes a s ^ 0 * linL (evalSer (RK.nodes a s) ysol) (serr a s) ts := by
    intro s hs
    have hv : VanBelow (j / 2 + 1) (serr a s) := fun u hu => h.R3 s hs u (by omega)
    have hU : user a s = evalSer (RK.nodes a s) ysol + serr a s := funext (fun u => user_eq a s u)
    rw [kser_eq_hf, hU, hf_add_eq hv _ (by omega), hfLin_node, hf_node, gS_prod_evalSer, pow_zero,
      one_mul]
  rw [gS_pair_congr hk, gS_pair_add_right, gS_linL_pair h ts 0 (by omega), add_zero, gS_pair_mul_right,
    h.R1 (RK.RTree.orderL ts) (by omega), gS_derivative_ysol, gS_gamma_inv_mul_order, gS_fnl_C_mul, hto,
    Nat.add_sub_cancel_left]

/-- `r U = ν(y) mod h^(j+1)`: (R1) for `r y(c)` and (R2) with `l = 0` for `r e`. -/
theorem gN_udot (h : gN_IsRowN a r j ν) (t : RTree) (ht : t.order ≤ j) :
    gL_pair r (fun s => user a s t) = ν (ysol t) := by
  have e : (fun s => user a s t) = fun s => ((t.gamma : K))⁻¹ * RK.nodes a s ^ t.order +
      RK.nodes a s ^ 0 * serr a s t := by
    funext s; rw [user_eq, gS_eval_ysol, pow_zero, one_mul]
  rw [e, gS_pair_add_right, gS_pair_mul_right, h.R1 t.order ht, h.R2 0 t (by omega), add_zero,
    gS_fnl_ysol]

/-! ### The fields of the interface (PROOF line 38) -/

theorem gN_nl_zero (a : Tab K) (j : ℕ) : gN_IsRowN a 0 j 0 := by
  refine ⟨fun d _ => ?_, fun l t _ => ?_, fun s hs => ?_⟩
  · rw [gS_pair_zero_left]; rfl
  · exact gS_pair_zero_left _
  · simp at hs

theorem gN_nl_add (h : gN_IsRowN a r j ν) (h' : gN_IsRowN a r' j ν') :
    gN_IsRowN a (r + r') j (ν + ν') := by
  refine ⟨fun d hd => ?_, fun l t hl => ?_, fun s hs t ht => ?_⟩
  · rw [gS_pair_add_left, h.R1 d hd, h'.R1 d hd, LinearMap.add_apply]
  · rw [gS_pair_add_left, h.R2 l t hl, h'.R2 l t hl, add_zero]
  · rcases Finset.mem_union.mp (Finsupp.support_add hs) with hs | hs
    · exact h.R3 s hs t ht
    · exact h'.R3 s hs t ht

theorem gN_nl_smul (c : K) (h : gN_IsRowN a r j ν) : gN_IsRowN a (c • r) j (c • ν) := by
  refine ⟨fun d hd => ?_, fun l t hl => ?_, fun s hs t ht => ?_⟩
  · rw [gS_pair_smul_left, h.R1 d hd, LinearMap.smul_apply, smul_eq_mul]
  · rw [gS_pair_smul_left, h.R2 l t hl, mul_zero]
  · exact h.R3 s (Finsupp.support_smul hs) t ht

theorem gN_nl_mono {j' : ℕ} (hj : j' ≤ j) (h : gN_IsRowN a r j ν) : gN_IsRowN a r j' ν :=
  ⟨fun d hd => h.R1 d (hd.trans hj), fun l t hl => h.R2 l t (hl.trans hj),
    fun s hs t ht => h.R3 s hs t (ht.trans hj)⟩

theorem gN_nl_congr_fn (hν : ∀ f : K[X], f.natDegree ≤ j → ν f = ν' f) (h : gN_IsRowN a r j ν) :
    gN_IsRowN a r j ν' :=
  ⟨fun d hd => by rw [h.R1 d hd, hν _ ((natDegree_X_pow_le d).trans hd)], h.R2, h.R3⟩

/-- `δ_1` (stage `0`: `U = y₀`, `c = 0`, no error) has every order, with the functional `f(0)`. -/
theorem gN_nl_delta (a : Tab K) (j : ℕ) : gN_IsRowN a (Finsupp.single 0 1) j (gL_evalFn 0) := by
  refine ⟨fun d _ => ?_, fun l t _ => ?_, fun s hs t _ => ?_⟩
  · rw [gS_pair_single, RK.nodes_zero]; simp [gL_evalFn]
  · rw [gS_pair_single, gS_serr_zero]; simp
  · have : s = 0 := by simpa using Finsupp.support_single_subset hs
    rw [this]; exact gS_serr_zero a t

theorem gN_nl_pair_one (h : gN_IsRowN a r j ν) : gL_pair r (fun _ => 1) = ν 1 := by
  have := h.R1 0 (Nat.zero_le _)
  simpa using this

/-- Stage errors of the stages `< N` depend only on the rows `< N` of the tableau (`ew_congr`). -/
theorem gN_serr_congr {a' : Tab K} {N : ℕ} (ha : ∀ i k, k < i → i < N → a' i k = a i k) {s : ℕ}
    (hs : s < N) : serr a' s = serr a s := by
  funext t
  simp only [serr, gS_user_congr ha hs, gS_nodes_congr ha hs]

theorem gN_nl_congr_tab {a' : Tab K} {N : ℕ} (ha : ∀ i k, k < i → i < N → a' i k = a i k)
    (hr : ∀ i ∈ r.support, i < N) (h : gN_IsRowN a r j ν) : gN_IsRowN a' r j ν := by
  have hn : ∀ i ∈ r.support, RK.nodes a' i = RK.nodes a i := fun i hi => gS_nodes_congr ha (hr i hi)
  have he : ∀ i ∈ r.support, serr a' i = serr a i := fun i hi => gN_serr_congr ha (hr i hi)
  refine ⟨fun d hd => ?_, fun l t hl => ?_, fun s hs t ht => ?_⟩
  · rw [← h.R1 d hd]; exact gS_pair_congr (fun i hi => by rw [hn i hi])
  · rw [← h.R2 l t hl]; exact gS_pair_congr (fun i hi => by rw [hn i hi, he i hi])
  · rw [he s hs]; exact h.R3 s hs t ht

theorem gN_nl_acc_congr {a' : Tab K} {N i L : ℕ} (ha : ∀ i k, k < i → i < N → a' i k = a i k)
    (hi : i < N) (h : gN_Acc a i L) : gN_Acc a' i L := by
  unfold gN_Acc
  rw [gN_serr_congr ha hi]
  exact h

/-! ## Adding a stage, nonlinear sense (PROOF lines 40–41) -/

/-- **Step 2, nonlinear sense** (PROOF lines 40–41). Let `j ≥ 1`, `g` and `m'` rows of order `j - 1` on the
stages `< N` with the functionals `ν(J ·)` and `-ν((t - x) ·)`, `x` different from the nodes on the support of
`m'`, and `2 v_s ≥ j + 1` on the support of `m'`. With `m = m'(C - x)^{-1}` and `z = ν(1) + m 1 ≠ 0`, the new
stage `N` (row `(g + m A)/z`) has node `x` (bpL's `gL_nodes_stepTab`), the row `z δ_N - m` has order `j` and
functional `ν`, and `v_N ≥ min(j + 1, v_i on supp m')`.

Proof steps (blueprint Section 3): `r(C - x) = -m'`; (R1) by induction on `d`; `z U_N - m U = ν(1) y₀ + g k`
and (1) for `g` give `r e = 0 mod h^(j+1)`; (R2) for `l ≥ 1` from `r C^l e = x r C^(l-1) e - m' C^(l-1) e`;
`z e_N = m e + r e` gives the valuation. -/
theorem gN_nl_add_stage_val [CharZero K] {N : ℕ} {x : K} {g m' : ℕ →₀ K} (hj : 1 ≤ j)
    (hg : ∀ i ∈ g.support, i < N) (hm : ∀ i ∈ m'.support, i < N)
    (hx : ∀ i ∈ m'.support, RK.nodes a i ≠ x)
    (hv : ∀ i ∈ m'.support, ∀ t : RTree, 2 * t.order ≤ j → serr a i t = 0)
    (hgr : gN_IsRowN a g (j - 1) (gL_jFn ν)) (hmr : gN_IsRowN a m' (j - 1) (gL_shiftFn ν x))
    (hz : gL_stepZ a ν m' x ≠ 0) :
    gN_IsRowN (gL_stepTab a N ν g m' x) (gL_stepRow a N ν m' x) j ν ∧
      ∀ v : ℕ, (∀ i ∈ m'.support, VanBelow v (serr a i)) →
        VanBelow (min (j + 1) v) (serr (gL_stepTab a N ν g m' x) N) := by
  set a' := gL_stepTab a N ν g m' x with ha'
  set z := gL_stepZ a ν m' x with hzdef
  set rr := gL_stepRow a N ν m' x with hrr
  have hagree : ∀ i k, k < i → i < N → a' i k = a i k := fun i k _ hi => gS_stepTab_lt a N ν g m' x hi k
  have hnodes : ∀ i < N, RK.nodes a' i = RK.nodes a i := fun i hi => gS_nodes_congr hagree hi
  have hserr : ∀ i < N, serr a' i = serr a i := fun i hi => gN_serr_congr hagree hi
  have huser : ∀ i < N, user a' i = user a i := fun i hi => gS_user_congr hagree hi
  -- the node of the new stage
  have hcN : RK.nodes a' N = x := by
    rw [gS_nodes_eq_user_leaf, ha', gS_user_stepTab_N a N ν g m' x hg hm, gS_pair_resolv]
    have h1 : gL_pair g (fun s => kser a s RK.leaf) = ν X := by
      have := hgr.R1 0 (Nat.zero_le _)
      rw [gL_jFn, LinearMap.comp_apply, RK.polyJ_X_pow] at this
      simp only [pow_zero, Nat.cast_zero, zero_add, inv_one, map_one, one_mul, pow_one] at this
      rw [show (fun s => kser a s RK.leaf) = fun _ => (1 : K) from funext fun s => by
        simp [kser, RK.ew_leaf], this]
    have h2 : gL_pair m' (fun _ => (1 : K)) = -(ν X) + x * ν 1 := by
      have := hmr.R1 0 (Nat.zero_le _)
      rw [gL_shiftFn, LinearMap.neg_apply, gL_mulFn, LinearMap.comp_apply, LinearMap.mulLeft_apply,
        pow_zero, mul_one, map_sub, show (C x : K[X]) = C x * 1 by rw [mul_one], gS_fnl_C_mul] at this
      simp only [pow_zero] at this
      rw [this]; ring
    have h3 : ∑ i ∈ m'.support, m' i * (RK.nodes a i - x)⁻¹ * user a i RK.leaf =
        x * ∑ i ∈ m'.support, m' i * (RK.nodes a i - x)⁻¹ * 1 + gL_pair m' (fun _ => 1) := by
      rw [← gS_sum_resolv_C a m' x hx]
      exact Finset.sum_congr rfl (fun i _ => by rw [← gS_nodes_eq_user_leaf, mul_one])
    rw [h1, h3, h2]
    have hz' := gS_stepZ_eq a ν m' x
    rw [← hzdef] at hz'
    simp only [mul_one]
    rw [show ν X + (x * ∑ i ∈ m'.support, m' i * (RK.nodes a i - x)⁻¹ + (-(ν X) + x * ν 1)) = z * x by
      rw [hz']; ring, ← mul_assoc, inv_mul_cancel₀ hz, one_mul]
  have hcm : ∀ i ∈ m'.support, RK.nodes a' i = RK.nodes a i := fun i hi => hnodes i (hm i hi)
  -- (R1)
  have hR1 : ∀ d ≤ j, gL_pair rr (fun s => RK.nodes a' s ^ d) = ν (X ^ d) := by
    intro d
    induction d with
    | zero =>
      intro _
      rw [hrr, gS_pair_stepRow, gS_stepZ_eq]
      simp only [pow_zero, mul_one]
      ring
    | succ d ih =>
      intro hd
      have e : (fun s => RK.nodes a' s ^ (d + 1)) = fun s => RK.nodes a' s * RK.nodes a' s ^ d :=
        funext fun s => pow_succ' _ _
      rw [e, hrr, gS_pair_stepRow_mul a N ν m' x hx _ hcN hcm, ← hrr, ih (by omega),
        gS_pair_congr (r := m') (v := fun s => RK.nodes a' s ^ d) (w := fun s => RK.nodes a s ^ d)
          (fun i hi => by rw [hcm i hi]), hmr.R1 d (by omega)]
      rw [gL_shiftFn, LinearMap.neg_apply, gL_mulFn, LinearMap.comp_apply, LinearMap.mulLeft_apply,
        sub_mul, map_sub, ← pow_succ', gS_fnl_C_mul]
      ring
  -- `r U = ν(y)`
  have hU : ∀ t : RTree, t.order ≤ j → gL_pair rr (fun s => user a' s t) = ν (ysol t) := by
    intro t ht
    rw [hrr, gS_pair_stepRow, ha', gS_user_stepTab_N a N ν g m' x hg hm, gS_pair_resolv, ← ha', ← hzdef]
    have e : ∑ i ∈ m'.support, m' i * (RK.nodes a i - x)⁻¹ * user a' i t =
        ∑ i ∈ m'.support, m' i * (RK.nodes a i - x)⁻¹ * user a i t :=
      Finset.sum_congr rfl (fun i hi => by rw [huser i (hm i hi)])
    rw [e, ← mul_assoc, mul_inv_cancel₀ hz, one_mul, add_sub_cancel_right,
      gN_kdot hgr t (by omega), gL_jFn, LinearMap.comp_apply, gS_polyJ_derivative_ysol]
  -- (R2)
  have hR2 : ∀ (l : ℕ) (t : RTree), l + t.order ≤ j →
      gL_pair rr (fun s => RK.nodes a' s ^ l * serr a' s t) = 0 := by
    intro l
    induction l with
    | zero =>
      intro t ht
      have e : (fun s => RK.nodes a' s ^ 0 * serr a' s t) =
          fun s => user a' s t + (-((t.gamma : K))⁻¹) * RK.nodes a' s ^ t.order :=
        funext fun s => by rw [serr, gS_eval_ysol]; ring
      rw [e, gS_pair_add_right, gS_pair_mul_right, hU t (by omega), hR1 t.order (by omega), gS_fnl_ysol]
      ring
    | succ l ih =>
      intro t ht
      have e : (fun s => RK.nodes a' s ^ (l + 1) * serr a' s t) =
          fun s => RK.nodes a' s * (RK.nodes a' s ^ l * serr a' s t) := funext fun s => by ring
      rw [e, hrr, gS_pair_stepRow_mul a N ν m' x hx _ hcN hcm, ← hrr, ih t (by omega), mul_zero,
        zero_sub, neg_eq_zero,
        gS_pair_congr (r := m') (w := fun s => RK.nodes a s ^ l * serr a s t)
          (fun i hi => by rw [hcm i hi, hserr i (hm i hi)])]
      exact hmr.R2 l t (by omega)
  -- the stage error of the new stage
  have hval : ∀ t : RTree, t.order ≤ j → (∀ i ∈ m'.support, serr a i t = 0) → serr a' N t = 0 := by
    intro t ht h0
    have h1 := hR2 0 t (by omega)
    rw [show (fun s => RK.nodes a' s ^ 0 * serr a' s t) = fun s => serr a' s t from
      funext fun s => by rw [pow_zero, one_mul], hrr, gS_pair_stepRow] at h1
    have h2 : ∑ i ∈ m'.support, m' i * (RK.nodes a i - x)⁻¹ * serr a' i t = 0 :=
      Finset.sum_eq_zero (fun i hi => by rw [hserr i (hm i hi), h0 i hi, mul_zero])
    rw [h2, sub_zero] at h1
    exact (mul_eq_zero.mp h1).resolve_left hz
  -- (R3)
  have hR3 : ∀ s ∈ rr.support, ∀ t : RTree, 2 * t.order ≤ j → serr a' s t = 0 := by
    intro s hs t ht
    by_cases hsN : s = N
    · rw [hsN]; exact hval t (by omega) (fun i hi => hv i hi t ht)
    · have hs' : s ∈ m'.support := by
        rw [Finsupp.mem_support_iff] at hs ⊢
        intro h0
        apply hs
        rw [hrr, gL_stepRow, Finsupp.sub_apply, Finsupp.smul_apply, Finsupp.single_apply,
          ite_eq_right (Ne.symm hsN), gS_resolv_apply, h0]
        simp
      rw [hserr s (hm s hs')]
      exact hv s hs' t ht
  refine ⟨⟨hR1, hR2, hR3⟩, fun v hvv t ht => ?_⟩
  have ht' := lt_min_iff.mp ht
  exact hval t (by omega) (fun i hi => hvv i hi t ht'.2)

/-- The `add_stage` field: with `v_s ≥ L + 1` on the support of `m'`, `L ≤ j ≤ 2L + 1`, the side condition
`2 v_s ≥ j + 1` holds and the new stage again has `v ≥ L + 1` (PROOF line 44). -/
theorem gN_nl_add_stage [CharZero K] {N L : ℕ} {x : K} {g m' : ℕ →₀ K} (hj : 1 ≤ j) (hLj : L ≤ j)
    (hfit : j ≤ 2 * L + 1) (hg : ∀ i ∈ g.support, i < N) (hm : ∀ i ∈ m'.support, i < N)
    (hx : ∀ i ∈ m'.support, RK.nodes a i ≠ x) (hacc : ∀ i ∈ m'.support, gN_Acc a i L)
    (hgr : gN_IsRowN a g (j - 1) (gL_jFn ν)) (hmr : gN_IsRowN a m' (j - 1) (gL_shiftFn ν x))
    (hz : gL_stepZ a ν m' x ≠ 0) :
    gN_IsRowN (gL_stepTab a N ν g m' x) (gL_stepRow a N ν m' x) j ν ∧
      gN_Acc (gL_stepTab a N ν g m' x) N L := by
  have hv : ∀ i ∈ m'.support, ∀ t : RTree, 2 * t.order ≤ j → serr a i t = 0 :=
    fun i hi t ht => hacc i hi t (by omega)
  obtain ⟨h1, h2⟩ := gN_nl_add_stage_val hj hg hm hx hv hgr hmr hz
  refine ⟨h1, ?_⟩
  have := h2 (L + 1) hacc
  rwa [show min (j + 1) (L + 1) = L + 1 by omega] at this

/-! ## The nonlinear row notion -/

/-- **The nonlinear sense as a `RowNotion`** (PROOF steps 1, 2): `Acc a s L` is `v_s ≥ L + 1`, `Fits j L` is
`j ≤ 2L + 1`. Requires characteristic 0 (statement (1) divides by `|t|`). -/
def gN_nlNotion [CharZero K] : RowNotion K where
  IsRow := gN_IsRowN
  Acc := gN_Acc
  Fits := fun j L => j ≤ 2 * L + 1
  fits_mono := fun hj hf => le_trans hj hf
  zero := gN_nl_zero
  add := gN_nl_add
  smul := gN_nl_smul
  mono := gN_nl_mono
  congr_fn := gN_nl_congr_fn
  delta := gN_nl_delta
  pair_one := gN_nl_pair_one
  congr_tab := gN_nl_congr_tab
  acc_congr := gN_nl_acc_congr
  add_stage := fun hj hLj hfit hg hm hx hacc hgr hmr hz =>
    gN_nl_add_stage hj hLj hfit hg hm hx hacc hgr hmr hz

end RKGen

end
