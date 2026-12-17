import RKGen.Spec

/-!
# Index functions of the pipeline (part bpL)

Source: `realization/nonlinear/PROOF.md` (PROOF), step 3, lines 45–46 and 59 ("Count"), step 3', line 62.
Blueprint: `lean/notes/gen/linear_blueprint.md`, Section 4.1. Counting functions `tri`, `rnum`, `Delta`, `tauCnt`
are those of `RKGen/Spec.lean` (part arith).

* `gL_top K' = h' = K' + r_{K'} - 1`, the number of the last layer.
* `gL_front q n = f_n = max(q, #{i ≥ 1 : i + r_i - 1 ≤ n})`, the front after layer `n` (`f_q = q`).
* Layer `n` (`q < n ≤ h'`) has the stages with labels `i = f_{n-1}+1, …, n`; label `i` has order `min(i, K')`.
* `gL_IsTri f`: `f` is a triangular number (the predicate of `tauCnt`).

All statements below were tested in Python for `K' < 80`, `q < K'` (blueprint Section 4.1).
-/

open Finset

namespace RKGen

/-- `h' = K' + r_{K'} - 1`. -/
def gL_top (K' : ℕ) : ℕ := K' + rnum K' - 1

/-- `f_n = max(q, #{i ≥ 1 : i + r_i - 1 ≤ n})`. -/
def gL_front (q n : ℕ) : ℕ := max q ((Icc 1 n).filter (fun i => i + rnum i ≤ n + 1)).card

/-- `f` is triangular (the filter predicate of `tauCnt`). -/
def gL_IsTri (f : ℕ) : Prop := ∃ m < f + 1, tri m = f

instance (f : ℕ) : Decidable (gL_IsTri f) := by unfold gL_IsTri; infer_instance

theorem gL_front_self (q : ℕ) : gL_front q q = q := by
  sorry

theorem gL_le_front (q n : ℕ) : q ≤ gL_front q n := le_max_left _ _

theorem gL_front_mono (q : ℕ) {n n' : ℕ} (h : n ≤ n') : gL_front q n ≤ gL_front q n' := by
  sorry

theorem gL_front_succ_le (q n : ℕ) : gL_front q (n + 1) ≤ gL_front q n + 1 := by
  sorry

/-- `f_n ≤ n` for `n ≥ q`. -/
theorem gL_front_le_self {q n : ℕ} (h : q ≤ n) : gL_front q n ≤ n := by
  sorry

/-- `f_n ≤ K'` for `n ≤ h'`. -/
theorem gL_front_le_K {q K' n : ℕ} (hq : q ≤ K') (hn : n ≤ gL_top K') : gL_front q n ≤ K' := by
  sorry

/-- `f_{h'} = K'` (PROOF line 45). -/
theorem gL_front_top {q K' : ℕ} (hq : q < K') : gL_front q (gL_top K') = K' := by
  sorry

/-- When the front moves at layer `n` to `i = f_{n-1} + 1`, then `T(n - i + 1) ≥ i` (PROOF line 50). -/
theorem gL_front_move {q n : ℕ} (hn : q < n) (hmove : gL_front q n = gL_front q (n - 1) + 1) :
    gL_front q n ≤ tri (n - gL_front q n + 1) := by
  sorry

/-- The front `f > q` is reached exactly after layer `f + r_f - 1` (PROOF line 62). -/
theorem gL_front_first {q K' f : ℕ} (hqf : q < f) (hfK : f ≤ K') :
    gL_front q (f + rnum f - 1) = f ∧ gL_front q (f + rnum f - 2) = f - 1 := by
  sorry

/-- A layer starting at the front 0 is layer 1 (and `q = 0`). -/
theorem gL_front_zero {q n : ℕ} (hn : q < n) (h0 : gL_front q (n - 1) = 0) : q = 0 ∧ n = 1 := by
  sorry

/-- A non-triangular `f ≥ 1` has `T(r_f) ≥ f + 1` (the surplus of PROOF step 3'). -/
theorem gL_tri_rnum_of_not_tri {f : ℕ} (hf : ¬ gL_IsTri f) : f + 1 ≤ tri (rnum f) := by
  sorry

/-- **Count** (PROOF line 59): the layers `q+1, …, h'` contain `Δ(q, K')` stages. -/
theorem gL_layers_count {q K' : ℕ} (hq : q < K') :
    ∑ n ∈ Ioc q (gL_top K'), (n - gL_front q (n - 1)) = Delta q K' := by
  sorry

/-- The free stages at the triangular fronts `q < f < K'` number `τ(q, K')`. -/
theorem gL_free_count_tri (q K' : ℕ) :
    ((Ioc q K').filter (fun f => f < K' ∧ gL_IsTri f)).card = tauCnt q K' := by
  sorry

/-- With a free stage at every front `q < f ≤ K'` there are `K' - q` of them. -/
theorem gL_free_count_all (q K' : ℕ) : ((Ioc q K').filter (fun _ => True)).card = K' - q := by
  sorry

end RKGen
