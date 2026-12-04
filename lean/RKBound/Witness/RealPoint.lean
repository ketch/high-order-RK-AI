import RKBound.Witness.Arith
import RKBound.Witness.Data.Tower

/-!
# Witness: a real point of the tower (blueprint Section 4.4)

`t₀` is a root of `F` in the isolating interval `[lo, hi]` (generated in
`RKBound/Witness/Data/Tower.lean`; `F(lo) < 0 < F(hi)`, `0 ≤ lo`), obtained by the intermediate
value theorem. `y₀ = (P₁(t₀) + √D(t₀))/2` with `D = P₁² + 4P₀`; `D(t₀) > 0` follows from a
termwise rational lower bound of `D` on `[lo, hi]` (valid because `0 ≤ lo`). The sign and
positivity facts are exact rational computations checked by the kernel.
-/

open Finset BigOperators

namespace RK.Witness

/-- Termwise lower bound of `p(t)` for `0 ≤ lo ≤ t ≤ hi`: nonnegative coefficients at `lo`,
negative ones at `hi`. -/
def termLB (p : Q) (lo hi : ℚ) : ℚ :=
  ((List.range p.length).map fun k =>
    if 0 ≤ p.getD k 0 then p.getD k 0 * lo ^ k else p.getD k 0 * hi ^ k).sum

/-- The discriminant `D = P₁² + 4 P₀` as a coefficient list. -/
def Dq (T : Tower) : Q := padd (pmul T.P1 T.P1) (pscale 4 T.P0)

/-! ## Kernel-checked rational facts -/

theorem lo_nonneg : (0 : ℚ) ≤ lo := by decide +kernel

theorem lo_le_hi : lo ≤ hi := by decide +kernel

theorem F_lo_neg : evalQ lo tw.Fq < 0 := by decide +kernel

theorem F_hi_pos : 0 < evalQ hi tw.Fq := by decide +kernel

theorem D_lb_pos : 0 < termLB (Dq tw) lo hi := by decide +kernel

theorem tw_F8_ne : tw.F8 ≠ 0 := by decide +kernel

/-! ## Hand-written lemmas -/

theorem rp_evalQ_append_single {K : Type*} [Field K] [CharZero K] (t : K) (p : Q) (a : ℚ) :
    evalQ t (p ++ [a]) = evalQ t p + (a : K) * t ^ p.length := by
  induction p with
  | nil => simp [evalQ]
  | cons b p ih =>
    simp only [List.cons_append, evalQ, ih, List.length_cons]
    ring

theorem rp_evalQ_map_div {K : Type*} [Field K] [CharZero K] (t : K) (p : Q) (d : ℚ) :
    evalQ t (p.map fun c => -c / d) = -evalQ t p / (d : K) := by
  induction p with
  | nil => simp [evalQ]
  | cons b p ih =>
    simp only [List.map_cons, evalQ, ih]
    push_cast
    ring

theorem rp_list_sum_range (f : ℕ → ℚ) (n : ℕ) :
    ((List.range n).map f).sum = ∑ k ∈ Finset.range n, f k := by
  induction n with
  | zero => simp
  | succ n ih => simp [List.range_succ, Finset.sum_range_succ, ih]

theorem evalQ_cast (q : ℚ) (p : Q) : evalQ ((q : ℚ) : ℝ) p = ((evalQ q p : ℚ) : ℝ) := by
  induction p with
  | nil => simp [evalQ]
  | cons a p ih => simp [evalQ, ih]

theorem continuous_evalQ (p : Q) : Continuous fun t : ℝ => evalQ t p := by
  induction p with
  | nil => simpa [evalQ] using (continuous_const : Continuous fun _ : ℝ => (0 : ℝ))
  | cons a p ih =>
    simp only [evalQ]
    exact continuous_const.add (continuous_id.mul ih)

theorem exists_t0 : ∃ t ∈ Set.Icc (lo : ℝ) hi, evalQ t tw.Fq = 0 := by
  have hle : (lo : ℝ) ≤ hi := by exact_mod_cast lo_le_hi
  have h1 : evalQ (lo : ℝ) tw.Fq < 0 := by
    rw [evalQ_cast]; exact_mod_cast F_lo_neg
  have h2 : 0 < evalQ (hi : ℝ) tw.Fq := by
    rw [evalQ_cast]; exact_mod_cast F_hi_pos
  have hmem : (0 : ℝ) ∈ Set.Icc (evalQ (lo : ℝ) tw.Fq) (evalQ (hi : ℝ) tw.Fq) :=
    ⟨h1.le, h2.le⟩
  obtain ⟨t, ht, hF⟩ :=
    intermediate_value_Icc hle (continuous_evalQ tw.Fq).continuousOn hmem
  exact ⟨t, ht, hF⟩

theorem hmon_of_root {K : Type*} [Field K] [CharZero K] (T : Tower) (hF8 : T.F8 ≠ 0) {t : K}
    (h : evalQ t T.Fq = 0) : t ^ 8 = evalQ t T.negFmD.reverse := by
  set L : Q := T.FdL.reverse.map fun c : ℤ => (c : ℚ) with hL
  have hlen : L.length = 8 := by simp [hL, T.hlen]
  have hF : T.Fq = L ++ [((T.F8 : ℤ) : ℚ)] := by
    simp [Tower.Fq, hL, List.map_append]
  have hN : T.negFmD.reverse = L.map fun c => -c / (T.F8 : ℚ) := by
    simp [Tower.negFmD, hL, List.map_reverse, List.map_map, Function.comp_def]
  rw [hF, rp_evalQ_append_single, hlen] at h
  rw [hN, rp_evalQ_map_div]
  have hF8 : ((T.F8 : ℚ) : K) ≠ 0 := by exact_mod_cast hF8
  rw [eq_div_iff hF8]
  push_cast at h ⊢
  linear_combination h

theorem termLB_le (p : Q) {l h : ℚ} {t : ℝ} (h0 : 0 ≤ l) (hl : (l : ℝ) ≤ t) (hh : t ≤ (h : ℝ)) :
    ((termLB p l h : ℚ) : ℝ) ≤ evalQ t p := by
  have ht0 : (0 : ℝ) ≤ t := le_trans (by exact_mod_cast h0) hl
  rw [termLB, rp_list_sum_range, evalQ_eq_sum, Rat.cast_sum]
  refine Finset.sum_le_sum fun k _ => ?_
  split_ifs with hc
  · push_cast
    have : (l : ℝ) ^ k ≤ t ^ k := pow_le_pow_left₀ (by exact_mod_cast h0) hl k
    exact mul_le_mul_of_nonneg_left this (by exact_mod_cast hc)
  · push_cast
    have : t ^ k ≤ (h : ℝ) ^ k := pow_le_pow_left₀ ht0 hh k
    have hc' : ((p.getD k 0 : ℚ) : ℝ) ≤ 0 := by exact_mod_cast (le_of_lt (not_le.mp hc))
    exact mul_le_mul_of_nonpos_left this hc'

theorem D_eval {K : Type*} [Field K] [CharZero K] (T : Tower) (t : K) :
    evalQ t (Dq T) = evalQ t T.P1 ^ 2 + 4 * evalQ t T.P0 := by
  rw [Dq, evalQ_padd, evalQ_pmul, evalQ_pscale]
  push_cast
  ring

theorem exists_y0 (T : Tower) {t : ℝ} (hD : 0 ≤ evalQ t (Dq T)) :
    ∃ y : ℝ, y ^ 2 = evalQ t T.P1 * y + evalQ t T.P0 := by
  refine ⟨(evalQ t T.P1 + Real.sqrt (evalQ t (Dq T))) / 2, ?_⟩
  have hs : Real.sqrt (evalQ t (Dq T)) ^ 2 = evalQ t T.P1 ^ 2 + 4 * evalQ t T.P0 := by
    rw [Real.sq_sqrt hD, D_eval]
  linear_combination hs / 4

/-- A real point of the tower (proved here from the lemmas above). -/
theorem real_point : ∃ t y : ℝ, IsPoint tw t y := by
  obtain ⟨t, ⟨hlo, hhi⟩, hF⟩ := exists_t0
  have hD : 0 ≤ evalQ t (Dq tw) := by
    have h1 := termLB_le (Dq tw) lo_nonneg hlo hhi
    have h2 : (0 : ℝ) < ((termLB (Dq tw) lo hi : ℚ) : ℝ) := by exact_mod_cast D_lb_pos
    linarith
  obtain ⟨y, hy⟩ := exists_y0 tw hD
  exact ⟨t, y, hmon_of_root tw tw_F8_ne hF, hy⟩

end RK.Witness
