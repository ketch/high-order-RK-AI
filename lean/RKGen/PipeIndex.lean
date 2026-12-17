import RKGen.Spec
import RKGen.Count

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

/-! ## Helpers: the count `#{1 ≤ i ≤ n : i + r_i ≤ n + 1}` -/

/-- `#{1 ≤ i ≤ n : i + r_i ≤ n + 1}`. -/
def gP_ix_cnt (n : ℕ) : ℕ := ((Icc 1 n).filter (fun i => i + rnum i ≤ n + 1)).card

theorem gP_ix_front_eq (q n : ℕ) : gL_front q n = max q (gP_ix_cnt n) := rfl

theorem gP_ix_g_mono {i j : ℕ} (h : i ≤ j) : i + rnum i ≤ j + rnum j := by
  have := ga_rnum_mono h
  omega

theorem gP_ix_cnt_le (n : ℕ) : gP_ix_cnt n ≤ n :=
  (card_filter_le _ _).trans (by rw [Nat.card_Icc]; omega)

/-- Since `i ↦ i + r_i` is monotone, `m ≤ #{…}` iff `m + r_m ≤ n + 1` (for `m ≥ 1`). -/
theorem gP_ix_le_cnt {m n : ℕ} (hm : 1 ≤ m) : m ≤ gP_ix_cnt n ↔ m + rnum m ≤ n + 1 := by
  constructor
  · intro h
    by_contra hc
    have hsub : (Icc 1 n).filter (fun i => i + rnum i ≤ n + 1) ⊆ Icc 1 (m - 1) := by
      intro i hi
      simp only [mem_filter, mem_Icc] at hi ⊢
      refine ⟨hi.1.1, ?_⟩
      by_contra h'
      have := gP_ix_g_mono (show m ≤ i by omega)
      omega
    have := card_le_card hsub
    rw [Nat.card_Icc] at this
    unfold gP_ix_cnt at h
    omega
  · intro h
    have hsub : Icc 1 m ⊆ (Icc 1 n).filter (fun i => i + rnum i ≤ n + 1) := by
      intro i hi
      simp only [mem_filter, mem_Icc] at hi ⊢
      have h1 := gP_ix_g_mono hi.2
      have h2 := ga_one_le_rnum hi.1
      exact ⟨⟨hi.1, by omega⟩, by omega⟩
    have := card_le_card hsub
    rw [Nat.card_Icc] at this
    unfold gP_ix_cnt
    omega

theorem gP_ix_cnt_mono {n n' : ℕ} (h : n ≤ n') : gP_ix_cnt n ≤ gP_ix_cnt n' := by
  rcases Nat.eq_zero_or_pos (gP_ix_cnt n) with h0 | hpos
  · rw [h0]; exact Nat.zero_le _
  · exact (gP_ix_le_cnt hpos).2 (((gP_ix_le_cnt hpos).1 le_rfl).trans (by omega))

/-- `f_{n-1} < i` iff `q < i` and `n < i + r_i` (for `n, i ≥ 1`). -/
theorem gP_ix_front_lt {q n i : ℕ} (hn : 1 ≤ n) (hi : 1 ≤ i) :
    gL_front q (n - 1) < i ↔ q < i ∧ n < i + rnum i := by
  rw [gP_ix_front_eq, max_lt_iff]
  have key := gP_ix_le_cnt (n := n - 1) hi
  constructor
  · rintro ⟨h1, h2⟩
    refine ⟨h1, ?_⟩
    by_contra hc
    have := key.2 (by omega)
    omega
  · rintro ⟨h1, h2⟩
    refine ⟨h1, ?_⟩
    by_contra hc
    have := key.1 (by omega)
    omega

/-- `Σ_{a < i ≤ a + d} (a + d + 1 - i) = T(d)`. -/
theorem gP_ix_sum_tri (a d : ℕ) : ∑ i ∈ Ioc a (a + d), (a + d + 1 - i) = tri d := by
  induction d with
  | zero => simp [tri]
  | succ d ih =>
    rw [show a + (d + 1) = a + d + 1 by omega, sum_Ioc_succ_top (by omega)]
    have : ∑ i ∈ Ioc a (a + d), (a + d + 1 + 1 - i) =
        ∑ i ∈ Ioc a (a + d), (a + d + 1 - i) + ∑ i ∈ Ioc a (a + d), 1 := by
      rw [← sum_add_distrib]
      apply sum_congr rfl
      intro i hi
      rw [mem_Ioc] at hi
      omega
    rw [this, ih, ga_tri_succ, sum_const, Nat.card_Ioc, smul_eq_mul]
    omega

theorem gL_front_self (q : ℕ) : gL_front q q = q := by
  rw [gP_ix_front_eq]
  exact max_eq_left (gP_ix_cnt_le q)

theorem gL_le_front (q n : ℕ) : q ≤ gL_front q n := le_max_left _ _

theorem gL_front_mono (q : ℕ) {n n' : ℕ} (h : n ≤ n') : gL_front q n ≤ gL_front q n' := by
  rw [gP_ix_front_eq, gP_ix_front_eq]
  exact max_le_max le_rfl (gP_ix_cnt_mono h)

theorem gL_front_succ_le (q n : ℕ) : gL_front q (n + 1) ≤ gL_front q n + 1 := by
  have key : gP_ix_cnt (n + 1) ≤ gP_ix_cnt n + 1 := by
    rcases Nat.lt_or_ge (gP_ix_cnt (n + 1)) 2 with h | h
    · omega
    · have h1 := (gP_ix_le_cnt (m := gP_ix_cnt (n + 1)) (n := n + 1) (by omega)).1 le_rfl
      have h2 := ga_rnum_mono (Nat.sub_le (gP_ix_cnt (n + 1)) 1)
      have h3 := (gP_ix_le_cnt (m := gP_ix_cnt (n + 1) - 1) (n := n) (by omega)).2 (by omega)
      omega
  rw [gP_ix_front_eq, gP_ix_front_eq]
  omega

/-- `f_n ≤ n` for `n ≥ q`. -/
theorem gL_front_le_self {q n : ℕ} (h : q ≤ n) : gL_front q n ≤ n := by
  rw [gP_ix_front_eq]
  exact max_le h (gP_ix_cnt_le n)

/-- `f_n ≤ K'` for `n ≤ h'`. -/
theorem gL_front_le_K {q K' n : ℕ} (hq : q ≤ K') (hn : n ≤ gL_top K') : gL_front q n ≤ K' := by
  have hc : gP_ix_cnt n ≤ K' := by
    by_contra hc
    have h1 := (gP_ix_le_cnt (m := K' + 1) (n := n) (by omega)).1 (by omega)
    have h2 := ga_rnum_mono (show K' ≤ K' + 1 by omega)
    have h3 := ga_one_le_rnum (i := K' + 1) (by omega)
    unfold gL_top at hn
    omega
  rw [gP_ix_front_eq]
  exact max_le hq hc

/-- `f_{h'} = K'` (PROOF line 45). -/
theorem gL_front_top {q K' : ℕ} (hq : q < K') : gL_front q (gL_top K') = K' := by
  have hK1 : 1 ≤ rnum K' := ga_one_le_rnum (by omega)
  have h1 : K' ≤ gP_ix_cnt (gL_top K') := (gP_ix_le_cnt (by omega)).2 (by unfold gL_top; omega)
  refine le_antisymm (gL_front_le_K hq.le le_rfl) ?_
  rw [gP_ix_front_eq]
  exact h1.trans (le_max_right _ _)

/-- When the front moves at layer `n` to `i = f_{n-1} + 1`, then `T(n - i + 1) ≥ i` (PROOF line 50). -/
theorem gL_front_move {q n : ℕ} (hn : q < n) (hmove : gL_front q n = gL_front q (n - 1) + 1) :
    gL_front q n ≤ tri (n - gL_front q n + 1) := by
  rw [gP_ix_front_eq, gP_ix_front_eq] at hmove
  rw [gP_ix_front_eq]
  have hc : max q (gP_ix_cnt n) = gP_ix_cnt n := by omega
  rw [hc]
  have hi : 1 ≤ gP_ix_cnt n := by omega
  have h1 := (gP_ix_le_cnt (n := n) hi).1 le_rfl
  have h2 := ga_le_tri_rnum (gP_ix_cnt n)
  exact h2.trans (ga_tri_mono (by omega))

/-- The front `f > q` is reached exactly after layer `f + r_f - 1` (PROOF line 62). -/
theorem gL_front_first {q f : ℕ} (hqf : q < f) :
    gL_front q (f + rnum f - 1) = f ∧ gL_front q (f + rnum f - 2) = f - 1 := by
  have hr := ga_one_le_rnum (i := f) (by omega)
  have hm := ga_rnum_mono (show f ≤ f + 1 by omega)
  have hm' := ga_rnum_mono (Nat.sub_le f 1)
  have a1 : f ≤ gP_ix_cnt (f + rnum f - 1) := (gP_ix_le_cnt (by omega)).2 (by omega)
  have a2 : ¬ (f + 1 ≤ gP_ix_cnt (f + rnum f - 1)) := fun h => by
    have := (gP_ix_le_cnt (by omega)).1 h
    omega
  have b1 : f - 1 ≤ gP_ix_cnt (f + rnum f - 2) := by
    rcases Nat.lt_or_ge (f - 1) 1 with h | h
    · omega
    · exact (gP_ix_le_cnt h).2 (by omega)
  have b2 : ¬ (f ≤ gP_ix_cnt (f + rnum f - 2)) := fun h => by
    have := (gP_ix_le_cnt (by omega)).1 h
    omega
  rw [gP_ix_front_eq, gP_ix_front_eq]
  omega

/-- A layer starting at the front 0 is layer 1 (and `q = 0`). -/
theorem gL_front_zero {q n : ℕ} (hn : q < n) (h0 : gL_front q (n - 1) = 0) : q = 0 ∧ n = 1 := by
  rw [gP_ix_front_eq] at h0
  have hq : q = 0 := by omega
  refine ⟨hq, ?_⟩
  by_contra hne
  have hr1 : rnum 1 = 1 := by decide
  have := (gP_ix_le_cnt (m := 1) (n := n - 1) le_rfl).2 (by omega)
  omega

/-- A non-triangular `f ≥ 1` has `T(r_f) ≥ f + 1` (the surplus of PROOF step 3'). -/
theorem gL_tri_rnum_of_not_tri {f : ℕ} (hf : ¬ gL_IsTri f) : f + 1 ≤ tri (rnum f) := by
  have h1 := ga_le_tri_rnum f
  by_contra hc
  apply hf
  have := ga_rnum_le_self f
  exact ⟨rnum f, by omega, by omega⟩

/-- **Count** (PROOF line 59): the layers `q+1, …, h'` contain `Δ(q, K')` stages. -/
theorem gL_layers_count {q K' : ℕ} (hq : q < K') :
    ∑ n ∈ Ioc q (gL_top K'), (n - gL_front q (n - 1)) = Delta q K' := by
  set h' := gL_top K' with hh'
  have hK1 : 1 ≤ rnum K' := ga_one_le_rnum (by omega)
  have hh'eq : h' = K' + rnum K' - 1 := rfl
  have step1 : ∀ n ∈ Ioc q h', n - gL_front q (n - 1) =
      ((Ioc q h').filter (fun i => gL_front q (n - 1) < i ∧ i ≤ n)).card := by
    intro n hn
    rw [mem_Ioc] at hn
    have hfl : gL_front q (n - 1) ≤ n - 1 := gL_front_le_self (by omega)
    have hfq : q ≤ gL_front q (n - 1) := gL_le_front _ _
    have : (Ioc q h').filter (fun i => gL_front q (n - 1) < i ∧ i ≤ n) = Ioc (gL_front q (n - 1)) n := by
      ext i
      simp only [mem_filter, mem_Ioc]
      omega
    rw [this, Nat.card_Ioc]
  have step2 : ∀ i ∈ Ioc q h',
      ((Ioc q h').filter (fun n => gL_front q (n - 1) < i ∧ i ≤ n)).card =
        if i ≤ K' then rnum i else h' + 1 - i := by
    intro i hi
    rw [mem_Ioc] at hi
    have : (Ioc q h').filter (fun n => gL_front q (n - 1) < i ∧ i ≤ n) =
        Ico i (min (h' + 1) (i + rnum i)) := by
      ext n
      simp only [mem_filter, mem_Ioc, mem_Ico, lt_min_iff]
      constructor
      · rintro ⟨⟨hqn, hnh⟩, hlt, hin⟩
        have := (gP_ix_front_lt (q := q) (by omega) (by omega)).1 hlt
        omega
      · rintro ⟨hin, hlt1, hlt2⟩
        exact ⟨⟨by omega, by omega⟩, (gP_ix_front_lt (by omega) (by omega)).2 ⟨by omega, hlt2⟩, hin⟩
    rw [this, Nat.card_Ico]
    split_ifs with hik
    · have := ga_rnum_mono hik
      rw [min_eq_right (by omega)]
      omega
    · have := ga_rnum_mono (show K' ≤ i by omega)
      rw [min_eq_left (by omega)]
  have hsplit : ∀ i ∈ Ioc q h',
      (∑ n ∈ Ioc q h', if gL_front q (n - 1) < i ∧ i ≤ n then 1 else 0) =
        if i ≤ K' then rnum i else h' + 1 - i := fun i hi =>
    (card_filter (fun n => gL_front q (n - 1) < i ∧ i ≤ n) _).symm.trans (step2 i hi)
  rw [sum_congr rfl step1]
  simp_rw [card_filter]
  rw [sum_comm]
  refine (sum_congr rfl hsplit).trans ?_
  have hKh : K' ≤ h' := by omega
  rw [← sum_Ioc_consecutive _ hq.le hKh]
  have e1 : ∑ i ∈ Ioc q K', (if i ≤ K' then rnum i else h' + 1 - i) = ∑ i ∈ Ioc q K', rnum i :=
    sum_congr rfl (fun i hi => ite_eq_left (mem_Ioc.1 hi).2)
  have e2 : ∑ i ∈ Ioc K' h', (if i ≤ K' then rnum i else h' + 1 - i) = ∑ i ∈ Ioc K' h', (h' + 1 - i) :=
    sum_congr rfl (fun i hi => ite_eq_right (by rw [mem_Ioc] at hi; omega))
  rw [e1, e2, ga_Delta_eq_sum hq.le, Ucnt, show h' = K' + (rnum K' - 1) by omega, gP_ix_sum_tri]

/-- The free stages at the triangular fronts `q < f < K'` number `τ(q, K')`. -/
theorem gL_free_count_tri (q K' : ℕ) :
    ((Ioc q K').filter (fun f => f < K' ∧ gL_IsTri f)).card = tauCnt q K' := by
  have e : (Ioc q K').filter (fun f => f < K' ∧ gL_IsTri f) =
      (Ioo q K').filter (fun f => ∃ m < f + 1, tri m = f) := by
    ext f
    rw [mem_filter, mem_filter, Finset.mem_Ioc, Finset.mem_Ioo]
    unfold gL_IsTri
    constructor
    · rintro ⟨⟨h1, -⟩, h3, h4⟩
      exact ⟨⟨h1, h3⟩, h4⟩
    · rintro ⟨⟨h1, h3⟩, h4⟩
      exact ⟨⟨h1, h3.le⟩, h3, h4⟩
  rw [e]
  rfl

/-- With a free stage at every front `q < f ≤ K'` there are `K' - q` of them. -/
theorem gL_free_count_all (q K' : ℕ) : ((Ioc q K').filter (fun _ => True)).card = K' - q := by
  simp

end RKGen
