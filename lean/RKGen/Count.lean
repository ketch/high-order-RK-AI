import RKGen.Spec

/-!
# The count of the general construction: `N(p) ≤ (2/3) p^{3/2} + 3p` (part arith)

Source: `realization/nonlinear/PROOF.md` (PROOF), steps 4, 6 and 7. Blueprint:
`lean/notes/gen/arith_blueprint.md`.

* `T` and `r_i`: monotonicity, `r_i` is the least `m` with `T(m) ≥ i`.
* `F(m) = m r_m - (r_m³ - r_m)/6 = max_j (jm - (j³ - j)/6)` and `F(m) ≤ (2√2/3)(m + 1/6)^{3/2}` (step 4).
* `U(m) ≤ m - 1`, `τ(q, n - 1) ≤ r_n - 1` (step 4).
* `Dcount`, the recursion of step 4 (as `dense(n)` of `construction(p)`), `N(p)` in terms of it (step 7),
  and `D(n) ≤ F(n) + 3n - 3` (step 4, `E(n) ≤ 3n - 3` by strong induction).
* `Ngen_le : NgenLeStatement` (step 6), and `GeneralBoundStatement` and its floor form from
  `GeneralExactStatement`.
-/

namespace RKGen

open Finset

/-! ## `T` and `r_i` -/

theorem ga_two_mul_tri (m : ℕ) : 2 * tri m = m * (m + 1) :=
  Nat.mul_div_cancel' (Nat.even_mul_succ_self m).two_dvd

theorem ga_tri_succ (m : ℕ) : tri (m + 1) = tri m + (m + 1) := by
  have h1 := ga_two_mul_tri m
  have h2 := ga_two_mul_tri (m + 1)
  nlinarith

theorem ga_tri_mono {m m' : ℕ} (h : m ≤ m') : tri m ≤ tri m' := by
  have h1 := ga_two_mul_tri m
  have h2 := ga_two_mul_tri m'
  have : m * (m + 1) ≤ m' * (m' + 1) := Nat.mul_le_mul h (by omega)
  omega

theorem ga_rnum_spec (i : ℕ) : i ≤ tri (rnum i) ∧ (1 ≤ i → tri (rnum i - 1) < i) := by
  induction i with
  | zero => simp [rnum, tri]
  | succ i ih =>
    obtain ⟨h1, h2⟩ := ih
    by_cases hc : i + 1 ≤ tri (rnum i)
    · rw [rnum, ite_eq_left hc]
      refine ⟨hc, fun _ => ?_⟩
      rcases Nat.eq_zero_or_pos i with rfl | hi
      · simp [rnum, tri]
      · have := h2 hi
        omega
    · rw [rnum, ite_eq_right hc]
      have := ga_tri_succ (rnum i)
      refine ⟨by omega, fun _ => ?_⟩
      simp only [Nat.add_sub_cancel]
      omega

theorem ga_le_tri_rnum (i : ℕ) : i ≤ tri (rnum i) := (ga_rnum_spec i).1

theorem ga_tri_pred_rnum_lt {i : ℕ} (hi : 1 ≤ i) : tri (rnum i - 1) < i := (ga_rnum_spec i).2 hi

/-- `r_i` is the least `m` with `T(m) ≥ i`. -/
theorem ga_rnum_le_of {i m : ℕ} (h : i ≤ tri m) : rnum i ≤ m := by
  rcases Nat.eq_zero_or_pos i with rfl | hi
  · simp [rnum]
  by_contra hc
  have h1 := ga_tri_mono (show m ≤ rnum i - 1 by omega)
  have h2 := ga_tri_pred_rnum_lt hi
  omega

theorem ga_rnum_mono {i i' : ℕ} (h : i ≤ i') : rnum i ≤ rnum i' :=
  ga_rnum_le_of (h.trans (ga_le_tri_rnum i'))

theorem ga_rnum_le_self (i : ℕ) : rnum i ≤ i := by
  apply ga_rnum_le_of
  have := ga_two_mul_tri i
  nlinarith

theorem ga_one_le_rnum {i : ℕ} (hi : 1 ≤ i) : 1 ≤ rnum i := by
  have := ga_le_tri_rnum i
  by_contra hc
  have h0 : rnum i = 0 := by omega
  rw [h0] at this
  simp [tri] at this
  omega

/-! ## `F` (step 4) -/

theorem ga_Fsum_succ (m : ℕ) : Fsum (m + 1) = Fsum m + rnum (m + 1) := rfl

theorem ga_Fsum_zero : Fsum 0 = 0 := rfl

theorem ga_Fsum_eq_sum (m : ℕ) : Fsum m = ∑ i ∈ Icc 1 m, rnum i := by
  induction m with
  | zero => simp [Fsum]
  | succ m ih => rw [ga_Fsum_succ, Finset.sum_Icc_succ_top (by omega), ih]

theorem ga_Fsum_mono {m m' : ℕ} (h : m ≤ m') : Fsum m ≤ Fsum m' := by
  have : Monotone Fsum := monotone_nat_of_le_succ (fun n => by rw [ga_Fsum_succ]; omega)
  exact this h

theorem ga_Fsum_add_sum {q k : ℕ} (h : q ≤ k) : Fsum k = Fsum q + ∑ i ∈ Ioc q k, rnum i := by
  induction k, h using Nat.le_induction with
  | base => simp
  | succ k hk ih => rw [ga_Fsum_succ, Finset.sum_Ioc_succ_top hk, ih]; ring

/-- `Δ(q, K') = Σ_{i=q+1}^{K'} r_i + T(r_{K'} - 1)` for `q ≤ K'`. -/
theorem ga_Delta_eq_sum {q k : ℕ} (h : q ≤ k) : Delta q k = (∑ i ∈ Ioc q k, rnum i) + Ucnt k := by
  unfold Delta
  rw [ga_Fsum_add_sum h]
  omega

theorem ga_Fsum_closed_int (m : ℕ) :
    6 * (Fsum m : ℤ) + (rnum m : ℤ) ^ 3 = 6 * (m : ℤ) * rnum m + rnum m := by
  induction m with
  | zero => simp [Fsum, rnum]
  | succ m ih =>
    rw [ga_Fsum_succ]
    by_cases hc : m + 1 ≤ tri (rnum m)
    · have hr : rnum (m + 1) = rnum m := by rw [rnum, ite_eq_left hc]
      rw [hr]
      push_cast
      linear_combination ih
    · have hr : rnum (m + 1) = rnum m + 1 := by rw [rnum, ite_eq_right hc]
      have hm : tri (rnum m) = m := by have := ga_le_tri_rnum m; omega
      have h2 := ga_two_mul_tri (rnum m)
      rw [hm] at h2
      have h2' : (2 : ℤ) * m = rnum m * (rnum m + 1) := by exact_mod_cast h2
      rw [hr]
      push_cast
      linear_combination ih - 3 * h2'

/-- `F(m) = m r_m - (r_m³ - r_m)/6`, in the form `6 F(m) + r_m³ = 6 m r_m + r_m`. -/
theorem ga_Fsum_closed (m : ℕ) : 6 * Fsum m + rnum m ^ 3 = 6 * m * rnum m + rnum m := by
  exact_mod_cast ga_Fsum_closed_int m

/-- `F(m) = max_{j ≥ 0} g(j)`, `g(j) = jm - (j³ - j)/6`: every value of `g` is at most `F(m)` ... -/
theorem ga_g_le_Fsum (m j : ℕ) : 6 * (j : ℤ) * m - ((j : ℤ) ^ 3 - j) ≤ 6 * (Fsum m : ℤ) := by
  have hc := ga_Fsum_closed_int m
  have hup : (2 : ℤ) * m ≤ rnum m * (rnum m + 1) := by
    have h1 := ga_le_tri_rnum m
    have h2 := ga_two_mul_tri (rnum m)
    have : 2 * m ≤ rnum m * (rnum m + 1) := by omega
    exact_mod_cast this
  have key : 6 * (Fsum m : ℤ) - (6 * j * m - ((j : ℤ) ^ 3 - j))
      = ((j : ℤ) - rnum m) * ((j : ℤ) ^ 2 + j * rnum m + (rnum m : ℤ) ^ 2 - 1 - 6 * m) := by
    linear_combination hc
  rcases lt_trichotomy (j : ℤ) (rnum m) with h | h | h
  · have hm : 1 ≤ m := by
      by_contra h0
      have : m = 0 := by omega
      subst this
      simp [rnum] at h
      omega
    have hr1 := ga_one_le_rnum hm
    have hlow : ((rnum m : ℤ) - 1) * rnum m + 2 ≤ 2 * (m : ℤ) := by
      have h1 := ga_tri_pred_rnum_lt hm
      have h2 := ga_two_mul_tri (rnum m - 1)
      have h3 : (rnum m - 1) * (rnum m - 1 + 1) + 2 ≤ 2 * m := by omega
      have h4 : ((rnum m - 1 : ℕ) : ℤ) = (rnum m : ℤ) - 1 := by push_cast [Nat.cast_sub hr1]; ring
      have h5 : (((rnum m - 1) * (rnum m - 1 + 1) + 2 : ℕ) : ℤ) ≤ ((2 * m : ℕ) : ℤ) := by exact_mod_cast h3
      push_cast [h4] at h5
      linarith
    have hj : (j : ℤ) ≤ rnum m - 1 := by linarith
    have hj0 : (0 : ℤ) ≤ j := by positivity
    have f2 : (j : ℤ) ^ 2 + j * rnum m + (rnum m : ℤ) ^ 2 - 1 - 6 * m ≤ 0 := by
      nlinarith [mul_le_mul hj hj hj0 (by linarith), mul_le_mul_of_nonneg_right hj (by positivity : (0:ℤ) ≤ rnum m)]
    nlinarith [mul_nonneg_of_nonpos_of_nonpos (by linarith : (j : ℤ) - rnum m ≤ 0) f2]
  · have : 6 * (Fsum m : ℤ) - (6 * j * m - ((j : ℤ) ^ 3 - j)) = 0 := by
      rw [key, h, sub_self, zero_mul]
    linarith
  · have hj : (rnum m : ℤ) + 1 ≤ j := by linarith
    have hr0 : (0 : ℤ) ≤ rnum m := by positivity
    have f2 : 0 ≤ (j : ℤ) ^ 2 + j * rnum m + (rnum m : ℤ) ^ 2 - 1 - 6 * m := by
      nlinarith [mul_le_mul hj hj (by linarith) (by linarith), mul_le_mul_of_nonneg_right hj hr0]
    nlinarith [mul_nonneg (by linarith : (0 : ℤ) ≤ j - rnum m) f2]

/-- ... and `g(r_m) = F(m)`. -/
theorem ga_g_rnum_eq_Fsum (m : ℕ) :
    6 * (rnum m : ℤ) * m - ((rnum m : ℤ) ^ 3 - rnum m) = 6 * (Fsum m : ℤ) := by
  linear_combination -(ga_Fsum_closed_int m)

/-- The real maximum of the cubic: `ja - j³/6 ≤ (2√2/3) a^{3/2}` for `j ≥ 0`, `a ≥ 0`. -/
theorem ga_cubic_le (a j : ℝ) (ha : 0 ≤ a) (hj : 0 ≤ j) :
    j * a - j ^ 3 / 6 ≤ 2 * Real.sqrt 2 / 3 * a ^ (3 / 2 : ℝ) := by
  have h32 : a ^ (3 / 2 : ℝ) = a * Real.sqrt a := by
    rw [show (3 / 2 : ℝ) = 1 + 1 / 2 by norm_num, Real.rpow_add' ha (by norm_num), Real.rpow_one,
      Real.sqrt_eq_rpow]
  set s := Real.sqrt 2 * Real.sqrt a with hs_def
  have hs : 0 ≤ s := by positivity
  have hs2 : s ^ 2 = 2 * a := by
    rw [hs_def, mul_pow, Real.sq_sqrt (by norm_num), Real.sq_sqrt ha]
  have hrhs : 2 * Real.sqrt 2 / 3 * a ^ (3 / 2 : ℝ) = s ^ 2 * s / 3 := by
    rw [h32, hs2, hs_def]; ring
  have hja : j * a = j * s ^ 2 / 2 := by rw [hs2]; ring
  rw [hrhs, hja]
  nlinarith [mul_nonneg (sq_nonneg (j - s)) (by linarith : 0 ≤ j + 2 * s)]

/-- `F(m) ≤ (2√2/3)(m + 1/6)^{3/2}` (step 4). -/
theorem ga_Fsum_le_real (m : ℕ) :
    (Fsum m : ℝ) ≤ 2 * Real.sqrt 2 / 3 * ((m : ℝ) + 1 / 6) ^ (3 / 2 : ℝ) := by
  have hc : (6 * Fsum m + rnum m ^ 3 : ℝ) = 6 * m * rnum m + rnum m := by
    exact_mod_cast ga_Fsum_closed m
  have h := ga_cubic_le ((m : ℝ) + 1 / 6) (rnum m) (by positivity) (by positivity)
  have : (rnum m : ℝ) * ((m : ℝ) + 1 / 6) - (rnum m : ℝ) ^ 3 / 6 = Fsum m := by
    linear_combination (-1 / 6 : ℝ) * hc
  linarith

/-! ## `U` and `τ` (step 4) -/

/-- `U(m) = T(r_m - 1) ≤ m - 1`. -/
theorem ga_Ucnt_le (m : ℕ) : Ucnt m ≤ m - 1 := by
  rcases Nat.eq_zero_or_pos m with rfl | hm
  · simp [Ucnt, rnum, tri]
  · have := ga_tri_pred_rnum_lt hm
    unfold Ucnt
    omega

/-- The triangular numbers below `n` are `T(1), ..., T(r_n - 1)`, so `τ(q, n - 1) ≤ r_n - 1`. -/
theorem ga_tauCnt_le (q n : ℕ) : tauCnt q (n - 1) ≤ rnum n - 1 := by
  unfold tauCnt
  calc _ ≤ ((Icc 1 (rnum n - 1)).image tri).card := by
        apply card_le_card
        intro f hf
        simp only [mem_filter, mem_Ioo] at hf
        obtain ⟨⟨hqf, hfn⟩, m, -, hm⟩ := hf
        rw [mem_image]
        refine ⟨m, mem_Icc.2 ⟨?_, ?_⟩, hm⟩
        · rcases Nat.eq_zero_or_pos m with rfl | h
          · simp [tri] at hm
            omega
          · exact h
        · by_contra hc
          have h1 := ga_tri_mono (show rnum n ≤ m by omega)
          have h2 := ga_le_tri_rnum n
          omega
    _ ≤ (Icc 1 (rnum n - 1)).card := card_image_le
    _ = rnum n - 1 := by rw [Nat.card_Icc]; omega

/-! ## The recursion of step 4 and the count of step 7 -/

/-- The stage count of the dense-output construction of step 4 (`dense(n)` of `construction(p)`):
`D(n) = n` for `n ≤ 2`, and for `n ≥ 3`, with `K' = n - 1` and `q = ⌈n/2⌉ - 1 = ⌊(n+1)/2⌋ - 1`,
`D(n) = D(q) + q + 1 + Δ(q, K') + τ(q, K')`. -/
def Dcount (n : ℕ) : ℕ :=
  if h : n ≤ 2 then n
  else
    Dcount ((n + 1) / 2 - 1) + ((n + 1) / 2 - 1) + 1 + Delta ((n + 1) / 2 - 1) (n - 1)
      + tauCnt ((n + 1) / 2 - 1) (n - 1)
termination_by n
decreasing_by omega

theorem ga_nj_self_le (n : ℕ) : nj n n ≤ 2 := by
  unfold nj
  have h1 : n < 2 ^ n := Nat.lt_two_pow_self
  have : (n + 1) / 2 ^ n < 2 := Nat.div_lt_of_lt_mul (by omega)
  omega

/-- `J` is the first `j` with `n_j ≤ 2`. -/
theorem ga_Jidx_spec (n : ℕ) : nj n (Jidx n) ≤ 2 ∧ ∀ j < Jidx n, 2 < nj n j := by
  unfold Jidx
  rcases h : (List.range (n + 1)).find? (fun j => decide (nj n j ≤ 2)) with _ | b
  · rw [List.find?_eq_none] at h
    exact absurd (h n (List.mem_range.2 (by omega))) (by simpa using ga_nj_self_le n)
  · rw [List.find?_eq_some_iff_getElem] at h
    obtain ⟨hb, i, hi, hib, hlt⟩ := h
    simp only [List.getElem_range] at hib
    subst hib
    simp only [Option.getD_some]
    refine ⟨by simpa using hb, fun j hj => ?_⟩
    have := hlt j hj
    simpa [List.getElem_range] using this

theorem ga_Jidx_unique {n a : ℕ} (ha : nj n a ≤ 2) (hlt : ∀ j < a, 2 < nj n j) : Jidx n = a := by
  obtain ⟨h1, h2⟩ := ga_Jidx_spec n
  rcases lt_trichotomy (Jidx n) a with h | h | h
  · have := hlt _ h; omega
  · exact h
  · have := h2 _ h; omega

theorem ga_nj_zero (n : ℕ) : nj n 0 = n := by simp [nj]

theorem ga_nj_succ {n : ℕ} (hn : 1 ≤ n) (j : ℕ) : nj n (j + 1) = nj ((n + 1) / 2 - 1) j := by
  unfold nj
  rw [show (n + 1) / 2 - 1 + 1 = (n + 1) / 2 by omega, pow_succ, mul_comm,
    ← Nat.div_div_eq_div_mul]

theorem ga_Jidx_succ {n : ℕ} (hn : 3 ≤ n) : Jidx n = Jidx ((n + 1) / 2 - 1) + 1 := by
  obtain ⟨h1, h2⟩ := ga_Jidx_spec ((n + 1) / 2 - 1)
  apply ga_Jidx_unique
  · rw [ga_nj_succ (by omega)]; exact h1
  · intro j hj
    rcases j with _ | j
    · rw [ga_nj_zero]; omega
    · rw [ga_nj_succ (by omega)]; exact h2 j (by omega)

/-- The sum of step 7 is the recursion of step 4 unrolled. -/
theorem ga_Dcount_unroll (n : ℕ) :
    Dcount n = nj n (Jidx n)
      + ∑ j ∈ range (Jidx n),
          (nj n (j + 1) + 1 + (Fsum (nj n j - 1) - Fsum (nj n (j + 1))) + Ucnt (nj n j - 1)
            + tauCnt (nj n (j + 1)) (nj n j - 1)) := by
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    rcases Nat.lt_or_ge 2 n with hn | hn
    · have hq : (n + 1) / 2 - 1 < n := by omega
      rw [Dcount, dite_eq_right (by omega), ih _ hq, ga_Jidx_succ hn, Finset.sum_range_succ']
      simp only [ga_nj_succ (show 1 ≤ n by omega), ga_nj_zero]
      unfold Delta
      omega
    · rw [Dcount, dite_eq_left hn, ga_Jidx_unique (a := 0) (by rw [ga_nj_zero]; exact hn) (by simp)]
      simp [ga_nj_zero]

/-- `N(p) = D(n) + n + 1 + Δ(0, e) + e` (`Δ(0, e) = F(e) + U(e)`; the last two terms dropped for `e = 0`). -/
theorem ga_Ngen_eq_Dcount (p : ℕ) :
    Ngen p = Dcount ((p - 1) / 2) + ((p - 1) / 2 + 1)
      + (if p - (p - 1) / 2 - 2 = 0 then 0 else Delta 0 (p - (p - 1) / 2 - 2) + (p - (p - 1) / 2 - 2)) := by
  rw [ga_Dcount_unroll]
  unfold Ngen Delta
  simp only [ga_Fsum_zero, Nat.sub_zero]

/-- `E(n) = D(n) - F(n) ≤ 3n - 3` for `n ≥ 1` (step 4). -/
theorem ga_Dcount_le (n : ℕ) (hn : 1 ≤ n) : (Dcount n : ℤ) ≤ Fsum n + 3 * n - 3 := by
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    rcases Nat.lt_or_ge 2 n with h2 | h2
    · have hq : (n + 1) / 2 - 1 < n := by omega
      have ihq := ih _ hq (by omega)
      have hF := ga_Fsum_succ (n - 1)
      rw [show n - 1 + 1 = n by omega] at hF
      have hmono := ga_Fsum_mono (show (n + 1) / 2 - 1 ≤ n - 1 by omega)
      have hU := ga_Ucnt_le (n - 1)
      have htau := ga_tauCnt_le ((n + 1) / 2 - 1) n
      have hr := ga_one_le_rnum hn
      rw [Dcount, dite_eq_right (by omega)]
      unfold Delta
      omega
    · rw [Dcount, dite_eq_left h2]
      interval_cases n
      · have : Fsum 1 = 1 := by decide
        rw [this]; norm_num
      · have : Fsum 2 = 3 := by decide
        rw [this]; norm_num

/-- `N(p) ≤ F(n) + F(e) + 4n + 2e - 3` for `p ≥ 4`, `n = ⌊(p-1)/2⌋`, `e = p - n - 2` (step 6). -/
theorem ga_Ngen_le_F (p : ℕ) (hp : 4 ≤ p) :
    (Ngen p : ℤ) ≤ Fsum ((p - 1) / 2) + Fsum (p - (p - 1) / 2 - 2)
      + 4 * ((p - 1) / 2 : ℕ) + 2 * (p - (p - 1) / 2 - 2 : ℕ) - 3 := by
  rw [ga_Ngen_eq_Dcount, ite_eq_right (by omega)]
  have hD := ga_Dcount_le ((p - 1) / 2) (by omega)
  have hU := ga_Ucnt_le (p - (p - 1) / 2 - 2)
  unfold Delta
  simp only [ga_Fsum_zero, Nat.sub_zero]
  push_cast
  omega

/-- `F(n) + F(e) ≤ (2/3) p^{3/2}` for `n + 1/6 ≤ p/2` and `e + 1/6 ≤ p/2` (step 6). -/
theorem ga_two_F_le (p n e : ℕ) (hn : (n : ℝ) + 1 / 6 ≤ p / 2) (he : (e : ℝ) + 1 / 6 ≤ p / 2) :
    (Fsum n : ℝ) + Fsum e ≤ 2 / 3 * (p : ℝ) ^ (3 / 2 : ℝ) := by
  have hc : 0 ≤ 2 * Real.sqrt 2 / 3 := by positivity
  have hmono : ∀ x : ℝ, 0 ≤ x → x ≤ p / 2 → x ^ (3 / 2 : ℝ) ≤ ((p : ℝ) / 2) ^ (3 / 2 : ℝ) :=
    fun x hx h => Real.rpow_le_rpow hx h (by norm_num)
  have h1 := (ga_Fsum_le_real n).trans (mul_le_mul_of_nonneg_left (hmono _ (by positivity) hn) hc)
  have h2 := (ga_Fsum_le_real e).trans (mul_le_mul_of_nonneg_left (hmono _ (by positivity) he) hc)
  have hs : 0 < Real.sqrt 2 := by positivity
  have hp2 : ((p : ℝ) / 2) ^ (3 / 2 : ℝ) = (p : ℝ) ^ (3 / 2 : ℝ) / (2 * Real.sqrt 2) := by
    rw [Real.div_rpow (by positivity) (by norm_num)]
    congr 1
    rw [show (3 / 2 : ℝ) = 1 + 1 / 2 by norm_num, Real.rpow_add (by norm_num), Real.rpow_one,
      Real.sqrt_eq_rpow]
  have : 2 * Real.sqrt 2 / 3 * ((p : ℝ) / 2) ^ (3 / 2 : ℝ) = 1 / 3 * (p : ℝ) ^ (3 / 2 : ℝ) := by
    rw [hp2]; field_simp
  linarith

/-! ## The targets -/

/-- `N(p) ≤ (2/3) p^{3/2} + 3p` for `p ≥ 3` (PROOF, steps 4 and 6). -/
theorem Ngen_le : NgenLeStatement := by
  intro p hp
  have hpow : 0 ≤ (p : ℝ) ^ (3 / 2 : ℝ) := by positivity
  rcases Nat.eq_or_lt_of_le hp with rfl | hp4
  · have : Ngen 3 = 3 := by decide
    rw [this]
    push_cast
    linarith
  · have h := ga_Ngen_le_F p hp4
    set n := (p - 1) / 2 with hn_def
    set e := p - n - 2 with he_def
    have hsum : n + e + 2 = p := by omega
    have h2n : 2 * n + 1 ≤ p := by omega
    have h2e : 2 * e + 2 ≤ p := by omega
    have hsumR : (n : ℝ) + e + 2 = p := by exact_mod_cast hsum
    have h2nR : 2 * (n : ℝ) + 1 ≤ p := by exact_mod_cast h2n
    have h2eR : 2 * (e : ℝ) + 2 ≤ p := by exact_mod_cast h2e
    have hF := ga_two_F_le p n e (by linarith) (by linarith)
    have h' : ((Ngen p : ℤ) : ℝ) ≤ ((Fsum n + Fsum e + 4 * (n : ℤ) + 2 * (e : ℤ) - 3 : ℤ) : ℝ) :=
      Int.cast_le.mpr h
    push_cast at h'
    linarith

/-- The theorem of PROOF from the construction and the count. -/
theorem general_bound_of_exact (h : GeneralExactStatement) : GeneralBoundStatement :=
  fun p hp => ⟨Ngen p, h p hp, Ngen_le p hp⟩

/-- The floor form from the real form. -/
theorem generalBoundFloor_of_bound (h : GeneralBoundStatement) : GeneralBoundFloorStatement := by
  intro p hp
  obtain ⟨s, hs, hle⟩ := h p hp
  exact ⟨s, hs, Nat.le_floor hle⟩

end RKGen
