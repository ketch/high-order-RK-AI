import RKShort.Defs

/-!
# Column and row residuals (TeX 184–231)

* `mu_one_eta`: `μ₁ η = 0` (TeX 190, from `A η = C η`).
* `hasOrder_iff_rewrite`: the caterpillar conditions are equivalent to the bushy conditions
  together with the column residual conditions (eq. `caterpillar-rewrite`, TeX 194–209).
* `HasOrder.row_residual`: the row residual conditions `b μ̂_j w η = 0` for `j + |w| ≤ p - 1`
  (TeX 214–226).

Density bookkeeping: `base_gamma_ratio` (`γ(τ_{u A C^(j-1)}) = j γ(τ_{u C^j})`, TeX 201–205) and
`base_gamma_rowpair` (the densities `(r+j)γ` and `(r+j)γ/r`, TeX 219–222).
-/

open Matrix

noncomputable section

namespace RKShort

open RK (Word Letter RTree)

/-! ## Word bookkeeping -/

/-- A word without `A` is a power of `C`. -/
theorem base_eq_replicate_C (w : Word) (h : w.count Letter.A = 0) :
    w = List.replicate w.length Letter.C := by
  apply List.eq_replicate_iff.mpr
  refine ⟨rfl, fun x hx => ?_⟩
  cases x with
  | A => exact absurd hx (List.count_eq_zero.mp h)
  | C => rfl

/-- Split at the rightmost `A`: `w = u A C^(j-1)`. -/
theorem base_split_last_A (w : Word) (h : 0 < w.count Letter.A) :
    ∃ (u : Word) (j : ℕ), 1 ≤ j ∧ w = u ++ Letter.A :: List.replicate (j - 1) Letter.C := by
  induction w with
  | nil => simp at h
  | cons Z w ih =>
    by_cases hw : 0 < w.count Letter.A
    · obtain ⟨u, j, hj, rfl⟩ := ih hw
      exact ⟨Z :: u, j, hj, rfl⟩
    · have h0 : w.count Letter.A = 0 := by omega
      have hZ : Z = Letter.A := by
        cases Z with
        | A => rfl
        | C => simp [h0] at h
      refine ⟨[], w.length + 1, by omega, ?_⟩
      rw [hZ, List.nil_append, Nat.add_sub_cancel, ← base_eq_replicate_C w h0]

/-- Split at the leftmost `A`: `w = C^(j-1) A u`. -/
theorem base_split_first_A (w : Word) (h : 0 < w.count Letter.A) :
    ∃ (j : ℕ) (u : Word), 1 ≤ j ∧ w = List.replicate (j - 1) Letter.C ++ Letter.A :: u := by
  induction w with
  | nil => simp at h
  | cons Z w ih =>
    cases Z with
    | A => exact ⟨1, w, le_rfl, rfl⟩
    | C =>
      have hw : 0 < w.count Letter.A := by simpa [List.count_cons] using h
      obtain ⟨j, u, hj, rfl⟩ := ih hw
      refine ⟨j + 1, u, by omega, ?_⟩
      rw [Nat.add_sub_cancel, show j = (j - 1) + 1 by omega, List.replicate_succ]
      simp

theorem base_count_last (u : Word) (j : ℕ) :
    (u ++ Letter.A :: List.replicate (j - 1) Letter.C).count Letter.A = u.count Letter.A + 1 ∧
      (u ++ List.replicate j Letter.C).count Letter.A = u.count Letter.A := by
  simp [List.count_append, List.count_replicate]

theorem base_count_first (u : Word) (j : ℕ) :
    (List.replicate (j - 1) Letter.C ++ Letter.A :: u).count Letter.A = u.count Letter.A + 1 ∧
      (List.replicate j Letter.C ++ u).count Letter.A = u.count Letter.A := by
  simp [List.count_append, List.count_replicate]

/-! ## Densities -/

/-- The bushy tree with `r` leaves has density `r + 1`. -/
theorem base_gamma_bush (r : ℕ) : (tau (List.replicate r Letter.C)).gamma = r + 1 := by
  induction r with
  | zero => simp [tau, RK.gamma_leaf]
  | succ r ih =>
    have h := gamma_tau_C (List.replicate r Letter.C)
    rw [ih, List.length_replicate] at h
    rw [List.replicate_succ]
    apply Nat.eq_of_mul_eq_mul_right (Nat.succ_pos r)
    rw [h]

/-- `γ(τ_{u A C^(j-1)}) = j · γ(τ_{u C^j})` for `j ≥ 1` and every prefix `u` (TeX 201–205). -/
theorem base_gamma_ratio (u : Word) (j : ℕ) (hj : 1 ≤ j) :
    (tau (u ++ Letter.A :: List.replicate (j - 1) Letter.C)).gamma =
      j * (tau (u ++ List.replicate j Letter.C)).gamma := by
  induction u with
  | nil =>
    obtain ⟨i, rfl⟩ : ∃ i, j = i + 1 := ⟨j - 1, by omega⟩
    rw [List.nil_append, List.nil_append, gamma_tau_A, base_gamma_bush, base_gamma_bush,
      Nat.add_sub_cancel, List.length_replicate]
    ring
  | cons Z u ih =>
    rw [List.cons_append, List.cons_append]
    have hl : (u ++ Letter.A :: List.replicate (j - 1) Letter.C).length =
        (u ++ List.replicate j Letter.C).length := by
      simp only [List.length_append, List.length_cons, List.length_replicate]; omega
    cases Z with
    | A => rw [gamma_tau_A, gamma_tau_A, hl, ih]; ring
    | C =>
      have h1 := gamma_tau_C (u ++ Letter.A :: List.replicate (j - 1) Letter.C)
      have h2 := gamma_tau_C (u ++ List.replicate j Letter.C)
      rw [hl, ih] at h1
      apply Nat.eq_of_mul_eq_mul_right (Nat.succ_pos (u ++ List.replicate j Letter.C).length)
      rw [h1, mul_assoc, h2]; ring

/-- For `τ_w` of order `r` and density `γ`, the trees of `C^(j-1) A w` and `C^j w` have densities
`(r+j)γ` and `(r+j)γ/r` (TeX 219–222), stated without division. -/
theorem base_gamma_rowpair (w : Word) (j : ℕ) (hj : 1 ≤ j) :
    (tau (List.replicate (j - 1) Letter.C ++ Letter.A :: w)).gamma =
        (w.length + 1 + j) * (tau w).gamma ∧
      (tau (List.replicate j Letter.C ++ w)).gamma * (w.length + 1) =
        (w.length + 1 + j) * (tau w).gamma := by
  refine ⟨?_, ?_⟩
  · obtain ⟨i, rfl⟩ : ∃ i, j = i + 1 := ⟨j - 1, by omega⟩
    rw [Nat.add_sub_cancel]
    clear hj
    induction i with
    | zero => rw [List.replicate_zero, List.nil_append, gamma_tau_A]
    | succ i ih =>
      rw [List.replicate_succ, List.cons_append]
      have h := gamma_tau_C (List.replicate i Letter.C ++ Letter.A :: w)
      simp only [List.length_append, List.length_cons, List.length_replicate] at h
      rw [ih] at h
      apply Nat.eq_of_mul_eq_mul_right (show 0 < i + (w.length + 1) + 1 by omega)
      rw [h]; ring
  · clear hj
    induction j with
    | zero => simp only [List.replicate_zero, List.nil_append]; ring
    | succ j ih =>
      rw [List.replicate_succ, List.cons_append]
      have h := gamma_tau_C (List.replicate j Letter.C ++ w)
      simp only [List.length_append, List.length_replicate] at h
      apply Nat.eq_of_mul_eq_mul_right (show 0 < j + w.length + 1 by omega)
      calc (tau (Letter.C :: (List.replicate j Letter.C ++ w))).gamma * (w.length + 1) *
            (j + w.length + 1)
          = (tau (Letter.C :: (List.replicate j Letter.C ++ w))).gamma * (j + w.length + 1) *
            (w.length + 1) := by ring
        _ = (j + w.length + 2) * ((tau (List.replicate j Letter.C ++ w)).gamma * (w.length + 1)) := by
            rw [h]; ring
        _ = _ := by rw [ih]; ring

variable {K : Type*} [Field K] {n : ℕ} (T : GTab K n)

/-- `μ₁ η = 0` (TeX 190: the row-sum condition gives `μ₁ 𝟙 = 0`; here `A η = C η`). -/
theorem GTab.mu_one_eta : T.mu 1 *ᵥ T.η = 0 := by
  simp [GTab.mu, sub_mulVec, T.A_mulVec_eta]

/-- `w μ_j = (w A C^(j-1)) - (1/j) (w C^j)` as words. -/
theorem GTab.base_word_mu (w : Word) (j : ℕ) :
    T.word w * T.mu j = T.word (w ++ Letter.A :: List.replicate (j - 1) Letter.C) -
      (1 / (j : K)) • T.word (w ++ List.replicate j Letter.C) := by
  simp only [GTab.mu, GTab.word_append, GTab.word_cons, GTab.word_replicate_C, GTab.letter_A,
    Matrix.mul_sub, Matrix.mul_smul]

/-- `μ̂_j w = (C^(j-1) A w) - (1/j) (w - C^j w)` as words. -/
theorem GTab.base_muHat_word (j : ℕ) (w : Word) :
    T.muHat j * T.word w = T.word (List.replicate (j - 1) Letter.C ++ Letter.A :: w) -
      (1 / (j : K)) • (T.word w - T.word (List.replicate j Letter.C ++ w)) := by
  simp only [GTab.muHat, GTab.word_append, GTab.word_cons, GTab.word_replicate_C, GTab.letter_A,
    Matrix.sub_mul, Matrix.smul_mul, Matrix.one_mul, Matrix.mul_assoc]

theorem GTab.base_dot_word_mu (w : Word) (j : ℕ) :
    T.b ⬝ᵥ ((T.word w * T.mu j) *ᵥ T.η) =
      T.b ⬝ᵥ (T.word (w ++ Letter.A :: List.replicate (j - 1) Letter.C) *ᵥ T.η) -
        (1 / (j : K)) * T.b ⬝ᵥ (T.word (w ++ List.replicate j Letter.C) *ᵥ T.η) := by
  rw [T.base_word_mu, sub_mulVec, smul_mulVec, dotProduct_sub, dotProduct_smul, smul_eq_mul]

theorem base_gamma_ne_zero [CharZero K] (w : Word) : ((tau w).gamma : K) ≠ 0 :=
  Nat.cast_ne_zero.mpr (gamma_tau_pos w).ne'

/-- The reduction step of the converse in eq. `caterpillar-rewrite` (TeX 206–209). -/
theorem GTab.base_rewrite_step [CharZero K] {p : ℕ}
    (hres : ∀ (w : Word) (j : ℕ), 2 ≤ j → w.length + j + 1 ≤ p →
      T.b ⬝ᵥ ((T.word w * T.mu j) *ᵥ T.η) = 0)
    (u : Word) (j : ℕ) (hj : 1 ≤ j) (hl : u.length + j + 1 ≤ p) :
    T.b ⬝ᵥ (T.word (u ++ Letter.A :: List.replicate (j - 1) Letter.C) *ᵥ T.η) =
      (1 / (j : K)) * T.b ⬝ᵥ (T.word (u ++ List.replicate j Letter.C) *ᵥ T.η) := by
  have h0 : T.b ⬝ᵥ ((T.word u * T.mu j) *ᵥ T.η) = 0 := by
    rcases Nat.lt_or_ge j 2 with hj2 | hj2
    · obtain rfl : j = 1 := by omega
      rw [← mulVec_mulVec, T.mu_one_eta, mulVec_zero, dotProduct_zero]
    · exact hres u j hj2 hl
  rw [T.base_dot_word_mu] at h0
  exact sub_eq_zero.mp h0

/-- **eq. `caterpillar-rewrite`** (TeX 194–209). Over a field of characteristic 0, the conditions
`b w η = 1/γ(τ_w)` for `|w| ≤ p - 1` are equivalent to the bushy conditions
`b C^r η = 1/(r+1)` (`0 ≤ r ≤ p - 1`) together with `b w μ_j η = 0` (`j ≥ 2`, `|w| + j ≤ p - 1`). -/
theorem GTab.hasOrder_iff_rewrite [CharZero K] (p : ℕ) :
    T.HasOrder p ↔
      (∀ r : ℕ, r + 1 ≤ p → T.b ⬝ᵥ (T.C ^ r *ᵥ T.η) = 1 / ((r : K) + 1)) ∧
      (∀ (w : Word) (j : ℕ), 2 ≤ j → w.length + j + 1 ≤ p →
        T.b ⬝ᵥ ((T.word w * T.mu j) *ᵥ T.η) = 0) := by
  constructor
  · intro hT
    refine ⟨fun r hr => ?_, fun w j hj hl => ?_⟩
    · have h := hT (List.replicate r Letter.C) (by rw [List.length_replicate]; exact hr)
      rw [T.word_replicate_C, base_gamma_bush] at h
      rw [h]; push_cast; rfl
    · have h1 := hT (w ++ Letter.A :: List.replicate (j - 1) Letter.C)
        (by simp only [List.length_append, List.length_cons, List.length_replicate]; omega)
      have h2 := hT (w ++ List.replicate j Letter.C)
        (by simp only [List.length_append, List.length_replicate]; omega)
      rw [T.base_dot_word_mu, h1, h2, base_gamma_ratio w j (by omega), Nat.cast_mul]
      simp only [one_div, mul_inv, sub_self]
  · rintro ⟨hbush, hres⟩
    suffices H : ∀ (m : ℕ) (w : Word), w.count Letter.A = m → w.length + 1 ≤ p →
        T.b ⬝ᵥ (T.word w *ᵥ T.η) = 1 / ((tau w).gamma : K) from
      fun w hw => H _ w rfl hw
    intro m
    induction m using Nat.strong_induction_on with
    | _ m ih =>
      intro w hm hw
      rcases Nat.eq_zero_or_pos m with h0 | hpos
      · subst h0
        rw [base_eq_replicate_C w hm, T.word_replicate_C, base_gamma_bush,
          hbush _ (by rw [base_eq_replicate_C w hm, List.length_replicate] at hw; exact hw)]
        push_cast; rfl
      · obtain ⟨u, j, hj, rfl⟩ := base_split_last_A w (hm ▸ hpos)
        have hlen : (u ++ Letter.A :: List.replicate (j - 1) Letter.C).length = u.length + j := by
          simp only [List.length_append, List.length_cons, List.length_replicate]; omega
        have hc := base_count_last u j
        rw [T.base_rewrite_step hres u j hj (by omega),
          ih (u.count Letter.A) (by omega) _ hc.2
            (by simp only [List.length_append, List.length_replicate]; omega),
          base_gamma_ratio u j hj, Nat.cast_mul]
        simp only [one_div, mul_inv]

/-- The column residual conditions (second line of eq. `caterpillar-rewrite`, TeX 198), as a
consequence of the order conditions. -/
theorem GTab.HasOrder.col_residual [CharZero K] {T : GTab K n} {p : ℕ} (hT : T.HasOrder p)
    (w : Word) (j : ℕ) (hj : 2 ≤ j) (hwj : w.length + j + 1 ≤ p) :
    T.b ⬝ᵥ ((T.word w * T.mu j) *ᵥ T.η) = 0 :=
  ((T.hasOrder_iff_rewrite p).mp hT).2 w j hj hwj

/-- **Row residual identity** (TeX 214–226): `b μ̂_j w η = 0` for `j ≥ 1`, `j + |w| ≤ p - 1`. -/
theorem GTab.HasOrder.row_residual [CharZero K] {T : GTab K n} {p : ℕ} (hT : T.HasOrder p)
    (j : ℕ) (w : Word) (hj : 1 ≤ j) (hjw : j + w.length + 1 ≤ p) :
    T.b ⬝ᵥ ((T.muHat j * T.word w) *ᵥ T.η) = 0 := by
  obtain ⟨g1, g2⟩ := base_gamma_rowpair w j hj
  have e1 := hT (List.replicate (j - 1) Letter.C ++ Letter.A :: w)
    (by simp only [List.length_append, List.length_cons, List.length_replicate]; omega)
  have e0 := hT w (by omega)
  have e2 := hT (List.replicate j Letter.C ++ w)
    (by simp only [List.length_append, List.length_replicate]; omega)
  rw [T.base_muHat_word, sub_mulVec, smul_mulVec, sub_mulVec, dotProduct_sub, dotProduct_smul,
    dotProduct_sub, e1, e0, e2, smul_eq_mul, g1]
  have hG := base_gamma_ne_zero (K := K) w
  have hH := base_gamma_ne_zero (K := K) (List.replicate j Letter.C ++ w)
  have hR : (w.length : K) + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero w.length
  have hJ : (j : K) ≠ 0 := by exact_mod_cast (show j ≠ 0 by omega)
  have hRJ : (w.length : K) + 1 + j ≠ 0 := by
    exact_mod_cast (show w.length + 1 + j ≠ 0 by omega)
  have g2' : ((tau (List.replicate j Letter.C ++ w)).gamma : K) * ((w.length : K) + 1) =
      ((w.length : K) + 1 + j) * ((tau w).gamma : K) := by exact_mod_cast g2
  have hinv : 1 / ((tau (List.replicate j Letter.C ++ w)).gamma : K) =
      ((w.length : K) + 1) / (((w.length : K) + 1 + j) * ((tau w).gamma : K)) := by
    rw [← g2']; field_simp
  rw [hinv]
  push_cast
  field_simp
  ring

end RKShort

end
