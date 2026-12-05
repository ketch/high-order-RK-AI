import RKBound.P2.Weight

/-!
# Phase II, part b: diagonal blocks (proof.tex §5.4: `prop:cut`, `prop:geom`, `prop:supp`)

Blueprint: `notes/p2b_blocks_tails_blueprint.md` §1 (nodes D1–D13), check
`notes/p2b_blocks_tails_blueprint_check.md`. Names (interface fix 18): the blueprint's `mom a r u k`
is part a's `momV a r u k = ∑_{i<r} u_i c_i^k`; its `Wt` is part a's `Wt` (`Wt a r q u :=
IsG (momV a r u) q r a u`); I3 is part a's `Wdim_inj_self` (it covers `r = 2`, so gap E1 does not
arise in Lean); I4 is `lemW`.

0-based: the last stage of an `r`-stage block is index `r-1`; "stages 2..r" is `1 ≤ i < r`.
`x := nodes a (r-1)` is proof.tex's `c_r`, `cutLam a r b` is the `λ` of `eq:cut`.

Helper lemmas added by proof agents must carry the prefix `dg_`.
-/

open Finset BigOperators

noncomputable section

namespace RK

variable {K : Type*} [Field K]

/-- `(C - c_r) b`, 0-based: `i ↦ (c_i - c_{r-1}) b_i` (vanishes at index `r-1`). -/
def cshift (a : Tab K) (r : ℕ) (b : Vec K) : Vec K := fun i => (nodes a i - nodes a (r - 1)) * b i

/-- The `λ` of `eq:cut`: `(c_{r-1} - c_r) b_{r-1} / (A^T b)_{r-1}` (proof.tex, 1-based). -/
def cutLam (a : Tab K) (r : ℕ) (b : Vec K) : K :=
  (nodes a (r - 2) - nodes a (r - 1)) * b (r - 2) / peelB a r b (r - 2)

/-- The residual `R_w(u) = u^T (w c) - lam w * m_{|w|+1}(u)` on the first `r` stages. -/
def resid (a : Tab K) (r : ℕ) (u : Vec K) (w : Word) : K :=
  dot r u (wvec a w) - lam w * momV a r u (w.length + 1)

/-- `Wt` is the vanishing of all residuals of length `≤ q-2` (definitional). -/
theorem wt_iff_resid (a : Tab K) (r q : ℕ) (u : Vec K) :
    Wt a r q u ↔ ∀ w : Word, w.length + 2 ≤ q → resid a r u w = 0 := by
  simp only [Wt, IsG, resid, sub_eq_zero]

/-- **D1.** Residuals after one `A^T`. -/
theorem resid_peel (a : Tab K) (r : ℕ) (b : Vec K) (w : Word) :
    resid a (r - 1) (peelB a r b) w =
      resid a r b (Letter.A :: w) - lam w * resid a r b (Letter.A :: wC w.length) := by
  sorry

/-- **D2.** Residuals after `C - g`. -/
theorem resid_shift (a : Tab K) (r : ℕ) (b : Vec K) (g : K) (w : Word) :
    resid a r (fun i => (nodes a i - g) * b i) w =
      resid a r b (Letter.C :: w) - g * resid a r b w := by
  sorry

/-- **D3.** A vector vanishing at index `r-1` sees only `r-1` stages. -/
theorem dot_pred_of_last {r : ℕ} {x : Vec K} (hx : x (r - 1) = 0) (v : Vec K) :
    dot r x v = dot (r - 1) x v := by
  rcases Nat.eq_zero_or_pos r with rfl | hr
  · rfl
  · obtain ⟨r', rfl⟩ : ∃ r', r = r' + 1 := ⟨r - 1, by omega⟩
    simp only [Nat.add_sub_cancel] at hx ⊢
    unfold dot
    rw [Finset.sum_range_succ, hx, zero_mul, add_zero]

theorem cshift_last (a : Tab K) (r : ℕ) (b : Vec K) : cshift a r b (r - 1) = 0 := by
  simp [cshift]

/-- `(A^T b)_{r-1} = b_r a_{r,r-1}` (proof.tex, 1-based). -/
theorem peelB_pred (a : Tab K) {r : ℕ} (hr : 2 ≤ r) (b : Vec K) :
    peelB a r b (r - 2) = b (r - 1) * a (r - 1) (r - 2) := by
  sorry

/-- **D4** (`prop:cut`(b), first half): `A^T b` restricted to `r-1` stages lies in `W_{q-1}`. -/
theorem wt_peel {a : Tab K} {r q : ℕ} {b : Vec K} (h : Wt a r q b) :
    Wt a (r - 1) (q - 1) (peelB a r b) := by
  rcases Nat.eq_zero_or_pos q with rfl | hq
  · intro w hw; omega
  · have h' : Wt a r ((q - 1) + 1) b := by rwa [Nat.sub_add_cancel hq]
    refine (Wt.peelB h').trunc (Nat.sub_le r 1) fun i hi1 hi2 => ?_
    have hi : i = r - 1 := by omega
    subst hi
    exact peelB_last a r b

/-- **D4**, moments: `m_j(A^T b) = m_{j+1}(b)/(j+1)`. -/
theorem momV_peel {a : Tab K} {r q : ℕ} {b : Vec K} (h : Wt a r q b) {j : ℕ} (hj : 1 ≤ j)
    (hjq : j + 2 ≤ q) :
    momV a (r - 1) (peelB a r b) j = momV a r b (j + 1) / ((j : K) + 1) := by
  sorry

/-- **D5** (`prop:cut`(b), second half): `(C - c_r) b` restricted to `r-1` stages lies in `W_{q-1}`. -/
theorem wt_cshift {a : Tab K} {r q : ℕ} {b : Vec K} (h : Wt a r q b) :
    Wt a (r - 1) (q - 1) (cshift a r b) := by
  rcases Nat.eq_zero_or_pos q with rfl | hq
  · intro w hw; omega
  · have hs := IsG.shiftC h (nodes a (r - 1))
    have hm : momV a r (cshift a r b) =
        fun k => momV a r b (k + 1) - nodes a (r - 1) * momV a r b k := by
      funext k
      unfold momV dot cshift
      rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun i _ => by ring
    have hW : Wt a r (q - 1) (cshift a r b) := by
      unfold Wt; rw [hm]; exact hs
    refine hW.trunc (Nat.sub_le r 1) fun i hi1 hi2 => ?_
    have hi : i = r - 1 := by omega
    subst hi
    exact cshift_last a r b

/-- **D5**, moments (no hypothesis). -/
theorem momV_cshift (a : Tab K) (r : ℕ) (b : Vec K) (j : ℕ) :
    momV a (r - 1) (cshift a r b) j = momV a r b (j + 1) - nodes a (r - 1) * momV a r b j := by
  rw [momV, ← dot_pred_of_last (cshift_last a r b)]
  unfold momV dot cshift
  rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
  exact Finset.sum_congr rfl fun i _ => by ring

/-- **D6.** A vector vanishing on stages `1..r-1` (0-based) has zero moments `m_k`, `k ≥ 1`. -/
theorem momV_eq_zero_of_P {a : Tab K} {r : ℕ} {u : Vec K}
    (hu : ∀ i, 1 ≤ i → i < r → u i = 0) {k : ℕ} (hk : 1 ≤ k) : momV a r u k = 0 := by
  sorry

/-- **D7** (`prop:cut`(c), first claim): `(A^T b)_{r-1} ≠ 0` (1-based) if some `m_j ≠ 0`,
`2 ≤ j ≤ r-1`. -/
theorem peel_last_ne [CharZero K] {a : Tab K} {r : ℕ} {b : Vec K} (hI : Irred a r) (hr : 3 ≤ r)
    (hW : Wt a r r b) {j : ℕ} (hj2 : 2 ≤ j) (hjr : j ≤ r - 1) (hm : momV a r b j ≠ 0) :
    peelB a r b (r - 2) ≠ 0 := by
  sorry

/-- **D8** (`eq:cut`, vector part): `(c_i - c_r) b_i = λ (A^T b)_i` on stages `2..r`. -/
theorem cut_vec [CharZero K] {a : Tab K} {r : ℕ} {b : Vec K} (hI : Irred a r) (hr : 3 ≤ r)
    (hW : Wt a r r b) {j : ℕ} (hj2 : 2 ≤ j) (hjr : j ≤ r - 1) (hm : momV a r b j ≠ 0) :
    ∀ i, 1 ≤ i → i < r → (nodes a i - nodes a (r - 1)) * b i = cutLam a r b * peelB a r b i := by
  sorry

/-- **D9** (`eq:cut`, moment part): `(j+1) c_r m_j = (j+1-λ) m_{j+1}` for `1 ≤ j ≤ r-2`. -/
theorem cut_mom [CharZero K] {a : Tab K} {r : ℕ} {b : Vec K} (hI : Irred a r) (hr : 3 ≤ r)
    (hW : Wt a r r b) {j : ℕ} (hj2 : 2 ≤ j) (hjr : j ≤ r - 1) (hm : momV a r b j ≠ 0)
    {k : ℕ} (hk1 : 1 ≤ k) (hkr : k ≤ r - 2) :
    ((k : K) + 1) * nodes a (r - 1) * momV a r b k =
      ((k : K) + 1 - cutLam a r b) * momV a r b (k + 1) := by
  sorry

/-- **D10.** `m_{r-1} ≠ 0` forces `(A^T b)_{r-1} ≠ 0` (1-based), via the word `A^{r-2}`. -/
theorem peel_last_ne_of_top [CharZero K] {a : Tab K} {r : ℕ} {b : Vec K} (hr : 2 ≤ r)
    (hW : Wt a r r b) (hm : momV a r b (r - 1) ≠ 0) : peelB a r b (r - 2) ≠ 0 := by
  sorry

/-- **D11** (core of `prop:geom`). -/
theorem geom_step [CharZero K] {a : Tab K} {r : ℕ} {b : Vec K} (hI : Irred a r) (hr : 5 ≤ r)
    (hW : Wt a r r b) (hm : ∀ j, 1 ≤ j → j ≤ r - 1 → momV a r b j ≠ 0) :
    cutLam a r b = 0 ∧ nodes a (r - 1) ≠ 0 ∧ nodes a (r - 2) = nodes a (r - 1) ∧
      cutLam a (r - 1) (peelB a r b) = cutLam a r b - 1 := by
  sorry

/-- **D12** (`prop:geom`): all moments `m_1..m_{r-1}` nonzero forces `r = 5` and geometric
moments with ratio `c_5` (1-based). -/
theorem diag_geom [CharZero K] {a : Tab K} {r : ℕ} {b : Vec K} (hI : Irred a r) (hr : 5 ≤ r)
    (hW : Wt a r r b) (hm : ∀ j, 1 ≤ j → j ≤ r - 1 → momV a r b j ≠ 0) :
    r = 5 ∧ nodes a 4 ≠ 0 ∧ ∀ j, 1 ≤ j → j ≤ 3 → momV a r b (j + 1) = nodes a 4 * momV a r b j := by
  sorry

/-- **D13** (`prop:supp`): the support `S = {j ∈ [1, r-1] : m_j ≠ 0}` is in `{1,2}` (i), in
`{1, r-1}` (ii), or `r = 5` and the moments are geometric with ratio `c_5 ≠ 0` (iii). -/
theorem diag_supp [CharZero K] {a : Tab K} {r : ℕ} {b : Vec K} (hI : Irred a r) (hr : 5 ≤ r)
    (hW : Wt a r r b) :
    (∀ j, 3 ≤ j → j ≤ r - 1 → momV a r b j = 0) ∨
    (∀ j, 2 ≤ j → j ≤ r - 2 → momV a r b j = 0) ∨
    (r = 5 ∧ nodes a 4 ≠ 0 ∧ momV a r b 1 ≠ 0 ∧
      ∀ j, 1 ≤ j → j ≤ 3 → momV a r b (j + 1) = nodes a 4 * momV a r b j) := by
  sorry

end RK
