import RKBound.P2.Blocks.TailSetup

/-!
# Phase II, part b: `lem:T5` (proof.tex §5.6, `eq:rec5`)

Blueprint: `notes/p2b_blocks_tails_blueprint.md` §4.4 (T5a–T5c), with interface fixes
* 19 (E5): T5(c) is dropped; T5(b′) is `H4 = 0 → H3 = 0` with no condition on `a_{s,s-1}`
  (if `a_{s,s-1} = 0` and `H3 ≠ 0`, the old T5(c) gives `c_e = c_{e+1} = c_{e+2} = 1`, so
  `A²Cv = A²v` on the tail and eq:pairC gives `(n+3) H3 = 0`);
* 13: the wrapper `T5_poly` in the callers' form (`Cat`, `IsRight`, `H j = Lmom (n+j) h`).

0-based: the tail is `e, …, e+4`, `s = e+5`. Helper lemmas added by proof agents must carry the
prefix `t5_`.
-/

open Finset BigOperators Polynomial

noncomputable section

namespace RK

variable {K : Type*} [Field K]

/-! ### Helpers (prefix `t5_`) -/

/-- Linearity of `A^t`. -/
theorem t5_iter_lin (a : Tab K) (α β : K) (x y : Vec K) (t : ℕ) :
    (mulA a)^[t] (fun i => α * x i + β * y i) =
      fun i => α * (mulA a)^[t] x i + β * (mulA a)^[t] y i := by
  induction t with
  | zero => rfl
  | succ t ih =>
    simp only [Function.iterate_succ_apply', ih]
    funext i
    simp only [mulA, Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun j _ => by ring

/-- Linearity of `dot`. -/
theorem t5_dot_lin (s : ℕ) (u : Vec K) (α β : K) (x y : Vec K) :
    dot s u (fun i => α * x i + β * y i) = α * dot s u x + β * dot s u y := by
  simp only [dot, Finset.mul_sum, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun i _ => by ring

/-- The word `A^r C A^i` acting on `v`. -/
theorem t5_act_ACA (a : Tab K) (r i : ℕ) (v : Vec K) :
    act a (wA r ++ Letter.C :: wA i) v = (mulA a)^[r] (mulC a ((mulA a)^[i] v)) := by
  rw [act_eq_actG, actG_append, actG_cons_C, actG_wA, actG_wA]; rfl

/-- `eq:rec4`/`eq:rec5` from an expansion `C A^i v = α A^i v + θ A^{i+1} v` on the tail. -/
theorem t5_rec {a : Tab K} {b d v : Vec K} {n s J : ℕ} {H : ℕ → K}
    (hT : TailData a b d v n s J H) {i j : ℕ} {α θ : K}
    (hexp : ∀ k < s, mulC a ((mulA a)^[i] v) k =
      α * (mulA a)^[i] v k + θ * (mulA a)^[i + 1] v k)
    (hij : i + j + 1 ≤ J) :
    (1 - α) * H (i + j) = (θ + (n : K) + (j : K) + 1) * H (i + j + 1) := by
  have h1 := hT.hC i j hij
  have h2 := tail_dot_congr b (tail_iter_congr a (x := mulC a ((mulA a)^[i] v))
    (y := fun k => α * (mulA a)^[i] v k + θ * (mulA a)^[i + 1] v k) hexp j)
  rw [h2, t5_iter_lin, t5_dot_lin, ← Function.iterate_add_apply, ← Function.iterate_add_apply,
    hT.hb (j + i) (by omega), hT.hb (j + (i + 1)) (by omega), Nat.add_comm j i,
    show j + (i + 1) = i + j + 1 by omega] at h1
  linear_combination -h1

/-- TS3 + TS4: on a tail of length `m` with nonzero leads, `C A^i v = c_{e+i} A^i v + θ A^{i+1} v`
on the stages `< e+m` (the coefficients of `A^l v`, `l ≥ i+2`, are killed by `hd`). -/
theorem t5_expC {a : Tab K} {b d v : Vec K} {n e m J : ℕ} {H : ℕ → K}
    (hT : TailData a b d v n (e + m) J H) (hJ : m ≤ J + 1) (hv : ∀ i < e, v i = 0)
    (hlead : ∀ l < m, (mulA a)^[l] v (e + l) ≠ 0)
    (hδ : dot (e + m) d ((mulA a)^[m - 1] v) ≠ 0) {i : ℕ} (hi : i + 1 < m) :
    ∃ θ : K, ∀ k < e + m, mulC a ((mulA a)^[i] v) k =
      nodes a (e + i) * (mulA a)^[i] v k + θ * (mulA a)^[i + 1] v k := by
  have hx : ∀ k < e + i, mulC a ((mulA a)^[i] v) k = 0 := fun k hk => by
    show nodes a k * _ = 0
    rw [mulA_iter_vanish a hv i k hk, mul_zero]
  obtain ⟨κ, hκ, hκi⟩ := tail_tri_expand a hv hlead (by omega : i < m) hx
  have hz : ∀ l ∈ Finset.Ico (i + 1 + 1) m, κ l = 0 := by
    intro l hl
    rw [Finset.mem_Ico] at hl
    have h1 := tail_dexp hT hJ hv hκ (r := m - 1 - l) (by omega)
    have h0 : dot (e + m) d ((mulA a)^[m - 1 - l] (mulC a ((mulA a)^[i] v))) = 0 := by
      rw [← t5_act_ACA]
      exact hT.hd _ (by simp; omega)
    rw [h0, show m - 1 - (m - 1 - l) = l by omega] at h1
    exact (mul_eq_zero.1 h1.symm).resolve_right hδ
  refine ⟨κ (i + 1), fun k hk => ?_⟩
  rw [hκ k hk, Finset.sum_eq_sum_Ico_succ_bot (by omega : i < m),
    Finset.sum_eq_sum_Ico_succ_bot (by omega : i + 1 < m),
    Finset.sum_eq_zero (fun l hl => by rw [hz l hl, zero_mul]), add_zero, hκi]
  have hl0 := hlead i (by omega)
  have : mulC a ((mulA a)^[i] v) (e + i) = nodes a (e + i) * (mulA a)^[i] v (e + i) := rfl
  rw [this, mul_div_cancel_right₀ _ hl0]

/-- TS5: paths through a vanishing edge `a_{k+1+t, k+t}`: `b^T A^t C x = c_k b^T A^t x` over
`k+t+2` stages when `x` vanishes below `k`. -/
theorem t5_lastC (a : Tab K) (u x : Vec K) {k t : ℕ} (hx : ∀ i < k, x i = 0) (ht : 1 ≤ t)
    (ha : a (k + 1 + t) (k + t) = 0) :
    dot (k + 1 + t + 1) u ((mulA a)^[t] (mulC a x)) =
      nodes a k * dot (k + 1 + t + 1) u ((mulA a)^[t] x) := by
  have hy : ∀ i < k + 1, (fun i => (1 : K) * mulC a x i + (-nodes a k) * x i) i = 0 := by
    intro i hi
    show 1 * (nodes a i * x i) + -nodes a k * x i = 0
    by_cases h : i < k
    · rw [hx i h]; ring
    · rw [show i = k by omega]; ring
  have ha' : a (k + 1 + t) (k + 1 + t - 1) = 0 := by
    rw [show k + 1 + t - 1 = k + t by omega]; exact ha
  have h0 := tail_iter_last_zero a u _ hy ht ha'
  rw [t5_iter_lin, t5_dot_lin] at h0
  linear_combination h0

section TailLevel

variable [CharZero K] {a : Tab K} {b d v : Vec K} {n e J : ℕ} {H : ℕ → K}

/-- **T5(a)**: `H4 ≠ 0` ⇒ `H1 = H2 = H3 = 0`. -/
theorem tail5_a (hT : TailData a b d v n (e + 5) J H) (hJ : 4 ≤ J) (hv : ∀ i < e, v i = 0)
    (hds : d (e + 4) ≠ 0) (hbs : b (e + 4) ≠ 0) (hcs : nodes a (e + 4) ≠ 1) (h4 : H 4 ≠ 0) :
    H 1 = 0 ∧ H 2 = 0 ∧ H 3 = 0 := by
  have hH4 : dot (e + 5) b ((mulA a)^[4] v) ≠ 0 := by rw [hT.hb 4 hJ]; exact h4
  have hlead : ∀ l < 5, (mulA a)^[l] v (e + l) ≠ 0 :=
    tail_leads_ne a hv (m := 5) (by norm_num) hH4
  have hδ : dot (e + 5) d ((mulA a)^[5 - 1] v) ≠ 0 := by
    have h := tail_dot_last d ((mulA a)^[4] v) (e + 4) (mulA_iter_vanish a hv 4)
    show dot (e + 4 + 1) d ((mulA a)^[4] v) ≠ 0
    rw [h]; exact mul_ne_zero hds (hlead 4 (by norm_num))
  obtain ⟨θ0, hθ0⟩ := t5_expC hT (by omega) hv hlead hδ (i := 0) (by norm_num)
  obtain ⟨θ1, hθ1⟩ := t5_expC hT (by omega) hv hlead hδ (i := 1) (by norm_num)
  obtain ⟨θ2, hθ2⟩ := t5_expC hT (by omega) hv hlead hδ (i := 2) (by norm_num)
  have a0 : (1 - nodes a e) * H 0 = (θ0 + (n : K) + ((0 : ℕ) : K) + 1) * H 1 :=
    t5_rec hT hθ0 (j := 0) (by omega)
  have a1 : (1 - nodes a e) * H 1 = (θ0 + (n : K) + ((1 : ℕ) : K) + 1) * H 2 :=
    t5_rec hT hθ0 (j := 1) (by omega)
  have a2 : (1 - nodes a e) * H 2 = (θ0 + (n : K) + ((2 : ℕ) : K) + 1) * H 3 :=
    t5_rec hT hθ0 (j := 2) (by omega)
  have a3 : (1 - nodes a e) * H 3 = (θ0 + (n : K) + ((3 : ℕ) : K) + 1) * H 4 :=
    t5_rec hT hθ0 (j := 3) (by omega)
  have b1 : (1 - nodes a (e + 1)) * H 2 = (θ1 + (n : K) + ((1 : ℕ) : K) + 1) * H 3 :=
    t5_rec hT hθ1 (j := 1) (by omega)
  have b2 : (1 - nodes a (e + 1)) * H 3 = (θ1 + (n : K) + ((2 : ℕ) : K) + 1) * H 4 :=
    t5_rec hT hθ1 (j := 2) (by omega)
  have g0 : (1 - nodes a (e + 2)) * H 2 = (θ2 + (n : K) + ((0 : ℕ) : K) + 1) * H 3 :=
    t5_rec hT hθ2 (j := 0) (by omega)
  have g1 : (1 - nodes a (e + 2)) * H 3 = (θ2 + (n : K) + ((1 : ℕ) : K) + 1) * H 4 :=
    t5_rec hT hθ2 (j := 1) (by omega)
  push_cast at a0 a1 a2 a3 b1 b2 g0 g1
  -- Step 1: `H 3 = 0`.
  have h3 : H 3 = 0 := by
    by_contra h3
    have hD0 : (1 - nodes a e) * (H 3 ^ 2 - H 2 * H 4) = H 3 * H 4 := by
      linear_combination H 3 * a3 - H 4 * a2
    have hD1 : (1 - nodes a (e + 1)) * (H 3 ^ 2 - H 2 * H 4) = H 3 * H 4 := by
      linear_combination H 3 * b2 - H 4 * b1
    have hD2 : (1 - nodes a (e + 2)) * (H 3 ^ 2 - H 2 * H 4) = H 3 * H 4 := by
      linear_combination H 3 * g1 - H 4 * g0
    have hDne : H 3 ^ 2 - H 2 * H 4 ≠ 0 := by
      intro h0; rw [h0, mul_zero] at hD0; exact mul_ne_zero h3 h4 hD0.symm
    have hc01 : nodes a e = nodes a (e + 1) := by
      have : (nodes a (e + 1) - nodes a e) * (H 3 ^ 2 - H 2 * H 4) = 0 := by
        linear_combination hD0 - hD1
      exact (sub_eq_zero.1 ((mul_eq_zero.1 this).resolve_right hDne)).symm
    have hc12 : nodes a (e + 1) = nodes a (e + 2) := by
      have : (nodes a (e + 2) - nodes a (e + 1)) * (H 3 ^ 2 - H 2 * H 4) = 0 := by
        linear_combination hD1 - hD2
      exact (sub_eq_zero.1 ((mul_eq_zero.1 this).resolve_right hDne)).symm
    have hθ0z : θ0 = 0 := by
      have hl1 : mulA a v (e + 1) ≠ 0 := hlead 1 (by norm_num)
      have h' : nodes a (e + 1) * v (e + 1) = nodes a e * v (e + 1) + θ0 * mulA a v (e + 1) :=
        hθ0 (e + 1) (by omega)
      have : θ0 * mulA a v (e + 1) = 0 := by
        rw [← hc01] at h'; linear_combination -h'
      exact (mul_eq_zero.1 this).resolve_right hl1
    have hθ1z : θ1 = 0 := by
      have hl2 : (mulA a)^[2] v (e + 2) ≠ 0 := hlead 2 (by norm_num)
      have h' : nodes a (e + 2) * (mulA a)^[1] v (e + 2) =
          nodes a (e + 1) * (mulA a)^[1] v (e + 2) + θ1 * (mulA a)^[2] v (e + 2) :=
        hθ1 (e + 2) (by omega)
      have : θ1 * (mulA a)^[2] v (e + 2) = 0 := by
        rw [← hc12] at h'; linear_combination -h'
      exact (mul_eq_zero.1 this).resolve_right hl2
    have : H 4 = 0 := by
      linear_combination b2 - a3 - H 3 * hc01 - H 4 * hθ0z + H 4 * hθ1z
    exact h4 this
  -- Step 2: `H 2 = H 1 = 0`.
  have hθ : θ0 + (n : K) + 3 + 1 = 0 := by
    rw [h3, mul_zero] at a3; exact (mul_eq_zero.1 a3.symm).resolve_right h4
  rw [h3, mul_zero] at a2
  by_cases hc : 1 - nodes a e = 0
  · have e2 : (2 : K) * H 2 = 0 := by
      rw [hc, zero_mul] at a1; linear_combination a1 + H 2 * hθ
    have hH2 : H 2 = 0 := (mul_eq_zero.1 e2).resolve_left two_ne_zero
    have e1 : (3 : K) * H 1 = 0 := by
      rw [hc, zero_mul] at a0; linear_combination a0 + H 1 * hθ
    have hH1 : H 1 = 0 := (mul_eq_zero.1 e1).resolve_left three_ne_zero
    exact ⟨hH1, hH2, h3⟩
  · have hH2 : H 2 = 0 := (mul_eq_zero.1 a2).resolve_left hc
    rw [hH2, mul_zero] at a1
    exact ⟨(mul_eq_zero.1 a1).resolve_left hc, hH2, h3⟩

/-- **T5(b′)** (E5): `H4 = 0` ⇒ `H3 = 0`. -/
theorem tail5_b (hT : TailData a b d v n (e + 5) J H) (hJ : 4 ≤ J) (hv : ∀ i < e, v i = 0)
    (hds : d (e + 4) ≠ 0) (hbs : b (e + 4) ≠ 0) (hcs : nodes a (e + 4) ≠ 1) (h4 : H 4 = 0) :
    H 3 = 0 := by
  by_cases ha : a (e + 4) (e + 3) = 0
  · -- E5: this branch forces `c_e = c_{e+1} = c_{e+2} = 1`, hence `(n+3) H 3 = 0`.
    by_contra h3
    have hC03 : dot (e + 5) b ((mulA a)^[3] (mulC a v)) =
        H 3 - ((n : K) + ((3 : ℕ) : K) + 1) * H 4 := hT.hC 0 3 (by omega)
    have hC12 : dot (e + 5) b ((mulA a)^[2] (mulC a ((mulA a)^[1] v))) =
        H 3 - ((n : K) + ((2 : ℕ) : K) + 1) * H 4 := hT.hC 1 2 (by omega)
    have hC21 : dot (e + 5) b ((mulA a)^[1] (mulC a ((mulA a)^[2] v))) =
        H 3 - ((n : K) + ((1 : ℕ) : K) + 1) * H 4 := hT.hC 2 1 (by omega)
    have hC02 : dot (e + 5) b ((mulA a)^[2] (mulC a v)) =
        H 2 - ((n : K) + ((2 : ℕ) : K) + 1) * H 3 := hT.hC 0 2 (by omega)
    have hb2 : dot (e + 5) b ((mulA a)^[2] v) = H 2 := hT.hb 2 (by omega)
    have hb3 : dot (e + 5) b ((mulA a)^[3] v) = H 3 := hT.hb 3 (by omega)
    have hb3' : dot (e + 5) b ((mulA a)^[2] ((mulA a)^[1] v)) = H 3 := hT.hb 3 (by omega)
    have hb3'' : dot (e + 5) b ((mulA a)^[1] ((mulA a)^[2] v)) = H 3 := hT.hb 3 (by omega)
    have L0 : dot (e + 5) b ((mulA a)^[3] (mulC a v)) =
        nodes a e * dot (e + 5) b ((mulA a)^[3] v) :=
      t5_lastC a b v (k := e) (t := 3) hv (by norm_num) ha
    have L1 : dot (e + 5) b ((mulA a)^[2] (mulC a ((mulA a)^[1] v))) =
        nodes a (e + 1) * dot (e + 5) b ((mulA a)^[2] ((mulA a)^[1] v)) :=
      t5_lastC a b ((mulA a)^[1] v) (k := e + 1) (t := 2) (mulA_iter_vanish a hv 1)
        (by norm_num) ha
    have L2 : dot (e + 5) b ((mulA a)^[1] (mulC a ((mulA a)^[2] v))) =
        nodes a (e + 2) * dot (e + 5) b ((mulA a)^[1] ((mulA a)^[2] v)) :=
      t5_lastC a b ((mulA a)^[2] v) (k := e + 2) (t := 1) (mulA_iter_vanish a hv 2)
        (by norm_num) ha
    rw [hC03, hb3, h4] at L0
    rw [hC12, hb3', h4] at L1
    rw [hC21, hb3'', h4] at L2
    have hce : nodes a e = 1 := by
      have : (1 - nodes a e) * H 3 = 0 := by linear_combination L0
      exact (sub_eq_zero.1 ((mul_eq_zero.1 this).resolve_right h3)).symm
    have hc1 : nodes a (e + 1) = 1 := by
      have : (1 - nodes a (e + 1)) * H 3 = 0 := by linear_combination L1
      exact (sub_eq_zero.1 ((mul_eq_zero.1 this).resolve_right h3)).symm
    have hc2 : nodes a (e + 2) = 1 := by
      have : (1 - nodes a (e + 2)) * H 3 = 0 := by linear_combination L2
      exact (sub_eq_zero.1 ((mul_eq_zero.1 this).resolve_right h3)).symm
    have hy : ∀ i < e + 3, (fun i => (1 : K) * mulC a v i + (-1) * v i) i = 0 := by
      intro i hi
      show 1 * (nodes a i * v i) + -1 * v i = 0
      by_cases h : i < e
      · rw [hv i h]; ring
      · rcases (show i = e ∨ i = e + 1 ∨ i = e + 2 by omega) with h' | h' | h'
        · rw [h', hce]; ring
        · rw [h', hc1]; ring
        · rw [h', hc2]; ring
    have h0 : dot (e + 5) b ((mulA a)^[2] (fun i => (1 : K) * mulC a v i + (-1) * v i)) = 0 := by
      unfold dot
      exact Finset.sum_eq_zero fun i hi => by
        rw [mulA_iter_vanish a hy 2 i (by simp at hi; omega), mul_zero]
    rw [t5_iter_lin, t5_dot_lin, hC02, hb2] at h0
    have hn : (n : K) + 2 + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero (n + 2)
    have : ((n : K) + 2 + 1) * H 3 = 0 := by push_cast at h0; linear_combination -h0
    exact h3 ((mul_eq_zero.1 this).resolve_left hn)
  · have hA : dot (e + 5) b ((mulA a)^[4] v) =
        b (e + 4) * a (e + 4) (e + 3) * (mulA a)^[3] v (e + 3) :=
      tail_dot_mulA_last a b _ (e + 3) (mulA_iter_vanish a hv 3)
    rw [hT.hb 4 hJ, h4] at hA
    have hy : (mulA a)^[3] v (e + 3) = 0 :=
      (mul_eq_zero.1 hA.symm).resolve_left (mul_ne_zero hbs ha)
    have hCl : dot (e + 5) b (mulC a ((mulA a)^[3] v)) -
        nodes a (e + 4) * dot (e + 5) b ((mulA a)^[3] v) =
        b (e + 3) * (nodes a (e + 3) - nodes a (e + 4)) * (mulA a)^[3] v (e + 3) :=
      tail_dot_mulC_last a b _ (e + 3) (mulA_iter_vanish a hv 3)
    have hC30 : dot (e + 5) b (mulC a ((mulA a)^[3] v)) =
        H 3 - ((n : K) + ((0 : ℕ) : K) + 1) * H 4 := hT.hC 3 0 (by omega)
    rw [hy, mul_zero, hC30, hT.hb 3 (by omega), h4, mul_zero, sub_zero] at hCl
    have : (1 - nodes a (e + 4)) * H 3 = 0 := by linear_combination hCl
    exact (mul_eq_zero.1 this).resolve_left (sub_ne_zero.2 (Ne.symm hcs))

end TailLevel

/-- **`lem:T5`** in the callers' form (fixes 13, 19): (a) and (b′) with `H j = Lmom (n+j) h`. -/
theorem T5_poly [CharZero K] {n p s k e : ℕ} {a : Tab K} {b v : Vec K} {h : K[X]}
    (hG : Cat n p s a b) (hb : b (s - 1) ≠ 0) (hc : nodes a (s - 1) ≠ 1) (hR : IsRight a k v h)
    (hv : ∀ i < e, v i = 0) (hs : e + 5 = s) (hk : k + 6 ≤ p) :
    (Lmom (n + 4) h ≠ 0 → Lmom (n + 1) h = 0 ∧ Lmom (n + 2) h = 0 ∧ Lmom (n + 3) h = 0) ∧
    (Lmom (n + 4) h = 0 → Lmom (n + 3) h = 0) := by
  subst hs
  have hT := tailData_of_cat hG hR (by omega)
  have hJ : 4 ≤ p - 2 - k := by omega
  have hb' : b (e + 4) ≠ 0 := hb
  have hc' : nodes a (e + 4) ≠ 1 := hc
  have hd' : defect a (e + 5) n b (e + 4) ≠ 0 := defect_last_ne n hb hc
  exact ⟨fun h4 => tail5_a hT hJ hv hd' hb' hc' h4, fun h4 => tail5_b hT hJ hv hd' hb' hc' h4⟩

end RK
