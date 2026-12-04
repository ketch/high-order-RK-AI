import RKBound.Defs
import RKBound.Witness.Defs

/-!
# Witness: evaluation of the computable arithmetic (blueprint Section 4.1)

`evalQ t p` evaluates an ascending coefficient list at `t`; `ev t y (u, v) = u(t) + v(t) y`.
At a point `(t, y)` of the tower (`IsPoint T t y`: `F(t) = 0` in the monic form and
`y² = P₁(t) y + P₀(t)`), `ev` is additive and multiplicative for the operations of
`RKBound/Witness/Defs.lean`. Everything here holds over any field `K` of characteristic 0.
-/

open Finset BigOperators

set_option linter.unusedSectionVars false

namespace RK.Witness

variable {K : Type*} [Field K] [CharZero K]

/-- Horner evaluation of an ascending coefficient list. -/
def evalQ (t : K) : Q → K
  | [] => 0
  | a :: p => (a : K) + t * evalQ t p

/-- Evaluation of `u(t) + v(t) y`. -/
def ev (t y : K) (x : E) : K := evalQ t x.1 + evalQ t x.2 * y

/-- Entry `i` of an evaluated vector (`0` beyond the end). -/
def evV (t y : K) (v : List E) (i : ℕ) : K := ev t y (v.getD i ZERO)

/-- `(t, y)` is a point of the tower `T`: `t⁸ = Σ (−Fᵢ/F₈) tⁱ` and `y² = P₁(t) y + P₀(t)`. -/
def IsPoint (T : Tower) (t y : K) : Prop :=
  t ^ 8 = evalQ t T.negFmD.reverse ∧ y ^ 2 = evalQ t T.P1 * y + evalQ t T.P0

theorem evalQ_nil (t : K) : evalQ t [] = 0 := rfl

theorem evalQ_cons (t : K) (a : ℚ) (p : Q) : evalQ t (a :: p) = (a : K) + t * evalQ t p := rfl

theorem evalQ_padd (t : K) (p q : Q) : evalQ t (padd p q) = evalQ t p + evalQ t q := by
  induction p generalizing q with
  | nil => simp [padd, evalQ]
  | cons a p ih =>
    cases q with
    | nil => simp [padd, evalQ]
    | cons b q => simp only [padd, evalQ, ih]; push_cast; ring

theorem evalQ_pscale (t : K) (c : ℚ) (p : Q) : evalQ t (pscale c p) = (c : K) * evalQ t p := by
  induction p with
  | nil => simp [pscale, evalQ]
  | cons a p ih => simp only [pscale, evalQ, ih]; push_cast; ring

theorem evalQ_pmul (t : K) (p q : Q) : evalQ t (pmul p q) = evalQ t p * evalQ t q := by
  induction p with
  | nil => simp [pmul, evalQ]
  | cons a p ih =>
    simp only [pmul, evalQ_padd, evalQ_pscale, evalQ, ih]; push_cast; ring

theorem evalQ_append_zeros (t : K) (p : Q) (k : ℕ) :
    evalQ t (p ++ List.replicate k 0) = evalQ t p := by
  induction p with
  | nil =>
    induction k with
    | zero => rfl
    | succ k ih => simp only [List.nil_append, List.replicate_succ, evalQ] at ih ⊢; rw [ih]; simp
  | cons a p ih => simp only [List.cons_append, evalQ, ih]

theorem evalQ_eq_sum (t : K) (p : Q) :
    evalQ t p = ∑ i ∈ range p.length, ((p.getD i 0 : ℚ) : K) * t ^ i := by
  induction p with
  | nil => simp [evalQ]
  | cons a p ih =>
    rw [evalQ, ih, List.length_cons, Finset.sum_range_succ', Finset.mul_sum]
    simp only [List.getD_cons_succ, List.getD_cons_zero, pow_zero, mul_one, pow_succ]
    rw [add_comm]; congr 1; refine Finset.sum_congr rfl fun i _ => by ring

theorem length_stepD (c : ℚ) (rest f : Q) (h : f.length ≤ rest.length) :
    (stepD c rest f).length = rest.length := by
  induction rest generalizing f with
  | nil => cases f with
    | nil => simp [stepD]
    | cons _ _ => simp at h
  | cons r rs ih => cases f with
    | nil => simp [stepD]
    | cons a fs => simp only [stepD, List.length_cons] at h ⊢; rw [ih fs (by omega)]

theorem length_negFmD (T : Tower) : T.negFmD.length = 8 := by
  simp [Tower.negFmD, T.hlen]

/-- Descending evaluation: `ar_evalD t (a :: l) = a t^|l| + ar_evalD t l`. -/
def ar_evalD (t : K) : Q → K
  | [] => 0
  | a :: l => (a : K) * t ^ l.length + ar_evalD t l

theorem ar_evalQ_append (t : K) (l m : Q) :
    evalQ t (l ++ m) = evalQ t l + t ^ l.length * evalQ t m := by
  induction l with
  | nil => simp [evalQ]
  | cons a l ih => simp only [List.cons_append, evalQ, ih, List.length_cons]; ring

theorem ar_evalQ_reverse (t : K) (l : Q) : evalQ t l.reverse = ar_evalD t l := by
  induction l with
  | nil => rfl
  | cons a l ih =>
    rw [List.reverse_cons, ar_evalQ_append, ih, List.length_reverse, ar_evalD]
    simp [evalQ]; ring

theorem ar_evalD_stepD (t : K) (c : ℚ) (rs fs : Q) (h : fs.length ≤ rs.length) :
    ar_evalD t (stepD c rs fs) =
      ar_evalD t rs + (c : K) * t ^ (rs.length - fs.length) * ar_evalD t fs := by
  induction rs generalizing fs with
  | nil => cases fs with
    | nil => simp [stepD, ar_evalD]
    | cons _ _ => simp at h
  | cons r rs ih => cases fs with
    | nil => simp [stepD, ar_evalD]
    | cons f fs =>
      simp only [List.length_cons] at h
      have hl : fs.length ≤ rs.length := by omega
      simp only [stepD, ar_evalD, ih fs hl, length_stepD c rs fs hl, List.length_cons,
        Nat.add_sub_add_right]
      push_cast
      have : t ^ (rs.length - fs.length) * t ^ fs.length = t ^ rs.length := by
        rw [← pow_add, Nat.sub_add_cancel hl]
      linear_combination -((c : K) * (f : K)) * this

theorem ar_getD_zipWith {α β γ : Type*} (f : α → β → γ) (l : List α) (v : List β) {i : ℕ}
    (da : α) (db : β) (dc : γ) (hi : i < min l.length v.length) :
    (List.zipWith f l v).getD i dc = f (l.getD i da) (v.getD i db) := by
  induction l generalizing v i with
  | nil => simp at hi
  | cons a l ih =>
    cases v with
    | nil => simp at hi
    | cons b v =>
      cases i with
      | zero => simp
      | succ i =>
        simp only [List.zipWith_cons_cons, List.getD_cons_succ]
        exact ih v (by simp only [List.length_cons, Nat.succ_min_succ] at hi; omega)

/-- One reduction step preserves the value (descending lists, read through `reverse`). -/
theorem evalQ_rev_stepD (T : Tower) (t : K) (c : ℚ) (rest : Q) (h : 8 ≤ rest.length)
    (hmon : t ^ 8 = evalQ t T.negFmD.reverse) :
    evalQ t (stepD c rest T.negFmD).reverse = evalQ t (c :: rest).reverse := by
  rw [ar_evalQ_reverse t (stepD c rest T.negFmD), ar_evalQ_reverse t (c :: rest),
    ar_evalD_stepD t c rest T.negFmD (by rw [length_negFmD]; exact h),
    ← ar_evalQ_reverse t T.negFmD, ← hmon, length_negFmD, ar_evalD]
  rw [mul_assoc, ← pow_add, Nat.sub_add_cancel h]; ring

theorem evalQ_redD (T : Tower) (t : K) (hmon : t ^ 8 = evalQ t T.negFmD.reverse) :
    ∀ (k : ℕ) (r : Q), k + 8 ≤ r.length → evalQ t (redD T k r).reverse = evalQ t r.reverse := by
  intro k
  induction k with
  | zero => intro r _; rfl
  | succ k ih =>
    intro r hr
    cases r with
    | nil => simp at hr
    | cons c rest =>
      simp only [List.length_cons] at hr
      have h8 : 8 ≤ rest.length := by omega
      simp only [redD]
      rw [ih _ (by rw [length_stepD _ _ _ (by rw [length_negFmD]; exact h8)]; omega),
        evalQ_rev_stepD T t c rest h8 hmon]

theorem evalQ_redF (T : Tower) (t : K) (hmon : t ^ 8 = evalQ t T.negFmD.reverse) (p : Q) :
    evalQ t (redF T p) = evalQ t p := by
  unfold redF pad8
  rw [evalQ_append_zeros]
  by_cases h : 8 ≤ p.length
  · rw [evalQ_redD T t hmon _ _ (by rw [List.length_reverse]; omega), List.reverse_reverse]
  · rw [show p.length - 8 = 0 by omega]; simp [redD]

theorem isZ_eval (t : K) (p : Q) (h : isZ p = true) : evalQ t p = 0 := by
  induction p with
  | nil => rfl
  | cons a p ih =>
    simp only [isZ, List.all_cons, Bool.and_eq_true, beq_iff_eq] at h
    simp only [evalQ, h.1, ih h.2]; simp

theorem ev_ZERO (t y : K) : ev t y ZERO = 0 := by
  simp only [ev, ZERO, pad8, evalQ_append_zeros, evalQ]; ring

theorem ev_ONE (t y : K) : ev t y ONE = 1 := by
  simp only [ev, ONE, pad8, evalQ_append_zeros, evalQ]; simp

theorem isZero_ev (t y : K) (x : E) (h : isZero x = true) : ev t y x = 0 := by
  simp only [isZero, Bool.and_eq_true] at h
  simp [ev, isZ_eval t _ h.1, isZ_eval t _ h.2]

theorem ev_add (t y : K) (x z : E) : ev t y (add x z) = ev t y x + ev t y z := by
  simp only [ev, add, evalQ_padd]; ring

theorem ev_mul (T : Tower) {t y : K} (hp : IsPoint T t y) (x z : E) :
    ev t y (mul T x z) = ev t y x * ev t y z := by
  obtain ⟨hmon, hy⟩ := hp
  unfold mul
  split_ifs with h0 h1
  · rw [ev_ZERO]
    simp only [Bool.or_eq_true] at h0
    rcases h0 with h0 | h0 <;> simp [isZero_ev t y _ h0]
  · simp only [ev, evalQ_redF T t hmon, evalQ_padd, evalQ_pmul]
    simp only [Bool.or_eq_true] at h1
    rcases h1 with h1 | h1 <;> simp only [isZ_eval t _ h1] <;> ring
  · simp only [ev, evalQ_redF T t hmon, evalQ_padd, evalQ_pmul]
    linear_combination -(evalQ t x.2 * evalQ t z.2) * hy

theorem ev_sumE (t y : K) (l : List E) : ev t y (sumE l) = (l.map (ev t y)).sum := by
  induction l with
  | nil => simp [sumE, ev_ZERO]
  | cons a l ih => simp [sumE, ev_add, ih]

theorem ev_sumE_zipWith (T : Tower) {t y : K} (hp : IsPoint T t y) (l v : List E) :
    ev t y (sumE (List.zipWith (mul T) l v)) =
      ∑ j ∈ range (min l.length v.length), evV t y l j * evV t y v j := by
  induction l generalizing v with
  | nil => simp [sumE, ev_ZERO]
  | cons a l ih =>
    cases v with
    | nil => simp [sumE, ev_ZERO]
    | cons b v =>
      simp only [List.zipWith_cons_cons, sumE, ev_add, ev_mul T hp, ih, List.length_cons,
        Nat.succ_min_succ, Finset.sum_range_succ']
      simp [evV, add_comm]

/-- A passed residual check gives the order condition `Σ bᵢ vᵢ = 1/g` in `K`. -/
theorem resOK_sound (T : Tower) {t y : K} (hp : IsPoint T t y) (b v : List E) (g n : ℕ)
    (hb : b.length = n) (hv : v.length = n) (hg : (g : K) ≠ 0) (h : resOK T b v g = true) :
    ∑ i ∈ range n, evV t y b i * evV t y v i = 1 / (g : K) := by
  unfold resOK at h
  have h1 := isZero_ev t y _ h
  rw [ev_add, ev_sumE_zipWith T hp, hb, hv, min_self] at h1
  have h2 : ev t y (pad8 [-(1 / (g : ℚ))], pad8 []) = -(1 / (g : K)) := by
    simp only [ev, pad8, evalQ_append_zeros, evalQ]; push_cast; ring
  rw [h2] at h1
  linear_combination h1

theorem evV_had (T : Tower) {t y : K} (hp : IsPoint T t y) (v w : List E) {i : ℕ}
    (hi : i < min v.length w.length) : evV t y (had T v w) i = evV t y v i * evV t y w i := by
  unfold evV had
  rw [ar_getD_zipWith (mul T) v w ZERO ZERO ZERO hi, ev_mul T hp]

theorem length_had (T : Tower) (v w : List E) : (had T v w).length = min v.length w.length := by
  simp [had]

theorem length_matvec (T : Tower) (A : List (List E)) (v : List E) :
    (matvec T A v).length = A.length := by
  simp [matvec]

theorem evV_replicate_ONE (t y : K) {n i : ℕ} (hi : i < n) :
    evV t y (List.replicate n ONE) i = 1 := by
  simp [evV, List.getD_eq_getElem?_getD, hi, ev_ONE]

end RK.Witness
