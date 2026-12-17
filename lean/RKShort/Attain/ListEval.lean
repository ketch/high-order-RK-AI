import Mathlib
import RKShort.Attain.Cert

/-!
# Evaluation of the list operations of the checker (part att, steps 2–3 helpers)

`att_evL ev L i = ψ (L.getD i 0)`; lengths and evaluations of `vadd`, `vmul`, `vscale`, `vaxpy`, `dot`, `matVec`,
`integAux`, `integ`, `shiftT`, `pmul`, `linAux`.
-/

namespace RKShort.Attain

variable {R : Type} {ar : Arith R} {K : Type*} [Field K]

/-- Entry `i` of a list, evaluated (`ψ 0` beyond the end). -/
def att_evL (ev : ar.Eval K) (L : List R) (i : ℕ) : K := ev.ψ (L.getD i ar.zero)

@[simp] theorem att_evL_nil (ev : ar.Eval K) (i : ℕ) : att_evL ev [] i = 0 := by
  simp [att_evL, ev.map_zero]

@[simp] theorem att_evL_cons_zero (ev : ar.Eval K) (x : R) (xs : List R) :
    att_evL ev (x :: xs) 0 = ev.ψ x := by simp [att_evL]

@[simp] theorem att_evL_cons_succ (ev : ar.Eval K) (x : R) (xs : List R) (i : ℕ) :
    att_evL ev (x :: xs) (i + 1) = att_evL ev xs i := by simp [att_evL]

theorem att_evL_of_le (ev : ar.Eval K) : ∀ (L : List R) (i : ℕ), L.length ≤ i → att_evL ev L i = 0
  | [], i, _ => att_evL_nil ev i
  | _ :: _, 0, h => by simp at h
  | _ :: xs, i + 1, h => by
    rw [att_evL_cons_succ]; exact att_evL_of_le ev xs i (by simp at h; omega)

/-! ## Lengths -/

theorem att_vadd_length : ∀ (u v : List R), (vadd ar u v).length = min u.length v.length
  | [], _ => by simp [vadd]
  | _ :: _, [] => by simp [vadd]
  | _ :: xs, _ :: ys => by simp [vadd, att_vadd_length xs ys]

theorem att_vmul_length : ∀ (u v : List R), (vmul ar u v).length = min u.length v.length
  | [], _ => by simp [vmul]
  | _ :: _, [] => by simp [vmul]
  | _ :: xs, _ :: ys => by simp [vmul, att_vmul_length xs ys]

theorem att_vaxpy_length (c : R) : ∀ (u v : List R), (vaxpy ar c u v).length = min u.length v.length
  | [], _ => by simp [vaxpy]
  | _ :: _, [] => by simp [vaxpy]
  | _ :: xs, _ :: ys => by simp [vaxpy, att_vaxpy_length c xs ys]

theorem att_vscale_length (c : R) : ∀ (v : List R), (vscale ar c v).length = v.length
  | [] => by simp [vscale]
  | _ :: xs => by simp [vscale, att_vscale_length c xs]

theorem att_matVec_length (v : List R) : ∀ (A : List (List R)), (matVec ar A v).length = A.length
  | [] => by simp [matVec]
  | _ :: rows => by simp [matVec, att_matVec_length v rows]

theorem att_integAux_cc (k : ℕ) (x y : R) (rest : List R) :
    integAux ar k (x :: y :: rest) = ar.smul (mkRat 1 (k + 1)) x :: integAux ar (k + 1) (y :: rest) := rfl

theorem att_integAux_one (k : ℕ) (x : R) : integAux ar k [x] = [] := rfl

theorem att_integAux_nil (k : ℕ) : integAux ar k [] = [] := rfl

theorem att_integAux_length : ∀ (k : ℕ) (f : List R), (integAux ar k f).length = f.length - 1
  | _, [] => by simp [att_integAux_nil]
  | _, [_] => by simp [att_integAux_one]
  | k, _ :: y :: rest => by
    rw [att_integAux_cc, List.length_cons, att_integAux_length (k + 1) (y :: rest)]
    simp

theorem att_integ_length (f : List R) (hf : 1 ≤ f.length) : (integ ar f).length = f.length := by
  simp only [integ, List.length_cons, att_integAux_length]; omega

theorem att_shiftT_length (v : List R) : (shiftT ar v).length = v.length := by
  simp [shiftT]

theorem att_pmul_length (h : List R) : ∀ (f : List R), (pmul ar f h).length = h.length
  | [] => by simp [pmul]
  | _ :: f => by
    simp only [pmul, att_vadd_length, att_vscale_length, att_shiftT_length, att_pmul_length h f]
    simp

/-! ## Evaluations -/

theorem att_evL_vadd (ev : ar.Eval K) : ∀ (u v : List R), u.length = v.length → ∀ i,
    att_evL ev (vadd ar u v) i = att_evL ev u i + att_evL ev v i
  | [], [], _, i => by simp [vadd]
  | [], _ :: _, h, _ => by simp at h
  | _ :: _, [], h, _ => by simp at h
  | x :: xs, y :: ys, _, 0 => by simp [vadd, ev.map_add]
  | x :: xs, y :: ys, h, i + 1 => by
    simp only [vadd, att_evL_cons_succ]
    exact att_evL_vadd ev xs ys (by simpa using h) i

theorem att_evL_vmul (ev : ar.Eval K) : ∀ (u v : List R), u.length = v.length → ∀ i,
    att_evL ev (vmul ar u v) i = att_evL ev u i * att_evL ev v i
  | [], [], _, i => by simp [vmul]
  | [], _ :: _, h, _ => by simp at h
  | _ :: _, [], h, _ => by simp at h
  | x :: xs, y :: ys, _, 0 => by simp [vmul, ev.map_mul]
  | x :: xs, y :: ys, h, i + 1 => by
    simp only [vmul, att_evL_cons_succ]
    exact att_evL_vmul ev xs ys (by simpa using h) i

theorem att_evL_vaxpy (ev : ar.Eval K) (c : R) : ∀ (u v : List R), u.length = v.length → ∀ i,
    att_evL ev (vaxpy ar c u v) i = att_evL ev u i - ev.ψ c * att_evL ev v i
  | [], [], _, i => by simp [vaxpy]
  | [], _ :: _, h, _ => by simp at h
  | _ :: _, [], h, _ => by simp at h
  | x :: xs, y :: ys, _, 0 => by simp [vaxpy, ev.map_sub, ev.map_mul]
  | x :: xs, y :: ys, h, i + 1 => by
    simp only [vaxpy, att_evL_cons_succ]
    exact att_evL_vaxpy ev c xs ys (by simpa using h) i

theorem att_evL_vscale (ev : ar.Eval K) (c : R) : ∀ (v : List R) (i : ℕ),
    att_evL ev (vscale ar c v) i = ev.ψ c * att_evL ev v i
  | [], i => by simp [vscale]
  | x :: xs, 0 => by simp [vscale, ev.map_mul]
  | x :: xs, i + 1 => by
    simp only [vscale, att_evL_cons_succ]
    exact att_evL_vscale ev c xs i

theorem att_psi_dot (ev : ar.Eval K) : ∀ (u v : List R), u.length = v.length →
    ev.ψ (dot ar u v) = ∑ i ∈ Finset.range u.length, att_evL ev u i * att_evL ev v i
  | [], [], _ => by simp [dot, ev.map_zero]
  | [], _ :: _, h => by simp at h
  | _ :: _, [], h => by simp at h
  | x :: xs, y :: ys, h => by
    simp only [dot, ev.map_add, ev.map_mul, List.length_cons, Finset.sum_range_succ', att_evL_cons_succ,
      att_evL_cons_zero]
    rw [att_psi_dot ev xs ys (by simpa using h)]
    ring

theorem att_evL_matVec (ev : ar.Eval K) (v : List R) {n : ℕ} (hv : v.length = n) :
    ∀ (A : List (List R)), (∀ r ∈ A, r.length = n) → ∀ i,
      att_evL ev (matVec ar A v) i =
        if i < A.length then ∑ j ∈ Finset.range n, att_evL ev (A.getD i []) j * att_evL ev v j else 0
  | [], _, i => by simp [matVec]
  | row :: rows, hA, 0 => by
    have hr : row.length = n := hA row (by simp)
    simp only [matVec, att_evL_cons_zero, List.length_cons, Nat.zero_lt_succ, ↓reduceIte, List.getD_cons_zero]
    rw [att_psi_dot ev row v (by rw [hr, hv]), hr]
  | row :: rows, hA, i + 1 => by
    simp only [matVec, att_evL_cons_succ, List.length_cons, List.getD_cons_succ, Nat.add_lt_add_iff_right]
    exact att_evL_matVec ev v hv rows (fun r hr => hA r (by simp [hr])) i

theorem att_cast_mkRat [CharZero K] (k : ℕ) : ((mkRat 1 (k + 1) : ℚ) : K) = 1 / ((k : K) + 1) := by
  rw [Rat.mkRat_eq_div]; push_cast; ring

theorem att_evL_integAux [CharZero K] (ev : ar.Eval K) : ∀ (k : ℕ) (f : List R) (i : ℕ),
    att_evL ev (integAux ar k f) i =
      if i + 1 < f.length then att_evL ev f i / ((k : K) + i + 1) else 0
  | _, [], i => by simp [integAux]
  | _, [_], i => by simp [integAux]
  | k, x :: y :: rest, 0 => by
    simp only [integAux, att_evL_cons_zero, ev.map_smul, att_cast_mkRat, List.length_cons]
    simp only [show 0 + 1 < rest.length + 1 + 1 by omega, ↓reduceIte]
    push_cast; ring
  | k, x :: y :: rest, i + 1 => by
    rw [att_integAux_cc, att_evL_cons_succ, att_evL_integAux ev (k + 1) (y :: rest) i]
    simp only [List.length_cons, att_evL_cons_succ]
    by_cases hi : i + 1 < rest.length + 1
    · rw [ite_eq_left hi, ite_eq_left (by omega)]; push_cast; ring_nf
    · rw [ite_eq_right hi, ite_eq_right (by omega)]

theorem att_evL_integ [CharZero K] (ev : ar.Eval K) (f : List R) (i : ℕ) :
    att_evL ev (integ ar f) i = if i = 0 then 0 else if i < f.length then att_evL ev f (i - 1) / (i : K) else 0 := by
  cases i with
  | zero => simp [integ, ev.map_zero]
  | succ i =>
    simp only [integ, att_evL_cons_succ, att_evL_integAux, Nat.add_one_ne_zero, ↓reduceIte,
      Nat.add_sub_cancel]
    push_cast; ring_nf

theorem att_evL_dropLast (ev : ar.Eval K) : ∀ (L : List R) (i : ℕ),
    att_evL ev L.dropLast i = if i + 1 < L.length then att_evL ev L i else 0
  | [], i => by simp
  | [_], i => by simp
  | x :: y :: rest, 0 => by simp
  | x :: y :: rest, i + 1 => by
    rw [List.dropLast_cons_cons, att_evL_cons_succ, att_evL_dropLast ev (y :: rest) i, att_evL_cons_succ]
    simp only [List.length_cons]
    by_cases hi : i + 1 < rest.length + 1
    · rw [ite_eq_left hi, ite_eq_left (by omega)]
    · rw [ite_eq_right hi, ite_eq_right (by omega)]

theorem att_evL_shiftT (ev : ar.Eval K) (v : List R) (i : ℕ) :
    att_evL ev (shiftT ar v) i = if i = 0 then 0 else if i < v.length then att_evL ev v (i - 1) else 0 := by
  rw [shiftT, att_evL_dropLast]
  cases i with
  | zero => simp [ev.map_zero]
  | succ i => simp

theorem att_evL_replicate_zero (ev : ar.Eval K) : ∀ (n i : ℕ), att_evL ev (List.replicate n ar.zero) i = 0
  | 0, i => by simp
  | _ + 1, 0 => by simp [List.replicate_succ, ev.map_zero]
  | n + 1, i + 1 => by
    rw [List.replicate_succ, att_evL_cons_succ]; exact att_evL_replicate_zero ev n i

theorem att_evL_pmul (ev : ar.Eval K) (h : List R) : ∀ (f : List R) (k : ℕ),
    att_evL ev (pmul ar f h) k =
      if k < h.length then ∑ i ∈ Finset.range (k + 1), att_evL ev f i * att_evL ev h (k - i) else 0
  | [], k => by simp [pmul, att_evL_replicate_zero]
  | a :: f, k => by
    simp only [pmul]
    rw [att_evL_vadd ev _ _ (by rw [att_vscale_length, att_shiftT_length, att_pmul_length]),
      att_evL_vscale, att_evL_shiftT, att_pmul_length]
    by_cases hk : k < h.length
    · rw [ite_eq_left hk]
      cases k with
      | zero =>
        simp only [↓reduceIte, add_zero, hk, zero_add, Finset.sum_range_one, att_evL_cons_zero, Nat.sub_zero]
      | succ j =>
        rw [ite_eq_right (Nat.add_one_ne_zero j), ite_eq_left hk, Nat.add_sub_cancel,
          att_evL_pmul ev h f j, ite_eq_left (by omega), Finset.sum_range_succ' _ (j + 1)]
        simp only [att_evL_cons_succ, att_evL_cons_zero, Nat.add_sub_add_right, Nat.sub_zero]
        ring
    · rw [ite_eq_right hk, att_evL_of_le ev h k (by omega), mul_zero, zero_add]
      split_ifs <;> rfl

theorem att_psi_linAux [CharZero K] (ev : ar.Eval K) : ∀ (k : ℕ) (f : List R),
    ev.ψ (linAux ar k f) = ∑ i ∈ Finset.range f.length, att_evL ev f i / ((k : K) + i + 1)
  | _, [] => by simp [linAux, ev.map_zero]
  | k, x :: xs => by
    simp only [linAux, ev.map_add, ev.map_smul, att_cast_mkRat, List.length_cons, Finset.sum_range_succ',
      att_evL_cons_succ, att_evL_cons_zero]
    rw [att_psi_linAux ev (k + 1) xs]
    push_cast
    have : ∀ i : ℕ, ((k : K) + 1 + i + 1) = (k : K) + (i + 1 : ℕ) + 1 := fun i => by push_cast; ring
    simp only [this]
    push_cast; ring

end RKShort.Attain
