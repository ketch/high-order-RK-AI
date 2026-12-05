import RKBound.P2.Right
import RKBound.P2.Reductions

/-!
# Phase II, part a: left combinations and eq:leftid (proof.tex §5.2)

Blueprint: `p2a_tools_blueprint.md` D7, nodes 25, 48–52; interface fixes 1, 13 (names `lvec`, `lmom`,
`IsLeft`; the eq:pair bridge).
* `lvec a s b x k = ∑_{|w| ≤ k} x_w · (w^T b)` (proof.tex `u_x`; `lactG a (nodes a) s w b = w^T b`,
  `Z₁^T` applied first);
* `lmom m x k = ∑_{|w| ≤ k} x_w · w^* m` (proof.tex `r_x`);
* `IsLeft a s b m k u r`: `u` is a left combination of length `≤ k` of `b` with weight `r`.

eq:leftid: `u_x^T (v c) = ∫ r_x (v·t)` for `|v| + k ≤ p - 2` (`leftid`); its general bilinear form
`leftid_right`; `pair_right` (`u^T v = ∫ ω h` for any point `(A, u)` of `G(ω; o, s)` and any right
combination; p2d's A0k is `pair_right_momR`); the eq:pair bridge for the tails (interface fix 13):
`cat_pair_right`, `cat_pair_iter` (`b^T A^j v = L_{n+j}(h)`).
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RK

variable {K : Type*} [Field K]

/-- `u_x = ∑_{|w| ≤ k} x_w (w^T b)`. -/
def lvec (a : Tab K) (s : ℕ) (b : Vec K) (x : Word → K) (k : ℕ) : Vec K :=
  ∑ w ∈ wordsLe k, x w • lactG a (nodes a) s w b

/-- `r_x = ∑_{|w| ≤ k} x_w (w^* m)`. -/
def lmom (m : ℕ → K) (x : Word → K) (k : ℕ) : ℕ → K := ∑ w ∈ wordsLe k, x w • adjW w m

/-- `u` is a left combination of length `≤ k` of `b` (over `s` stages) with weight `r`. -/
def IsLeft (a : Tab K) (s : ℕ) (b : Vec K) (m : ℕ → K) (k : ℕ) (u : Vec K) (r : ℕ → K) : Prop :=
  ∃ x : Word → K, u = lvec a s b x k ∧ r = lmom m x k

/-! ## Closure -/

theorem isLeft_self (a : Tab K) (s : ℕ) (b : Vec K) (m : ℕ → K) : IsLeft a s b m 0 b m :=
  ⟨fun w => if w = [] then 1 else 0, by simp [lvec, wordsLe, lactG], by simp [lmom, wordsLe, adjW]⟩

theorem IsLeft.add {a : Tab K} {s : ℕ} {b : Vec K} {m : ℕ → K} {k : ℕ} {u u' : Vec K} {r r' : ℕ → K}
    (hL : IsLeft a s b m k u r) (hL' : IsLeft a s b m k u' r') : IsLeft a s b m k (u + u') (r + r') := by
  obtain ⟨x, rfl, rfl⟩ := hL
  obtain ⟨x', rfl, rfl⟩ := hL'
  exact ⟨x + x', by simp [lvec, add_smul, Finset.sum_add_distrib],
    by simp [lmom, add_smul, Finset.sum_add_distrib]⟩

theorem IsLeft.smul {a : Tab K} {s : ℕ} {b : Vec K} {m : ℕ → K} {k : ℕ} {u : Vec K} {r : ℕ → K}
    (hL : IsLeft a s b m k u r) (c : K) : IsLeft a s b m k (c • u) (c • r) := by
  obtain ⟨x, rfl, rfl⟩ := hL
  exact ⟨c • x, by simp [lvec, Finset.smul_sum, smul_smul], by simp [lmom, Finset.smul_sum, smul_smul]⟩

theorem IsLeft.mono {a : Tab K} {s : ℕ} {b : Vec K} {m : ℕ → K} {k k' : ℕ} {u : Vec K} {r : ℕ → K}
    (hL : IsLeft a s b m k u r) (hk : k ≤ k') : IsLeft a s b m k' u r := by
  sorry

/-- `A^T u` has left length `≤ k+1` and weight `J^* r`. -/
theorem IsLeft.peel {a : Tab K} {s : ℕ} {b : Vec K} {m : ℕ → K} {k : ℕ} {u : Vec K} {r : ℕ → K}
    (hL : IsLeft a s b m k u r) : IsLeft a s b m (k + 1) (peelB a s u) (adjA r) := by
  sorry

/-- `C u` has left length `≤ k+1` and weight `t r`. -/
theorem IsLeft.mulC {a : Tab K} {s : ℕ} {b : Vec K} {m : ℕ → K} {k : ℕ} {u : Vec K} {r : ℕ → K}
    (hL : IsLeft a s b m k u r) : IsLeft a s b m (k + 1) (mulCv (nodes a) u) (adjC r) := by
  sorry

/-- `w^T u` has left length `≤ k + |w|` and weight `w^* r`. -/
theorem isLeft_lactG {a : Tab K} {s : ℕ} {b : Vec K} {m : ℕ → K} (w : Word) :
    ∀ {k : ℕ} {u : Vec K} {r : ℕ → K}, IsLeft a s b m k u r →
      IsLeft a s b m (k + w.length) (lactG a (nodes a) s w u) (adjW w r) := by
  induction w with
  | nil => intro k u r hL; simpa [lactG, adjW] using hL
  | cons Z w ih =>
    intro k u r hL
    have e : k + (Z :: w).length = k + 1 + w.length := by simp; omega
    rw [e]
    cases Z
    · exact ih hL.peel
    · exact ih hL.mulC

/-! ## eq:leftid -/

/-- eq:leftid: `u_x^T (v c) = ∫ r_x (v·t)` when `|v| + k ≤ p - 2`. -/
theorem leftid {m : ℕ → K} {p s : ℕ} {a : Tab K} {b : Vec K} (hG : IsG m p s a b) (x : Word → K)
    (k : ℕ) (v : Word) (hv : v.length + k + 2 ≤ p) :
    dot s (lvec a s b x k) (wvec a v) = pair (lmom m x k) (wpoly v X) := by
  sorry

/-- eq:leftid as a statement about points: `(A, u_x)` is a point of `G(r_x; p-k, s)` (node 49). -/
theorem leftid_isG {m : ℕ → K} {p s : ℕ} {a : Tab K} {b : Vec K} (hG : IsG m p s a b) (x : Word → K)
    (k : ℕ) : IsG (lmom m x k) (p - k) s a (lvec a s b x k) := by
  rw [isG_iff_pair]
  intro v hv
  exact leftid hG x k v (by omega)

theorem IsLeft.isG {m : ℕ → K} {p s k : ℕ} {a : Tab K} {b u : Vec K} {r : ℕ → K} (hG : IsG m p s a b)
    (hL : IsLeft a s b m k u r) : IsG r (p - k) s a u := by
  obtain ⟨x, rfl, rfl⟩ := hL
  exact leftid_isG hG x k

/-- Pairing a point of `G(ω; o, s)` with a right combination: `u^T v = ∫ ω h`. -/
theorem pair_right {m : ℕ → K} {o s k : ℕ} {a : Tab K} {u v : Vec K} {h : K[X]} (hG : IsG m o s a u)
    (hR : IsRight a k v h) (hk : k + 2 ≤ o) : dot s u v = pair m h := by
  sorry

/-- p2d's A0k: for a polynomial weight, `u^T v = L_n(q h)`. -/
theorem pair_right_momR {n o s k : ℕ} {q : K[X]} {a : Tab K} {u v : Vec K} {h : K[X]}
    (hG : IsG (momR n q) o s a u) (hR : IsRight a k v h) (hk : k + 2 ≤ o) :
    dot s u v = Lmom n (q * h) := by
  rw [pair_right hG hR hk, pair_momR]

/-- eq:leftid, general bilinear form (node 50): `u^T v = ∫ r h`. -/
theorem leftid_right {m : ℕ → K} {p s k k' : ℕ} {a : Tab K} {b u v : Vec K} {r : ℕ → K} {h : K[X]}
    (hG : IsG m p s a b) (hL : IsLeft a s b m k u r) (hR : IsRight a k' v h) (hk : k + k' + 2 ≤ p) :
    dot s u v = pair r h :=
  pair_right (hL.isG hG) hR (by omega)

/-- eq:pair: `b^T v = L_n(h)` at a point of `Cat_n(p,s)`. -/
theorem cat_pair_right {n p s k : ℕ} {a : Tab K} {b v : Vec K} {h : K[X]} (hG : Cat n p s a b)
    (hR : IsRight a k v h) (hk : k + 2 ≤ p) : dot s b v = Lmom n h :=
  pair_right hG hR hk

/-- eq:pair with `A^j` (the tail bridge, interface fix 13): `b^T A^j v = L_n(J^j h) = L_{n+j}(h)`. -/
theorem cat_pair_iter [CharZero K] {n p s k : ℕ} {a : Tab K} {b v : Vec K} {h : K[X]}
    (hG : Cat n p s a b) (hR : IsRight a k v h) (j : ℕ) (hk : j + k + 2 ≤ p) :
    dot s b ((mulA a)^[j] v) = Lmom (n + j) h := by
  rw [cat_pair_right hG (hR.mulA_iter j) (by omega), Lmom_polyJ_iter]

/-! ## The defect as a left combination (node 25) -/

/-- `δ = u_x` for `x_δ = e_A - e_∅/(n+1) + e_C/(n+1)`, with weight `r_x = 0`. -/
theorem defect_isLeft [CharZero K] (a : Tab K) (s n : ℕ) (b : Vec K) :
    IsLeft a s b (catMom n) 1 (defect a s n b) 0 := by
  sorry

/-- `w^T δ` is a left combination of length `≤ |w| + 1` with weight 0 (node 59). -/
theorem isLeft_lactG_defect [CharZero K] (a : Tab K) (s n : ℕ) (b : Vec K) (w : Word) :
    IsLeft a s b (catMom n) (w.length + 1) (lactG a (nodes a) s w (defect a s n b)) 0 := by
  have := isLeft_lactG w (defect_isLeft a s n b)
  rwa [adjW_zero, add_comm] at this

end RK

end
