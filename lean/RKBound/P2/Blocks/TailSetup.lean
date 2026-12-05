import RKBound.P2.Left

/-!
# Phase II, part b: the tail setting (proof.tex §5.6, `eq:pair`, `eq:pairC`, `eq:deltazero`)

Blueprint: `notes/p2b_blocks_tails_blueprint.md` §4.1–4.2 (`TailData`, T0, TS1–TS5).
Interface fixes 13, 18: right combinations are part a's `IsRight a k v h` (`rcomb`/`rpoly`), the
defect vector is part a's `defect a s n b`, and the pairings are `H j = Lmom (n+j) h` (the eq:pair
bridge `Lmom n (polyJ^[j] h) = Lmom (n+j) h` is part a's `Lmom_polyJ_iter`, used inside
`tailData_of_cat`).

A tail is the stages `e, …, e+m-1` of an `s = e+m`-stage method; `v` vanishes below `e`.
`J` is proof.tex's `p-2-k'`. `TailData` records the finitely many pairings the tail lemmas use;
`lem:T4` needs `3 ≤ J`, `lem:T5` needs `4 ≤ J`.

Helper lemmas added by proof agents must carry the prefix `ts_`.
-/

open Finset BigOperators Polynomial

noncomputable section

namespace RK

variable {K : Type*} [Field K]

/-- The scalar tail interface: `hb` is eq:pair, `hC` is eq:pairC, `hd` is eq:deltazero applied
to `v` (`d` plays the role of `δ`). -/
structure TailData (a : Tab K) (b d v : Vec K) (n s J : ℕ) (H : ℕ → K) : Prop where
  hb : ∀ j, j ≤ J → dot s b ((mulA a)^[j] v) = H j
  hC : ∀ i j, i + j + 1 ≤ J →
    dot s b ((mulA a)^[j] (mulC a ((mulA a)^[i] v))) = H (i + j) - ((n : K) + j + 1) * H (i + j + 1)
  hd : ∀ w : Word, w.length + 1 ≤ J → dot s d (act a w v) = 0

/-- **T0** (`eq:pair`, `eq:pairC`, `eq:deltazero`): a right combination of length `≤ k` paired with
a point of `Cat_n(p,s)` gives tail data with `J = p-2-k` and `H j = Lmom (n+j) h`. -/
theorem tailData_of_cat [CharZero K] {n p s k : ℕ} {a : Tab K} {b v : Vec K} {h : K[X]}
    (hG : Cat n p s a b) (hR : IsRight a k v h) (hk : k + 2 ≤ p) :
    TailData a b (defect a s n b) v n s (p - 2 - k) (fun j => Lmom (n + j) h) := by
  sorry

/-- `act` by `A^t` is `(mulA a)^[t]`. -/
theorem act_wA_eq (a : Tab K) (t : ℕ) (v : Vec K) : act a (wA t) v = (mulA a)^[t] v := by
  rw [act_eq_actG, actG_wA]

/-- **TS2.** Pairing with a vector that vanishes below `k` over `k+1` stages. -/
theorem tail_dot_last (x y : Vec K) (k : ℕ) (hy : ∀ i < k, y i = 0) :
    dot (k + 1) x y = x k * y k := by
  unfold dot
  rw [Finset.sum_range_succ, Finset.sum_eq_zero (fun i hi => by
    rw [hy i (Finset.mem_range.1 hi), mul_zero]), zero_add]

/-- `dot N` sees only indices `< N`. -/
theorem tail_dot_congr {N : ℕ} {x y : Vec K} (u : Vec K) (h : ∀ i < N, x i = y i) :
    dot N u x = dot N u y := by
  unfold dot
  exact Finset.sum_congr rfl fun i hi => by rw [h i (Finset.mem_range.1 hi)]

/-- `mulA` at an index `< N` sees only indices `< N`. -/
theorem tail_iter_congr (a : Tab K) {N : ℕ} {x y : Vec K} (h : ∀ i < N, x i = y i) (t : ℕ) :
    ∀ i < N, (mulA a)^[t] x i = (mulA a)^[t] y i := by
  sorry

/-- **TS1/TS2.** A nonzero pairing with `A^{m-1} v` forces all leading entries
`ℓ_l = (A^l v)_{e+l}`, `l < m`, to be nonzero. -/
theorem tail_leads_ne (a : Tab K) {v x : Vec K} {e m : ℕ} (hv : ∀ i < e, v i = 0) (hm : 1 ≤ m)
    (h : dot (e + m) x ((mulA a)^[m - 1] v) ≠ 0) : ∀ l < m, (mulA a)^[l] v (e + l) ≠ 0 := by
  sorry

/-- **TS3** (triangular expansion): if the leads are nonzero and `x` vanishes below `e+k`, then on
stages `< e+m`, `x = ∑_{k ≤ l < m} κ_l A^l v` with `κ_k = x_{e+k} / ℓ_k`. -/
theorem tail_tri_expand (a : Tab K) {v x : Vec K} {e m k : ℕ} (hv : ∀ i < e, v i = 0)
    (hlead : ∀ l < m, (mulA a)^[l] v (e + l) ≠ 0) (hk : k < m) (hx : ∀ i < e + k, x i = 0) :
    ∃ κ : ℕ → K, (∀ i < e + m, x i = ∑ l ∈ Finset.Ico k m, κ l * (mulA a)^[l] v i) ∧
      κ k = x (e + k) / (mulA a)^[k] v (e + k) := by
  sorry

/-- **TS4.** Pairing `d` with `A^r x` for an expanded `x`: only the coefficient `κ_{m-1-r}`
survives (`hd` kills `l + r ≤ m-2`; `A^{l+r} v` vanishes below `e+m` for `l + r ≥ m`). -/
theorem tail_dexp {a : Tab K} {b d v : Vec K} {n e m J : ℕ} {H : ℕ → K}
    (hT : TailData a b d v n (e + m) J H) (hJ : m ≤ J + 1) (hv : ∀ i < e, v i = 0)
    {x : Vec K} {κ : ℕ → K} {k : ℕ}
    (hx : ∀ i < e + m, x i = ∑ l ∈ Finset.Ico k m, κ l * (mulA a)^[l] v i)
    {r : ℕ} (hr : r + k + 1 ≤ m) :
    dot (e + m) d ((mulA a)^[r] x) = κ (m - 1 - r) * dot (e + m) d ((mulA a)^[m - 1] v) := by
  sorry

/-- **TS5** (last edge): `b^T A y` over `k+2` stages for `y` vanishing below `k`. -/
theorem tail_dot_mulA_last (a : Tab K) (b y : Vec K) (k : ℕ) (hy : ∀ i < k, y i = 0) :
    dot (k + 2) b (mulA a y) = b (k + 1) * a (k + 1) k * y k := by
  sorry

/-- **TS5** (`b^T C y - c_s b^T y`) over `k+2` stages for `y` vanishing below `k`. -/
theorem tail_dot_mulC_last (a : Tab K) (b y : Vec K) (k : ℕ) (hy : ∀ i < k, y i = 0) :
    dot (k + 2) b (mulC a y) - nodes a (k + 1) * dot (k + 2) b y =
      b k * (nodes a k - nodes a (k + 1)) * y k := by
  sorry

/-- **TS5** (paths through a vanishing last edge): if `y` vanishes below `j0`, `t ≥ 1`, and
`a_{j0+t, j0+t-1} = 0`, then `A^t y` vanishes on the first `j0+t+1` stages. -/
theorem tail_iter_last_zero (a : Tab K) (x y : Vec K) {j0 t : ℕ} (hy : ∀ i < j0, y i = 0)
    (ht : 1 ≤ t) (ha : a (j0 + t) (j0 + t - 1) = 0) :
    dot (j0 + t + 1) x ((mulA a)^[t] y) = 0 := by
  sorry

end RK
