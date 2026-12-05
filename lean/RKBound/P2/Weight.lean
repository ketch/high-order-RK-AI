import RKBound.P2.Irred

/-!
# Phase II, part a: the weight spaces `W_q(A_{1:r})` (proof.tex §5.3, `lem:W`, `cor:Wdim`)

Blueprint: `p2a_tools_blueprint.md` nodes 62–66; names fixed by interface fixes 1, 18:
* `momV a r u k = u^T C^k 1 = ∑_{i<r} u_i c_i^k` (p2b's `mom`; renamed because `RK.B85.mom` exists);
  for `k ≥ 1` this is proof.tex's `m_k(u) = u^T C^{k-1} c`;
* `Wt a r q u := IsG (momV a r u) q r a u` (p2b's `Wt`: `u ∈ W_q(A_{1:r})`);
* `InW a r q u` is p2a's form of the same condition, `Wt_iff`;
* `PW a r q = P W_q(A_{1:r}) ⊆ K^{r-1}`.

`lemW` (p2b's I4) and `Wdim_inj` (p2b's I3 for `q = r`, `Wdim_inj_self`; it covers `r = 2`, which
settles p2b's E1) need no lower bounds on `r`, `q` (the conclusions are vacuous for `r ≤ 1`).
-/

open Finset BigOperators

noncomputable section

namespace RK

variable {K : Type*} [Field K]

/-- `momV a r u k = ∑_{i<r} u_i c_i^k` (p2b's `mom a r u k`). -/
def momV (a : Tab K) (r : ℕ) (u : Vec K) (k : ℕ) : K := dot r u (fun i => nodes a i ^ k)

/-- `u ∈ W_q(A_{1:r})`: `(A_{1:r}, u)` is a point of `G(ω; q, r)` with `ω`'s moments those of `u`. -/
def Wt (a : Tab K) (r q : ℕ) (u : Vec K) : Prop := IsG (momV a r u) q r a u

/-- p2a's form of `Wt` (proof.tex: `u^T w c = λ_w m_{|w|+1}(u)`, `m_k(u) = u^T C^{k-1} c`). -/
def InW (a : Tab K) (r q : ℕ) (u : Vec K) : Prop :=
  ∀ w : Word, w.length + 2 ≤ q → dot r u (wvec a w) = lam w * dot r u (wvec a (wC w.length))

/-- `P W_q(A_{1:r})`. -/
def PW (a : Tab K) (r q : ℕ) : Submodule K (Fin (r - 1) → K) :=
  Submodule.span K (projP r '' {u | Wt a r q u})

theorem wvec_wC (a : Tab K) (j i : ℕ) : wvec a (wC j) i = nodes a i ^ (j + 1) := by
  sorry

theorem Wt_iff (a : Tab K) (r q : ℕ) (u : Vec K) : Wt a r q u ↔ InW a r q u := by
  have e : ∀ j, dot r u (wvec a (wC j)) = momV a r u (j + 1) := fun j => by
    unfold momV; congr 1; funext i; exact wvec_wC a j i
  simp only [Wt, IsG, InW, e]

/-- p2b's I0: a point of `G(ω; p, r)` lies in `W_p(A_{1:r})`, with moments those of `ω`. -/
theorem IsG.wt {m : ℕ → K} {p r : ℕ} {a : Tab K} {b : Vec K} (hG : IsG m p r a b) : Wt a r p b := by
  sorry

theorem IsG.momV_eq {m : ℕ → K} {p r : ℕ} {a : Tab K} {b : Vec K} (hG : IsG m p r a b) {k : ℕ}
    (hk1 : 1 ≤ k) (hk : k + 1 ≤ p) : momV a r b k = m k := by
  sorry

theorem Wt.mono {a : Tab K} {r q q' : ℕ} {u : Vec K} (h : Wt a r q u) (hq : q' ≤ q) : Wt a r q' u :=
  IsG.mono h hq

theorem Wt.add {a : Tab K} {r q : ℕ} {u u' : Vec K} (h : Wt a r q u) (h' : Wt a r q u') :
    Wt a r q (u + u') := by
  sorry

theorem Wt.smul {a : Tab K} {r q : ℕ} {u : Vec K} (h : Wt a r q u) (c : K) : Wt a r q (c • u) := by
  sorry

theorem Wt.sub {a : Tab K} {r q : ℕ} {u u' : Vec K} (h : Wt a r q u) (h' : Wt a r q u') :
    Wt a r q (u - u') := by
  sorry

/-- Truncation of a weight vector that vanishes on stages `r'+1..r`. -/
theorem Wt.trunc {a : Tab K} {r r' q : ℕ} {u : Vec K} (h : Wt a r q u) (hr : r' ≤ r)
    (hu : ∀ i, r' ≤ i → i < r → u i = 0) : Wt a r' q u := by
  sorry

/-- `A^T u ∈ W_q` for `u ∈ W_{q+1}` (node 63, on the same `r` stages). -/
theorem Wt.peelB {a : Tab K} {r q : ℕ} {u : Vec K} (h : Wt a r (q + 1) u) : Wt a r q (RK.peelB a r u) := by
  sorry

/-- `C u ∈ W_q` for `u ∈ W_{q+1}` (node 63). -/
theorem Wt.mulC {a : Tab K} {r q : ℕ} {u : Vec K} (h : Wt a r (q + 1) u) :
    Wt a r q (mulCv (nodes a) u) := by
  sorry

/-- lem:W (p2b's I4): on an irreducible `r`-stage block, `W_q` with `q ≥ r+1` has `P W_q = 0`. -/
theorem lemW {a : Tab K} {r q : ℕ} (h : Irred a r) (hq : r + 1 ≤ q) {u : Vec K} (hu : Wt a r q u) :
    ∀ i, 1 ≤ i → i < r → u i = 0 := by
  sorry

/-- cor:Wdim, injectivity form: an element of `W_q(A_{1:r})` that vanishes on stages `q..r` has
`P u = 0`. -/
theorem Wdim_inj {a : Tab K} {r q : ℕ} (h : Irred a r) (hq : q ≤ r) {u : Vec K} (hu : Wt a r q u)
    (hz : ∀ i, q - 1 ≤ i → i < r → u i = 0) : ∀ i, 1 ≤ i → i < r → u i = 0 := by
  sorry

/-- cor:Wdim at `q = r` (p2b's I3, prop:cut(a); includes `r = 2`). -/
theorem Wdim_inj_self {a : Tab K} {r : ℕ} (h : Irred a r) {u : Vec K} (hu : Wt a r r u)
    (hz : u (r - 1) = 0) : ∀ i, 1 ≤ i → i < r → u i = 0 :=
  Wdim_inj h le_rfl hu fun i h1 h2 => by
    have : i = r - 1 := by omega
    subst this; exact hz

/-- cor:Wdim: `dim P W_q(A_{1:r}) ≤ r - q + 1`. -/
theorem Wdim {a : Tab K} {r q : ℕ} (h : Irred a r) (hq : q ≤ r) :
    Module.finrank K (PW a r q) ≤ r - q + 1 := by
  sorry

end RK

end
