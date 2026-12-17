import RKBound.Matrix
import RKBound.P2.Calc
import RKShort.Poly

/-!
# RKGen: the tree calculus for `realization/nonlinear/PROOF.md` (part bpN)

Blueprint: `lean/notes/gen/nonlinear_blueprint.md`, Section 1.

PROOF.md works with formal power series in `h` (solutions of `y' = h f(y)` for all `f`). Every
statement it makes about such series is a statement about their B-series coefficients, one per
rooted tree, and this file is that coefficient calculus. No analysis and no elementary
differentials are used.

* A *series* is a function `RTree → R` (planar trees, as in `RK.RTree`; no symmetry factors and
  no quotient by reordering of children are needed, since every operation below is defined on
  planar trees). The `y₀`-term is not part of a series: `U` stands for `U - y₀`.
  `R = K` for numbers, `R = K[X]` where PROOF.md has functions of `t` (written `τ` here).
* "`U = V mod h^(m+1)`" is `EqUpTo m U V` (agreement on trees with at most `m` vertices);
  "`U = O(h^v)`" (valuation `≥ v`) is `VanBelow v U`.
* `h f(y₀ + V)` is `hf V`: `(node [t₁,…,tₖ]) ↦ ∏ V(tᵢ)`.
* `h f'(Y) Z` is `hfLin Y Z`: `(node [t₁,…,tₖ]) ↦ ∑ᵢ Z(tᵢ) ∏_{k ≠ i} Y(tₖ)`.
* The exact solution is `ysol`: `t ↦ τ^|t| / γ(t)`.
* For a tableau `a`, `kser a s` is `k_s` (the elementary weights `RK.RTree.ew`), `user a s` is
  `U_s - y₀ = ∑ a_sj k_j`, and `serr a s` is the stage error `e_s = U_s - y(c_s)`.
* A dense output `Y = y₀ + ∑ bᵢ(τ) kᵢ` is `Yser a s bp`; `IsDense a s bp n` is "dense order `n`"
  (PROOF.md step 4, line 64).
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RKGen

open RK (RTree Tab Vec Word Letter)

/-! ## Series operations -/

section Ops

variable {R : Type*}

/-- `h f(y₀ + V)`: `(node [t₁,…,tₖ]) ↦ ∏ᵢ V(tᵢ)` (the empty product is `1`). -/
def hf [CommMonoid R] (V : RTree → R) : RTree → R
  | .node ts => (ts.map V).prod

/-- Leibniz sum over a list of children: `∑ᵢ Z(tᵢ) ∏_{k ≠ i} Y(tₖ)`. -/
def linL [CommRing R] (Y Z : RTree → R) : List RTree → R
  | [] => 0
  | t :: ts => Z t * (ts.map Y).prod + Y t * linL Y Z ts

/-- `h f'(Y) Z`: `(node [t₁,…,tₖ]) ↦ ∑ᵢ Z(tᵢ) ∏_{k ≠ i} Y(tₖ)`. -/
def hfLin [CommRing R] (Y Z : RTree → R) : RTree → R
  | .node ts => linL Y Z ts

/-- `U = V mod h^(m+1)`: `U` and `V` agree on all trees with at most `m` vertices. -/
def EqUpTo (m : ℕ) (U V : RTree → R) : Prop := ∀ t : RTree, t.order ≤ m → U t = V t

/-- `U = O(h^v)`: `U` vanishes on all trees with fewer than `v` vertices. -/
def VanBelow [Zero R] (v : ℕ) (U : RTree → R) : Prop := ∀ t : RTree, t.order < v → U t = 0

end Ops

variable {K : Type*} [Field K]

/-! ## Polynomial series -/

/-- The exact solution (minus `y₀`): `y(τ)(t) = τ^|t| / γ(t)`. -/
def ysol : RTree → K[X] := fun t => C ((t.gamma : K)⁻¹) * X ^ t.order

/-- Pointwise evaluation `P(x)` of a polynomial series. -/
def evalSer (x : K) (P : RTree → K[X]) : RTree → K := fun t => (P t).eval x

/-- A functional applied coefficientwise, `ν(P)`. -/
def napp (ν : K[X] →ₗ[K] K) (P : RTree → K[X]) : RTree → K := fun t => ν (P t)

/-- `d/dτ` coefficientwise. -/
def dSer (P : RTree → K[X]) : RTree → K[X] := fun t => derivative (P t)

/-- `J` (integration from `0`) coefficientwise. -/
def jSer (P : RTree → K[X]) : RTree → K[X] := fun t => RK.polyJ (P t)

/-! ## Stage quantities of a tableau -/

/-- `k_s = h f(U_s)`: the stage elementary weights. -/
def kser (a : Tab K) (s : ℕ) : RTree → K := fun t => RK.RTree.ew a t s

/-- `U_s - y₀ = ∑_{j<s} a_sj k_j`. -/
def user (a : Tab K) (s : ℕ) : RTree → K := fun t => RK.mulA a (RK.RTree.ew a t) s

/-- The stage error `e_s = U_s - y(c_s)`, with `c = A 1`. -/
def serr (a : Tab K) (s : ℕ) : RTree → K :=
  fun t => user a s t - (ysol t).eval (RK.nodes a s)

/-- `y₁ - y₀ = ∑_{i<s} bᵢ kᵢ`. -/
def yone (a : Tab K) (b : Vec K) (s : ℕ) : RTree → K := fun t => RK.dot s b (RK.RTree.ew a t)

/-! ## Dense output (PROOF.md step 4, line 64) -/

/-- `Y(τ) - y₀ = ∑_{i<s} bᵢ(τ) kᵢ`. -/
def Yser (a : Tab K) (s : ℕ) (bp : ℕ → K[X]) : RTree → K[X] :=
  fun t => ∑ i ∈ range s, bp i * C (RK.RTree.ew a t i)

/-- Dense order `n` (PROOF.md line 64): the `bᵢ` have degree `≤ n`, vanish at `0`, and
`Y = y mod h^(n+1)`. -/
structure IsDense (a : Tab K) (s : ℕ) (bp : ℕ → K[X]) (n : ℕ) : Prop where
  deg : ∀ i, (bp i).natDegree ≤ n
  zero : ∀ i, (bp i).eval 0 = 0
  order : EqUpTo n (Yser a s bp) ysol

/-- The defect `F = h f(Y) - Y'` of a polynomial series `Y` (PROOF.md line 72). -/
def defect (Y : RTree → K[X]) : RTree → K[X] := fun t => hf Y t - derivative (Y t)

/-! ## Basic API -/

theorem hf_node {R : Type*} [CommMonoid R] (V : RTree → R) (ts : List RTree) :
    hf V (.node ts) = (ts.map V).prod := rfl

theorem hfLin_node {R : Type*} [CommRing R] (Y Z : RTree → R) (ts : List RTree) :
    hfLin Y Z (.node ts) = linL Y Z ts := rfl

/-- `k_s = h f(U_s)`, i.e. `k_s(node ts) = ∏ U_s(tᵢ)`. -/
theorem kser_eq_hf (a : Tab K) (s : ℕ) : kser a s = hf (user a s) := by
  funext t
  cases t with
  | node ts => exact RK.RTree.ewL_eq a s ts

/-- `U_s = y(c_s) + e_s`. -/
theorem user_eq (a : Tab K) (s : ℕ) (t : RTree) :
    user a s t = (ysol t).eval (RK.nodes a s) + serr a s t := by
  simp [serr]

/-- Stage 1 (index `0`) is `U = y₀`. -/
theorem user_zero (a : Tab K) : user a 0 = 0 := by
  funext t; simp [user, RK.mulA]

/-- `c = A 1` makes every stage error vanish on the one-vertex tree. -/
theorem serr_leaf (a : Tab K) (s : ℕ) : serr a s RK.leaf = 0 := by
  simp [serr, user, ysol, RK.ew_leaf, RK.order_leaf, RK.gamma_leaf, RK.nodes]

/-- `∏ y(tᵢ) = τ^(∑|tᵢ|) / ∏ γ(tᵢ)`. -/
theorem gS_prod_ysol : ∀ ts : List RTree,
    (ts.map (ysol (K := K))).prod = C ((RK.RTree.gammaL ts : K)⁻¹) * X ^ RK.RTree.orderL ts
  | [] => by simp [RK.RTree.gammaL, RK.RTree.orderL]
  | t :: ts => by
    rw [List.map_cons, List.prod_cons, gS_prod_ysol ts]
    simp only [ysol, RK.RTree.gammaL, RK.RTree.orderL, Nat.cast_mul, mul_inv, C_mul, pow_add]
    ring

theorem gS_order_node (ts : List RTree) : (RTree.node ts).order = 1 + RK.RTree.orderL ts := by
  simp [RK.RTree.order]

theorem gS_gamma_node (ts : List RTree) :
    (RTree.node ts).gamma = (RTree.node ts).order * RK.RTree.gammaL ts := by
  simp [RK.RTree.gamma]

theorem gS_orderL_cons (t : RTree) (ts : List RTree) :
    RK.RTree.orderL (t :: ts) = t.order + RK.RTree.orderL ts := by
  simp [RK.RTree.orderL]

/-- `γ(node ts)⁻¹ |node ts| = (∏ γ(tᵢ))⁻¹`. -/
theorem gS_gamma_inv_mul_order [CharZero K] (ts : List RTree) :
    (((RTree.node ts).gamma : K))⁻¹ * ((RTree.node ts).order : K) = ((RK.RTree.gammaL ts : K))⁻¹ := by
  have h1 : (((RTree.node ts).order : ℕ) : K) ≠ 0 := by
    have := RK.RTree.order_pos (RTree.node ts)
    exact_mod_cast (by omega : (RTree.node ts).order ≠ 0)
  rw [gS_gamma_node, Nat.cast_mul, mul_inv, mul_right_comm, inv_mul_cancel₀ h1, one_mul]

/-- `y'(t) = (|t|/γ(t)) τ^(|t|-1)`. -/
theorem gS_derivative_ysol (t : RTree) :
    derivative (ysol (K := K) t) = C ((t.gamma : K)⁻¹ * t.order) * X ^ (t.order - 1) := by
  simp only [ysol]
  rw [derivative_C_mul_X_pow]

/-- `y(c)(t) = c^|t| / γ(t)`. -/
theorem gS_eval_ysol (c : K) (t : RTree) : (ysol t).eval c = (t.gamma : K)⁻¹ * c ^ t.order := by
  simp [ysol]

/-- The exact solution solves `y' = h f(y)` coefficientwise. -/
theorem ysol_ode [CharZero K] (t : RTree) : derivative (ysol t) = hf (ysol (K := K)) t := by
  obtain ⟨ts⟩ := t
  rw [hf_node, gS_prod_ysol, gS_derivative_ysol, gS_gamma_inv_mul_order, gS_order_node,
    Nat.add_sub_cancel_left]

/-- **Order in the tree calculus.** `RK.HasOrder a b s p` is exactly `y₁ = y(1) mod h^(p+1)`. -/
theorem hasOrder_iff_yone (a : Tab K) (b : Vec K) (s p : ℕ) :
    RK.HasOrder a b s p ↔ EqUpTo p (yone a b s) (evalSer 1 ysol) := by
  unfold RK.HasOrder EqUpTo yone evalSer ysol
  refine forall_congr' fun t => imp_congr_right fun _ => ?_
  simp [one_div]

/-- Matrix form: `RK.MHasOrder M b p` is `y₁ = y(1) mod h^(p+1)` for `toTab M`, `toVec b`. -/
theorem mHasOrder_iff_yone {s : ℕ} {M : Matrix (Fin s) (Fin s) K} (hM : RK.StrictLower M)
    (b : Fin s → K) (p : ℕ) :
    RK.MHasOrder M b p ↔ EqUpTo p (yone (RK.toTab M) (RK.toVec b) s) (evalSer 1 ysol) := by
  rw [RK.mHasOrder_iff hM, hasOrder_iff_yone]

/-- Elementary weights of stage `i < n` depend only on the rows `< n` of the tableau. -/
theorem ew_congr {a a' : Tab K} {n : ℕ} (h : ∀ i j, j < i → i < n → a i j = a' i j)
    (t : RTree) {i : ℕ} (hi : i < n) : RK.RTree.ew a t i = RK.RTree.ew a' t i := by
  suffices H : ∀ (m : ℕ) (t : RTree), t.order ≤ m → ∀ i < n,
      RK.RTree.ew a t i = RK.RTree.ew a' t i from H t.order t le_rfl i hi
  intro m
  induction m with
  | zero => intro t ht; have := RK.RTree.order_pos t; omega
  | succ m ih =>
    intro t ht i hi
    obtain ⟨ts⟩ := t
    simp only [RK.RTree.ew, RK.RTree.ewL_eq]
    congr 1
    refine List.map_congr_left (fun u hu => ?_)
    have hu' : u.order ≤ m := by have := RK.lt_order_of_mem hu; omega
    simp only [RK.mulA]
    refine Finset.sum_congr rfl (fun k hk => ?_)
    have hk' := Finset.mem_range.mp hk
    rw [h i k hk' hi, ih u hu' k (by omega)]

/-- Helper for `hf_add_eq`: if `Z = O(h^v)`, then `linL Y Z ts = 0` when the trees `ts` have fewer than `v` vertices in
all (every term has a factor `Z(tᵢ)` with `|tᵢ| < v`). -/
theorem gS_linL_vanish {R : Type*} [CommRing R] {Y Z : RTree → R} {v : ℕ} (hZ : VanBelow v Z) :
    ∀ ts : List RTree, RK.RTree.orderL ts < v → linL Y Z ts = 0
  | [] => fun _ => rfl
  | t :: ts => fun h => by
    rw [gS_orderL_cons] at h
    rw [linL, hZ t (by omega), gS_linL_vanish hZ ts (by omega)]
    ring

theorem gS_prod_add {R : Type*} [CommRing R] {Y Z : RTree → R} {v : ℕ} (hZ : VanBelow v Z) :
    ∀ ts : List RTree, RK.RTree.orderL ts < 2 * v →
      (ts.map (Y + Z)).prod = (ts.map Y).prod + linL Y Z ts
  | [] => fun _ => by simp [linL]
  | t :: ts => fun h => by
    rw [gS_orderL_cons] at h
    rw [List.map_cons, List.prod_cons, gS_prod_add hZ ts (by omega), List.map_cons, List.prod_cons,
      linL, Pi.add_apply]
    have h0 : Z t * linL Y Z ts = 0 := by
      by_cases ht : t.order < v
      · rw [hZ t ht, zero_mul]
      · rw [gS_linL_vanish hZ ts (by omega), mul_zero]
    linear_combination h0

/-- **One-error expansion** (the computation behind PROOF.md (1), line 37, and step 5,
line 77): if `Z = O(h^v)`, then `h f(Y + Z) = h f(Y) + h f'(Y) Z` on trees with at most `2v`
vertices (a product with two `Z`-factors needs at least `2v + 1` vertices). -/
theorem hf_add_eq {R : Type*} [CommRing R] {Y Z : RTree → R} {v : ℕ} (hZ : VanBelow v Z)
    (t : RTree) (ht : t.order ≤ 2 * v) : hf (Y + Z) t = hf Y t + hfLin Y Z t := by
  obtain ⟨ts⟩ := t
  rw [gS_order_node] at ht
  rw [hf_node, hf_node, hfLin_node, gS_prod_add hZ ts (by omega)]

/-- `h f'(Y) Z` vanishes on trees with at most `v` vertices if `Z = O(h^v)`. -/
theorem hfLin_vanBelow {R : Type*} [CommRing R] {Y Z : RTree → R} {v : ℕ} (hZ : VanBelow v Z) :
    VanBelow (v + 1) (hfLin Y Z) := by
  intro t ht
  obtain ⟨ts⟩ := t
  rw [gS_order_node] at ht
  rw [hfLin_node]
  exact gS_linL_vanish hZ ts (by omega)

/-- `hfLin` as an explicit sum over the children (the form used in the order argument of step
5): `∑_c Z(t_c) ∏_{k ≠ c} Y(t_k)`. -/
theorem linL_eq_sum {R : Type*} [CommRing R] (Y Z : RTree → R) (ts : List RTree) :
    linL Y Z ts = ∑ c : Fin ts.length, Z (ts.get c) * ((ts.eraseIdx c).map Y).prod := by
  induction ts with
  | nil => simp [linL]
  | cons t ts ih =>
    rw [linL, ih]
    rw [show (∑ c : Fin (t :: ts).length, Z ((t :: ts).get c) * (((t :: ts).eraseIdx c).map Y).prod)
        = ∑ c : Fin (ts.length + 1), Z ((t :: ts).get c) * (((t :: ts).eraseIdx c).map Y).prod
        from rfl, Fin.sum_univ_succ]
    have hg : ∀ c : Fin ts.length, (t :: ts).get c.succ = ts.get c := fun c => rfl
    simp only [List.get_cons_zero, Fin.val_zero, List.eraseIdx_cons_zero, Fin.val_succ,
      List.eraseIdx_cons_succ, List.map_cons, List.prod_cons, hg, Finset.mul_sum]
    congr 1
    refine Finset.sum_congr rfl (fun c _ => by ring)

/-! ## Dense output: degrees and the defect (PROOF.md lines 64, 77) -/

/-- `[h^m] Y` has degree `≤ m` (PROOF.md line 64: `≤ min(m, n)`). -/
theorem IsDense.natDegree_le {a : Tab K} {s n : ℕ} {bp : ℕ → K[X]} (hY : IsDense a s bp n)
    (t : RTree) : (Yser a s bp t).natDegree ≤ min t.order n := by
  have h1 : (Yser a s bp t).natDegree ≤ n := by
    unfold Yser
    refine Polynomial.natDegree_sum_le_of_forall_le _ _ (fun i _ => ?_)
    exact (natDegree_mul_C_le _ _).trans (hY.deg i)
  by_cases ht : t.order ≤ n
  · refine le_min ?_ h1
    rw [hY.order t ht]
    simp only [ysol]
    exact (natDegree_C_mul_le _ _).trans (natDegree_X_pow_le _)
  · exact le_min (h1.trans (by omega)) h1

/-- `Y(0) = y₀`. -/
theorem IsDense.eval_zero {a : Tab K} {s n : ℕ} {bp : ℕ → K[X]} (hY : IsDense a s bp n)
    (t : RTree) : (Yser a s bp t).eval 0 = 0 := by
  simp [Yser, eval_finsetSum, hY.zero]

/-- `F = h f(Y) - Y' = O(h^(n+1))` (PROOF.md line 77). -/
theorem IsDense.defect_vanBelow [CharZero K] {a : Tab K} {s n : ℕ} {bp : ℕ → K[X]}
    (hY : IsDense a s bp n) : VanBelow (n + 1) (defect (Yser a s bp)) := by
  intro t ht
  have ht' : t.order ≤ n := by omega
  obtain ⟨ts⟩ := t
  have hc : (ts.map (Yser a s bp)).prod = (ts.map ysol).prod := by
    congr 1
    refine List.map_congr_left (fun u hu => hY.order u ?_)
    have := RK.lt_order_of_mem hu
    omega
  simp only [defect, hf_node, hc, hY.order _ ht']
  rw [← hf_node, ← ysol_ode, sub_self]

/-- `[h^m] F` has degree `≤ m - 1` (PROOF.md line 77). -/
theorem IsDense.defect_natDegree {a : Tab K} {s n : ℕ} {bp : ℕ → K[X]} (hY : IsDense a s bp n)
    (t : RTree) : (defect (Yser a s bp) t).natDegree ≤ t.order - 1 := by
  have hdeg : ∀ u, (Yser a s bp u).natDegree ≤ u.order := fun u =>
    (hY.natDegree_le u).trans (min_le_left _ _)
  have hprod : ∀ ts : List RTree, ((ts.map (Yser a s bp)).prod).natDegree ≤ RK.RTree.orderL ts := by
    intro ts
    induction ts with
    | nil => simp
    | cons u us ih =>
      rw [List.map_cons, List.prod_cons, gS_orderL_cons]
      exact (natDegree_mul_le).trans (Nat.add_le_add (hdeg u) ih)
  unfold defect
  refine (natDegree_sub_le _ _).trans (max_le ?_ ?_)
  · obtain ⟨ts⟩ := t
    rw [hf_node, gS_order_node]
    exact (hprod ts).trans (by omega)
  · exact (natDegree_derivative_le _).trans (Nat.sub_le_sub_right (hdeg t) 1)

/-- Evaluation commutes with `hf`: `h f(Y(x)) = (h f(Y))(x)`. -/
theorem evalSer_hf (x : K) (Y : RTree → K[X]) : evalSer x (hf Y) = hf (evalSer x Y) := by
  funext t
  cases t with
  | node ts =>
    simp only [evalSer, hf, Polynomial.eval_list_prod, List.map_map, Function.comp_def]
    rfl

end RKGen

end
