import RKBound.Peel

/-!
# Order of a Runge–Kutta method via rooted trees, and the spine bridge

Standard definitions (Butcher): a rooted tree is `node [t₁, …, tₖ]` (children listed; the order
of the list does not matter for the quantities below). For the method `(a, b, s)`:

* order `|t|` = number of vertices;
* density `γ(node [t₁…tₖ]) = |t| · ∏ γ(tⱼ)`;
* stage elementary weights `Φᵢ(node [t₁…tₖ]) = ∏ⱼ (A Φ(tⱼ))ᵢ` (empty product = 1);
* order `p`: `b^T Φ(t) = 1/γ(t)` for every tree with `|t| ≤ p`.

Bridge: the word `w` corresponds to a tree `spine w` with `Φ(spine w) = w c` and
`γ(spine w) · lam w = |w| + 2`, so order `p` implies Sp_0(p,s) with the order-1 condition.
-/

open Finset BigOperators

noncomputable section

namespace RK

/-- Rooted trees. -/
inductive RTree
  | node : List RTree → RTree

namespace RTree

mutual
/-- Number of vertices. -/
def order : RTree → ℕ
  | node ts => 1 + orderL ts
/-- Sum of the orders of a list of trees. -/
def orderL : List RTree → ℕ
  | [] => 0
  | t :: ts => order t + orderL ts
end

mutual
/-- Density `γ`. -/
def gamma : RTree → ℕ
  | node ts => order (node ts) * gammaL ts
/-- Product of densities. -/
def gammaL : List RTree → ℕ
  | [] => 1
  | t :: ts => gamma t * gammaL ts
end

mutual
/-- Stage elementary weights `Φᵢ(t)`. -/
def ew (a : Tab) : RTree → Vec
  | node ts => ewL a ts
/-- `∏ⱼ (A Φ(tⱼ))ᵢ`. -/
def ewL (a : Tab) : List RTree → Vec
  | [] => fun _ => 1
  | t :: ts => fun i => mulA a (ew a t) i * ewL a ts i
end

end RTree

open RTree

/-- The method `(a, b, s)` has order (at least) `p`. -/
def HasOrder (a : Tab) (b : Vec) (s p : ℕ) : Prop :=
  ∀ t : RTree, t.order ≤ p → dot s b (ew a t) = 1 / (t.gamma : ℝ)

/-- The single vertex. -/
def leaf : RTree := node []

/-- Add a leaf child at the root (corresponds to the letter `C`). -/
def addLeaf : RTree → RTree
  | node ts => node (leaf :: ts)

/-- The spine tree of a word: `Φ(spine w) = w c`. -/
def spine : Word → RTree
  | [] => node [leaf]
  | Letter.A :: w => node [spine w]
  | Letter.C :: w => addLeaf (spine w)

theorem order_leaf : leaf.order = 1 := by simp [leaf, order, orderL]
theorem gamma_leaf : leaf.gamma = 1 := by simp [leaf, gamma, gammaL, order, orderL]

theorem order_addLeaf (t : RTree) : (addLeaf t).order = t.order + 1 := by
  cases t with
  | node ts => simp [addLeaf, order, orderL, order_leaf]; ring

theorem gamma_addLeaf (t : RTree) :
    (addLeaf t).gamma * t.order = (t.order + 1) * t.gamma := by
  cases t with
  | node ts =>
    simp only [addLeaf, gamma, gammaL, gamma_leaf]
    rw [show (node (leaf :: ts)).order = (node ts).order + 1 from order_addLeaf (node ts)]
    ring

theorem ew_addLeaf (a : Tab) (t : RTree) : ew a (addLeaf t) = mulC a (ew a t) := by
  cases t with
  | node ts =>
    funext i
    simp only [addLeaf, ew, ewL, mulC, nodes, leaf]

theorem ew_spine (a : Tab) (w : Word) : ew a (spine w) = wvec a w := by
  induction w with
  | nil => funext i; simp [spine, ew, ewL, leaf, wvec, act, nodes]
  | cons l w ih =>
    cases l with
    | A => funext i; simp [spine, ew, ewL, ih, wvec, act]
    | C => rw [spine, ew_addLeaf, ih]; rfl

theorem order_spine (w : Word) : (spine w).order = w.length + 2 := by
  induction w with
  | nil => simp [spine, order, orderL, order_leaf]
  | cons l w ih =>
    cases l with
    | A => simp [spine, order, orderL, ih]; ring
    | C => simp [spine, order_addLeaf, ih]

theorem gamma_spine (w : Word) : ((spine w).gamma : ℝ) * lam w = w.length + 2 := by
  induction w with
  | nil => simp [spine, gamma, gammaL, order, orderL, order_leaf, gamma_leaf, lam]
  | cons l w ih =>
    cases l with
    | A =>
      simp only [spine, gamma, gammaL, lam, List.length_cons]
      have ho : (node [spine w]).order = w.length + 3 := by
        simp [order, orderL, order_spine]; ring
      rw [ho]
      push_cast
      have : (w.length : ℝ) + 2 ≠ 0 := by positivity
      rw [mul_one]
      field_simp
      rw [← ih]
      ring
    | C =>
      simp only [spine, lam, List.length_cons]
      have h1 := gamma_addLeaf (spine w)
      rw [order_spine] at h1
      have h2 : ((addLeaf (spine w)).gamma : ℝ) * (w.length + 2) =
          (w.length + 2 + 1) * (spine w).gamma := by exact_mod_cast h1
      have : (w.length : ℝ) + 2 ≠ 0 := by positivity
      have h3 : ((addLeaf (spine w)).gamma : ℝ) * lam w * (w.length + 2) =
          (w.length + 3) * (w.length + 2) := by
        calc _ = ((addLeaf (spine w)).gamma : ℝ) * (w.length + 2) * lam w := by ring
          _ = (w.length + 2 + 1) * ((spine w).gamma * lam w) := by rw [h2]; ring
          _ = _ := by rw [ih]; ring
      push_cast
      have h4 := mul_right_cancel₀ this h3
      linarith

theorem spMom_zero (k : ℕ) : spMom 0 k = 1 / ((k : ℝ) + 1) := by
  unfold spMom
  rw [zero_add, Nat.factorial_succ]
  push_cast
  have : (k.factorial : ℝ) ≠ 0 := by positivity
  field_simp

/-- **Bridge.** A method of order `p` (`p ≥ 1`) satisfies Sp_0(p,s) with the order-1 condition. -/
theorem HasOrder.sp1 {a : Tab} {b : Vec} {s p : ℕ} (h : HasOrder a b s p) (hp : 1 ≤ p) :
    Sp1 0 p s a b := by
  refine ⟨?_, ?_⟩
  · intro w hw
    have := h (spine w) (by rw [order_spine]; exact hw)
    rw [ew_spine] at this
    rw [this, spMom_zero]
    have hg := gamma_spine w
    have hl : lam w ≠ 0 := by
      intro h0; rw [h0, mul_zero] at hg; linarith
    have : ((spine w).gamma : ℝ) ≠ 0 := by
      intro h0; rw [h0, zero_mul] at hg; linarith
    push_cast
    field_simp
    linarith [hg]
  · have := h leaf (by rw [order_leaf]; exact hp)
    rw [show ew a leaf = fun _ => 1 by funext i; simp [leaf, ew, ewL]] at this
    rw [this, gamma_leaf]
    simp [spMom]

end RK

end
