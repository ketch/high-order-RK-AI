import Mathlib
import RKBound.Matrix
import RKResearch.ERK

/-!
# Bridge from D. K. Zhang's order conditions to `RK.MHasOrder` (part att11)

D. K. Zhang's definitions (github.com/dzhang314/RKResearch, commit d325941d, `ai-generated/palomar/erk11`, modules
`RKResearch.FiniteRootedTree`, `RKResearch.OrderConditions`, `RKResearch.ERK`; Apache-2.0): trees are
`leaf | butcherProduct base branch` (`base ◂ branch` attaches the root of `branch` as a new child of the root of
`base`), `Φ (base ◂ branch) A = Φ base A * (A *ᵥ Φ branch A)`, `factorial` is the density γ, and
`HasOrder p A b` says `γ(t) * (b ⬝ᵥ Φ t A) = 1` for every tree `t` with at most `p` vertices; `ERK A` says that `A` is
strictly lower triangular.

* `att11_toZ`: our tree `node [t₁, …, t_k]` (children as a list, `RK.RTree`) goes to
  `((leaf ◂ t_k') ◂ ⋯) ◂ t₁'`, where `tⱼ'` is the image of `tⱼ` (fold of the children with the Butcher product).
* The map preserves the number of vertices (`att11_order`), the density (`att11_gamma`) and the elementary weights
  (`att11_phi`).
* `att11_bridge`: `ERK A ∧ HasOrder p A b` implies `RK.StrictLower A ∧ RK.MHasOrder A b p`, over any field.
-/

namespace RKZhang11

open RKResearch RKResearch.FiniteRootedTree

mutual
/-- Our rooted tree as one of Zhang's: fold the children with the Butcher product. -/
def att11_toZ : RK.RTree → FiniteRootedTree
  | .node ts => att11_toZL ts
/-- The root `leaf` with the trees of the list attached as children (the head of the list attached last). -/
def att11_toZL : List RK.RTree → FiniteRootedTree
  | [] => .leaf
  | t :: ts => .butcherProduct (att11_toZL ts) (att11_toZ t)
end

/-! ## Number of vertices -/

mutual
theorem att11_order : ∀ t : RK.RTree, ((att11_toZ t).order : ℕ) = t.order
  | .node ts => by
    rw [att11_toZ, att11_orderL ts, RK.RTree.order]
theorem att11_orderL : ∀ ts : List RK.RTree, ((att11_toZL ts).order : ℕ) = 1 + RK.RTree.orderL ts
  | [] => by simp [att11_toZL, RK.RTree.orderL]
  | t :: ts => by
    rw [att11_toZL, FiniteRootedTree.order, PNat.add_coe, att11_orderL ts, att11_order t, RK.RTree.orderL]
    omega
end

/-! ## Density -/

mutual
theorem att11_gamma : ∀ t : RK.RTree, ((att11_toZ t).factorial : ℕ) = t.gamma
  | .node ts => by
    rw [att11_toZ, FiniteRootedTree.factorial, PNat.mul_coe, att11_ffL ts, att11_orderL ts, RK.RTree.gamma,
      RK.RTree.order]
theorem att11_ffL : ∀ ts : List RK.RTree, ((att11_toZL ts).forestFactorial : ℕ) = RK.RTree.gammaL ts
  | [] => by simp [att11_toZL, RK.RTree.gammaL]
  | t :: ts => by
    have h := att11_gamma t
    rw [FiniteRootedTree.factorial, PNat.mul_coe] at h
    rw [att11_toZL, FiniteRootedTree.forestFactorial, PNat.mul_coe, PNat.mul_coe, att11_ffL ts, h,
      RK.RTree.gammaL, mul_comm]
end

/-! ## Elementary weights -/

section Weights

variable {K : Type*} [Field K] {s : ℕ} (A : Matrix (Fin s) (Fin s) K)

mutual
theorem att11_phi : ∀ t : RK.RTree, Φ (att11_toZ t) A = RK.mEw A t
  | .node ts => by rw [att11_toZ, att11_phiL ts, RK.mEw]
theorem att11_phiL : ∀ ts : List RK.RTree, Φ (att11_toZL ts) A = RK.mEwL A ts
  | [] => by funext i; simp [att11_toZL, RK.mEwL]
  | t :: ts => by
    funext i
    rw [att11_toZL, Φ, att11_phiL ts, att11_phi t, RK.mEwL, Pi.mul_apply, mul_comm]
end

end Weights

/-! ## The bridge -/

/-- Zhang's `ERK A ∧ HasOrder p A b` implies our `RK.StrictLower A ∧ RK.MHasOrder A b p`. -/
theorem att11_bridge {K : Type*} [Field K] {s p : ℕ} {A : Matrix (Fin s) (Fin s) K} {b : Fin s → K}
    (hA : ERK A) (h : HasOrder p A b) : RK.StrictLower A ∧ RK.MHasOrder A b p := by
  refine ⟨fun i j hij => hA hij, fun t ht => ?_⟩
  have h1 := h (att11_toZ t) (by rw [att11_order t]; exact ht)
  rw [att11_phi A t] at h1
  have h2 : ((att11_toZ t).factorial : K) = (t.gamma : K) := by
    rw [← att11_gamma t]
  rw [h2] at h1
  exact eq_one_div_of_mul_eq_one_right h1

end RKZhang11
