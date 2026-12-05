import RKBound.P2.Hankel

/-!
# Phase II, part a: `lem:Rk` (the weights of left combinations of length ≤ k)

Blueprint: `p2a_tools_blueprint.md` nodes 15–19. `Rspace K n k` is proof.tex's `R_k`, the span of the
weights `w^* ω_n`, `|w| ≤ k`. lem:Rk: `R_k = span{ω_{n+j} : j ≤ k} = (1-t)^n P_k`, of dimension `k+1`.
-/

open Polynomial Finset BigOperators

noncomputable section

namespace RK

variable {K : Type*} [Field K]

/-- proof.tex `R_k`: the span of `w^* ω_n` over the words with `|w| ≤ k`. -/
def Rspace (K : Type*) [Field K] (n k : ℕ) : Submodule K (ℕ → K) :=
  Submodule.span K {m | ∃ w : Word, w.length ≤ k ∧ m = adjW w (catMom n)}

theorem adjW_mem_Rspace (n k : ℕ) (w : Word) (hw : w.length ≤ k) :
    adjW w (catMom n : ℕ → K) ∈ Rspace K n k :=
  Submodule.subset_span ⟨w, hw, rfl⟩

/-- lem:Rk, first form: `R_k = span{ω_{n+j} : j ≤ k}` (nodes 16, 17). -/
theorem Rspace_eq [CharZero K] (n k : ℕ) :
    Rspace K n k = Submodule.span K {m | ∃ j, j ≤ k ∧ m = catMom (n + j)} := by
  sorry

/-- lem:Rk, polynomial form: the elements of `R_k` are the weights `q ω_n` with `deg q ≤ k`
(node 18). -/
theorem mem_Rspace_iff [CharZero K] (n k : ℕ) (m : ℕ → K) :
    m ∈ Rspace K n k ↔ ∃ q : K[X], q.natDegree ≤ k ∧ m = momR n q := by
  sorry

/-- lem:Rk: `dim R_k = k + 1` (node 19; uses `hankel_a`). -/
theorem Rspace_finrank [CharZero K] (n k : ℕ) : Module.finrank K (Rspace K n k) = k + 1 := by
  sorry

end RK

end
