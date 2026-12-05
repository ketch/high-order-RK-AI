import RKBound.P2.Weight

/-!
`RK.lemW` and `RK.Wdim_inj` as stated in `RKBound/P2/Weight.lean` (over an arbitrary field) fail
over `ZMod 2`: the tableau with `a 1 0 = a 2 1 = 1` (other entries 0) is irreducible on 2 and on
3 stages, and `u = e_1` lies in `W_3(A_{1:2})` and `W_3(A_{1:3})`, because `lam [A] = 1/2 = 0`
in characteristic 2. (Phase II weight agent, 2026-12-05.)
-/

open RK

namespace PaWCounterexample

abbrev K2 := ZMod 2

def a : Tab K2 := fun i j => if (i = 1 ∧ j = 0) ∨ (i = 2 ∧ j = 1) then 1 else 0
def u : Vec K2 := fun i => if i = 1 then 1 else 0

theorem nodes0 : nodes a 0 = 0 := by simp [nodes, mulA]
theorem nodes1 : nodes a 1 = 1 := by simp [nodes, mulA, a]
theorem nodes2 : nodes a 2 = 1 := by simp [nodes, mulA, a, Finset.sum_range_succ]
theorem wA1 : wvec a [Letter.A] 1 = 0 := by simp [wvec, act, mulA, a, nodes0]
theorem wA2 : wvec a [Letter.A] 2 = 1 := by
  simp [wvec, act, mulA, Finset.sum_range_succ, nodes0, nodes1, a]

theorem two_eq_zero : (2 : K2) = 0 := by decide

theorem irred (s : ℕ) (hs : s = 2 ∨ s = 3) : Irred a s := by
  intro x hx
  have h0 := hx []
  have h1 := hx [Letter.A]
  rcases hs with rfl | rfl
  · simp [wvec, act, nodes1] at h0
    funext i; fin_cases i; simpa using h0
  · simp [Fin.sum_univ_two, wvec, act, nodes1, nodes2] at h0
    simp [Fin.sum_univ_two, wA1, wA2] at h1
    funext i; fin_cases i
    · simp; simpa [h1] using h0
    · simpa using h1

theorem wt (s : ℕ) (hs : s = 2 ∨ s = 3) : Wt a s 3 u := by
  intro w hw
  have hl : w.length ≤ 1 := by omega
  rcases hs with rfl | rfl <;>
  · rcases w with _ | ⟨l, _ | ⟨l', w⟩⟩
    · simp [momV, dot, u, lam, wvec, act, Finset.sum_range_succ, nodes0, nodes1]
    · cases l
      · simp [momV, dot, u, lam, wvec, act, Finset.sum_range_succ, nodes0, nodes1, wA1, two_eq_zero]
        exact wA1
      · simp [momV, dot, u, lam, wvec, act, mulC, Finset.sum_range_succ, nodes0, nodes1]
    · simp at hl

theorem not_lemW : ¬ ∀ (a : Tab K2) (r q : ℕ), Irred a r → r + 1 ≤ q → ∀ u : Vec K2, Wt a r q u →
    ∀ i, 1 ≤ i → i < r → u i = 0 := by
  intro H
  have := H a 2 3 (irred 2 (Or.inl rfl)) le_rfl u (wt 2 (Or.inl rfl)) 1 le_rfl (by omega)
  simp [u] at this

theorem not_Wdim_inj : ¬ ∀ (a : Tab K2) (r q : ℕ), Irred a r → q ≤ r → ∀ u : Vec K2, Wt a r q u →
    (∀ i, q - 1 ≤ i → i < r → u i = 0) → ∀ i, 1 ≤ i → i < r → u i = 0 := by
  intro H
  have := H a 3 3 (irred 3 (Or.inr rfl)) le_rfl u (wt 3 (Or.inr rfl))
    (fun i h1 h2 => by have : i = 2 := by omega
                       subst this; simp [u]) 1 le_rfl (by omega)
  simp [u] at this

#print axioms not_lemW
#print axioms not_Wdim_inj

end PaWCounterexample
