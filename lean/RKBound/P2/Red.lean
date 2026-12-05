import RKBound.P2.Irred

/-!
# Phase II, part a: `lem:red` (deleting a stage of a reducible tableau)

Blueprint: `p2a_tools_blueprint.md` node 47 (the formulas there were checked numerically,
`check_p2a_red.py`). 0-based: from `¬ Irred a s` one gets a stage `M` (`1 ≤ M < s`, proof.tex stage
`M+1`) and coefficients `κ l` (`1 ≤ l < M`) with `w c` at `M` equal to `∑ κ_l (w c)_l` for every word
(`red_rel`). Stage `M` is deleted: `redSig M` reindexes the remaining stages, `redTab` and `redB`
redistribute the coefficients of stage `M` (rows below `M` and the weight `b_M`).
-/

open Finset BigOperators

noncomputable section

namespace RK

variable {K : Type*} [Field K]

/-- Reindexing after deleting stage `M`: `i ↦ i` for `i < M`, `i ↦ i + 1` otherwise. -/
def redSig (M i : ℕ) : ℕ := if i < M then i else i + 1

/-- Entries `a'_{ij}`, `j ≥ 1`, of the reduced tableau. -/
def redA (a : Tab K) (M : ℕ) (κ : ℕ → K) (i j : ℕ) : K :=
  a (redSig M i) (redSig M j) + if M < redSig M i ∧ 1 ≤ j ∧ j < M then a (redSig M i) M * κ j else 0

/-- The reduced tableau; column 0 is chosen so that the nodes are kept (`red_nodes`). -/
def redTab (a : Tab K) (M : ℕ) (κ : ℕ → K) : Tab K := fun i j =>
  if j = 0 then nodes a (redSig M i) - ∑ j' ∈ Finset.Ico 1 i, redA a M κ i j' else redA a M κ i j

/-- The reduced weights. -/
def redB (b : Vec K) (M : ℕ) (κ : ℕ → K) : Vec K := fun j =>
  b (redSig M j) + if 1 ≤ j ∧ j < M then b M * κ j else 0

/-- A dependency `P(w c)_M = ∑ κ_l P(w c)_l` from reducibility. -/
theorem red_rel {a : Tab K} {s : ℕ} (h : ¬ Irred a s) :
    ∃ (M : ℕ) (κ : ℕ → K), 1 ≤ M ∧ M < s ∧
      ∀ w : Word, wvec a w M = ∑ l ∈ Finset.Ico 1 M, κ l * wvec a w l := by
  sorry

theorem red_nodes (a : Tab K) {M : ℕ} (κ : ℕ → K) (hM : 1 ≤ M) (i : ℕ) :
    nodes (redTab a M κ) i = nodes a (redSig M i) := by
  sorry

theorem red_wvec (a : Tab K) {M : ℕ} (κ : ℕ → K) (hM : 1 ≤ M)
    (hrel : ∀ w : Word, wvec a w M = ∑ l ∈ Finset.Ico 1 M, κ l * wvec a w l) (w : Word) (i : ℕ) :
    wvec (redTab a M κ) w i = wvec a w (redSig M i) := by
  sorry

theorem red_dot (a : Tab K) (b : Vec K) {M s : ℕ} (κ : ℕ → K) (hM : 1 ≤ M) (hMs : M < s)
    (hrel : ∀ w : Word, wvec a w M = ∑ l ∈ Finset.Ico 1 M, κ l * wvec a w l) (w : Word) :
    dot (s - 1) (redB b M κ) (wvec (redTab a M κ) w) = dot s b (wvec a w) := by
  sorry

/-- lem:red: a point of `G(ω; p, s)` with a reducible tableau gives a point of `G(ω; p, s-1)`. -/
theorem lem_red {m : ℕ → K} {p s : ℕ} {a : Tab K} {b : Vec K} (hG : IsG m p s a b) (h : ¬ Irred a s) :
    ∃ (a' : Tab K) (b' : Vec K), IsG m p (s - 1) a' b' := by
  obtain ⟨M, κ, hM, hMs, hrel⟩ := red_rel h
  refine ⟨redTab a M κ, redB b M κ, fun w hw => ?_⟩
  rw [red_dot a b κ hM hMs hrel w]
  exact hG w hw

/-- lem:red for `Cat` (p2c's/p2d's T-red). -/
theorem cat_red {n p s : ℕ} {a : Tab K} {b : Vec K} (hG : Cat n p s a b) (h : ¬ Irred a s) :
    ∃ (a' : Tab K) (b' : Vec K), Cat n p (s - 1) a' b' :=
  lem_red hG h

end RK

end
