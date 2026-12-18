import RKShort.Growth.Assemble

/-!
# Growth bounds: main statements of Part G10 (skeleton, `sorry` proofs)

Blueprint: `lean/notes/growth/blueprint.md`, Sections 4 and 5. Source: `realization/growth10/NOTES.md` ([G10]),
Theorem 1 for `k ≥ 9`, with the repairs 2.1 and 2.2 of `realization/checks/growth10/CHECK.md` ([C10]); the facts
(Q1)–(Q6) of `realization/superlinear/step_two/NOTES.md` ([S2]); Lemma 1 of `realization/growth9/NOTES.md`.

Only a selection of the lemmas of the blueprint is stated here (those whose statement fixes the interface);
the others are listed in the blueprint and are added in the next round.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K] {n : ℕ}

/-! ## The theorem ([G10] Theorem 1, k ≥ 9) -/

/-- [G10] Theorem 1 (with [C10] 2.1, 2.2): `d_(k+2) ≥ d_k + 5` for `k ≥ 9`, `2(k+1)+1 ≤ p`. -/
def GrowthFiveStatement (S : GSit K n) : Prop :=
  ∀ k : ℕ, 9 ≤ k → 2 * (k + 1) + 1 ≤ S.p →
    finrank K (S.F k) + 5 ≤ finrank K (S.F (k + 2))

/-- **[G10] Theorem 1.** -/
theorem GSit.growth_five [CharZero K] (S : GSit K n) : GrowthFiveStatement S := by
  sorry

end RKShort

end
