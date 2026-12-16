import RKShort.NineCases
import RKShort.Count

/-!
# `thm:nine`: order 9 needs at least 13 stages (TeX 845–925)

`writeup/proof/short_proofs.tex`, Section "Order 9", over any field of characteristic 0, using only
the caterpillar conditions.

* `IsMinimal.nine`: a minimal generalized tableau of order 9 has at least 13 stages. By `thm:count`
  (`count_odd`, `q = 4`) `n ≥ 12`; for `n = 12`, Steps 1–3 (`NineSetup.lean`) give the case split
  `a₇₆ = 0` or `c₆ = c₇`, and each case ends in a contradiction (`nine_orth_a76`, `nine_orth_c67`
  with `order9_case_a76`, `order9_case_c67`).
* `HasOrder.nine`: every generalized tableau of order 9 has at least 13 stages.
* `classical_nine`: an explicit method (strictly lower triangular `M`, `s` stages) satisfying the
  caterpillar conditions through order 9 has at least 13 stages.

Blueprint: `lean/notes/short/nineb_blueprint.md`. Helper prefix `nineb_`.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

variable {K : Type*} [Field K]

namespace GTab

variable {n : ℕ}

/-- **`thm:nine`** (TeX 845–925), for minimal generalized tableaux: a minimal generalized tableau
of order 9 over a field of characteristic 0 has at least 13 stages. -/
theorem IsMinimal.nine [CharZero K] {T : GTab K n} (hT : T.IsMinimal 9) : 13 ≤ n := by
  have h12 := (hT.count_odd (q := 4) rfl (by norm_num)).2
  by_contra hlt
  obtain rfl : n = 12 := by omega
  obtain ⟨ξ, ξ', x, v, h⟩ := hT.nine_setup rfl
  have h3 : T.c 3 = ξ := h.c45 3 (Or.inl rfl)
  have h7 : T.c 7 = ξ' := h.c89 7 (Or.inl rfl)
  rcases h.split with ha | hc
  · obtain ⟨o1, o2⟩ := hT.nine_orth_a76 h3 h7 (ha 6 5 rfl rfl)
    exact order9_case_a76 K ξ ξ' o1 o2
  · obtain ⟨o1, o2⟩ := hT.nine_orth_c67 h3 h7 rfl (hc 5 6 rfl rfl).symm
    exact order9_case_c67 K ξ ξ' _ o1 o2

/-- **`thm:nine`** (TeX 845–925): every generalized tableau of order 9 over a field of
characteristic 0 has at least 13 stages. -/
theorem HasOrder.nine [CharZero K] {s : ℕ} {T : GTab K s} (hT : T.HasOrder 9) : 13 ≤ s := by
  obtain ⟨m, hm, T', hT'⟩ := exists_isMinimal T hT
  have := hT'.nine
  omega

end GTab

/-- **`thm:nine`** (TeX 845–925) for classical explicit methods: a strictly lower triangular `M`
with `s` stages and weights `b` satisfying the caterpillar conditions through order 9, over a
field of characteristic 0, has at least 13 stages. -/
theorem classical_nine [CharZero K] {s : ℕ} {M : Matrix (Fin s) (Fin s) K} (hM : RK.StrictLower M)
    {b : Fin s → K} (h : RK.MCaterpillarOrder M b 9) : 13 ≤ s := by
  exact ((hasOrder_classicalTab_iff M hM b 9).2 h).nine

end RKShort

end
