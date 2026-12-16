import RKShort.TenSetup
import RKShort.Algebra.TenExceptional
import RKShort.Algebra.TenGeneric
import RKShort.Count

/-!
# `thm:ten`: order 10 needs at least 15 stages (TeX 936–1066), over `ℝ`

`writeup/proof/short_proofs.tex`, Section "Order 10", using only the caterpillar conditions.

* `IsMinimal.ten`: a minimal generalized tableau of order 10 over `ℝ` has at least 15 stages. By
  eq:fourteen (`IsMinimal.fourteen`) `n ≥ 14`; for `n = 14`, Steps 1–4 (`IsMinimal.ten_steps`,
  `RKShort/TenSetup.lean`, with `E > 0` from `tenE_pos`) give eq:quintics and eq:ba, which Step 5
  (`ten_generic`, case `ξ ≠ 1 + ξ'`) and Step 6 (`ten_exceptional`, case `ξ = 1 + ξ'`)
  contradict.
* `HasOrder.ten`: every generalized tableau of order 10 over `ℝ` has at least 15 stages.
* `classical_ten`: an explicit method over `ℝ` (strictly lower triangular `M`, `s` stages)
  satisfying the caterpillar conditions through order 10 has at least 15 stages.

Blueprint: `lean/notes/short/tenA_blueprint.md`. Helper prefix `tenA_`.
-/

open Matrix Module Polynomial

noncomputable section

namespace RKShort

namespace GTab

variable {n : ℕ}

/-- **`thm:ten`** (TeX 950–1066), for minimal generalized tableaux over `ℝ`: a minimal generalized
tableau of order 10 has at least 15 stages. -/
theorem IsMinimal.ten {T : GTab ℝ n} (hT : T.IsMinimal 10) : 15 ≤ n := by
  have h14 := hT.fourteen
  by_contra hlt
  obtain rfl : n = 14 := by omega
  obtain ⟨ξ, ξ', -, -, hst⟩ := hT.ten_steps
  obtain ⟨α, β, -, -, -, -, q1, q2, hba⟩ := hst (tenE_pos ξ ξ').ne'
  by_cases hx : ξ = 1 + ξ'
  · subst hx
    exact ten_exceptional α β ξ' q1 hba
  · exact ten_generic α β ξ ξ' q1 q2 hba hx

/-- **`thm:ten`** (TeX 950–1066): every generalized tableau of order 10 over `ℝ` has at least 15
stages. -/
theorem HasOrder.ten {s : ℕ} {T : GTab ℝ s} (hT : T.HasOrder 10) : 15 ≤ s := by
  obtain ⟨m, hm, T', hT'⟩ := exists_isMinimal T hT
  have := hT'.ten
  omega

end GTab

/-- **`thm:ten`** (TeX 950–1066) for classical explicit methods: a strictly lower triangular
`M : Matrix (Fin s) (Fin s) ℝ` with weights `b` satisfying the caterpillar conditions through
order 10 has at least 15 stages. -/
theorem classical_ten {s : ℕ} {M : Matrix (Fin s) (Fin s) ℝ} (hM : RK.StrictLower M)
    {b : Fin s → ℝ} (h : RK.MCaterpillarOrder M b 10) : 15 ≤ s :=
  ((hasOrder_classicalTab_iff M hM b 10).2 h).ten

end RKShort

end
