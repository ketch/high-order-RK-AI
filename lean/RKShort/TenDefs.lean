import RKShort.Algebra.Orth

/-!
# Order 10: the numbers `N`, `E` and the closing statements (TeX 950–1066)

Shared definitions for `thm:ten` (round 5). Frozen.

* `tenSigma ξ' = (1 - t)(t - ξ')` (`σ`), `tenTheta ξ = t (t - ξ)` (`ϑ`) (TeX 960–962).
* `tenN ξ ξ' = ⟨σ² ϑ²⟩` and `tenE ξ ξ' = ⟨σ² J(ϑ²)⟩` (TeX 964–967).
* `tenM α β ξ ξ' = (t - α)(t - β)(t - ξ)(t - ξ')` (TeX 1012).
* `TenGenericStatement`: Step 5 (TeX 1034–1050): over `ℝ`, the two quintics of eq:quintics orthogonal
  to `ℙ₂` for the weight `t(1-t)`, eq:ba `(β - α) N = 2 E`, and `ξ ≠ 1 + ξ'` are contradictory.
* `TenExceptionalStatement`: Step 6 (TeX 1052–1066): the same with `ξ = 1 + ξ'`.
-/

open Polynomial

namespace RKShort

variable {K : Type*} [Field K]

/-- `σ = (1 - t)(t - ξ')` (TeX 962). -/
noncomputable def tenSigma (ξ' : K) : K[X] := (1 - X) * (X - C ξ')

/-- `ϑ = t (t - ξ)` (TeX 961). -/
noncomputable def tenTheta (ξ : K) : K[X] := X * (X - C ξ)

/-- `N = ⟨σ² ϑ²⟩` (TeX 966). -/
noncomputable def tenN (ξ ξ' : K) : K := ang (tenSigma ξ' ^ 2 * tenTheta ξ ^ 2)

/-- `E = ⟨σ² J(ϑ²)⟩` (TeX 966). -/
noncomputable def tenE (ξ ξ' : K) : K := ang (tenSigma ξ' ^ 2 * RK.polyJ (tenTheta ξ ^ 2))

/-- `M = (t - α)(t - β)(t - ξ)(t - ξ')` (TeX 1012). -/
noncomputable def tenM (α β ξ ξ' : K) : K[X] := (X - C α) * (X - C β) * (X - C ξ) * (X - C ξ')

/-- **Step 5 of `thm:ten`** (TeX 1034–1050), over `ℝ`: eq:quintics, eq:ba and `ξ ≠ 1 + ξ'` are
contradictory. -/
def TenGenericStatement : Prop :=
  ∀ α β ξ ξ' : ℝ,
    OrthTo wt01 2 (tenM α β ξ ξ' * (X - C ((1 + ξ') / 2))) →
    OrthTo wt01 2 (tenM α β ξ ξ' * (X - C (ξ / 2))) →
    (β - α) * tenN ξ ξ' = 2 * tenE ξ ξ' →
    ξ ≠ 1 + ξ' →
    False

/-- **Step 6 of `thm:ten`** (TeX 1052–1066), over `ℝ`: eq:quintics and eq:ba are contradictory when
`ξ = 1 + ξ'`. -/
def TenExceptionalStatement : Prop :=
  ∀ α β ξ' : ℝ,
    OrthTo wt01 2 (tenM α β (1 + ξ') ξ' * (X - C ((1 + ξ') / 2))) →
    (β - α) * tenN (1 + ξ') ξ' = 2 * tenE (1 + ξ') ξ' →
    False

end RKShort
