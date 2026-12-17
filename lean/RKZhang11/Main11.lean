import RKShort.Attain.Spec11
import RKShort.Higher
import RKZhang11.Bridge
import Solution

/-!
# Attainment of the stage bound of order 11 (part att11)

`least11 : Least11Statement` (`IsLeast (RealStages 11) 17`):

* lower half: `classical_higher_odd` at `p = 2q + 1 = 11` (`q = 5`, `5q ≤ s + 8`), through
  `RK.MHasOrder.mCaterpillarOrder`;
* attainment: D. K. Zhang's theorem `erk_order_eleven_attained` (module `Solution` of the package
  `erk11_certificate`, github.com/dzhang314/RKResearch, commit d325941d, `ai-generated/palomar/erk11`, Apache-2.0):
  a real 17-stage tableau with `ERK A ∧ HasOrder 11 A b`, carried to `RK.StrictLower A ∧ RK.MHasOrder A b 11` by
  `RKZhang11.att11_bridge`.
-/

namespace RKShort.Attain

/-- A 17-stage explicit real method of order 11 exists (Zhang's tableau, through the bridge). -/
theorem att11_mem : 17 ∈ RealStages 11 := by
  obtain ⟨A, b, hA, h, -⟩ := erk_order_eleven_attained
  exact ⟨A, b, RKZhang11.att11_bridge hA h⟩

/-- **Order 11**: 17 is the fewest stages of an explicit real method of order 11. -/
theorem least11 : Least11Statement :=
  ⟨att11_mem, fun s ⟨_, _, hM, h⟩ => by
    have := RKShort.classical_higher_odd hM h.mCaterpillarOrder (q := 5) rfl le_rfl
    omega⟩

end RKShort.Attain
