import Mathlib
import RKShort.Attain.Spec

/-!
# Attainment of the stage bound of order 11: statement (part att11)

`Least11Statement`: 17 is the fewest stages of an explicit real Runge–Kutta method satisfying every rooted-tree order
condition through order 11 (`RealStages` from `Spec.lean`). Proved as `least11` in `RKZhang11/Main11.lean`, from the
lower bound `classical_higher_odd` (`5q - 8 = 17` at `p = 2q + 1 = 11`) and D. K. Zhang's theorem
`erk_order_eleven_attained` (github.com/dzhang314/RKResearch, commit d325941d, `ai-generated/palomar/erk11`,
Apache-2.0) through the bridge `RKZhang11/Bridge.lean`.
-/

namespace RKShort.Attain

/-- The fewest stages of an explicit real method of order 11 is 17. -/
def Least11Statement : Prop := IsLeast (RealStages 11) 17

end RKShort.Attain
