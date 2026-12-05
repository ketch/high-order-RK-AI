import RKBound.Witness.Main
import RKBound.Final

/-!
# `s_min(9) = 13` over `ℝ`, without hypotheses

`RK.Witness.smin_nine` takes `StatementA ℝ` and `StatementB ℝ` as hypotheses; Phase II proves them
(`RK.ThmA.statementA_holds`, `RK.statementB_holds`).
-/

namespace RK.Witness

/-- **`s_min(9) = 13` over `ℝ`**: some explicit 13-stage method has order 9 (Moenius 2026), and no
explicit method with fewer stages does. -/
theorem smin_nine_unconditional :
    IsLeast {s | ∃ (a : Tab ℝ) (b : Vec ℝ), HasOrder a b s 9} 13 :=
  smin_nine ThmA.statementA_holds statementB_holds

end RK.Witness
