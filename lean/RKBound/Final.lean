import RKBound.Main
import RKBound.Matrix
import RKBound.B85.Main
import RKBound.P2.ThmA.Main
import RKBound.P2.ThmB.Main

/-!
# The stage bound without hypotheses (Phase II)

`stage_bound` (`RKBound/Main.lean`) assumes `Butcher1985 K`, `StatementA K` and `StatementB K`.
All three are now theorems over every field of characteristic zero:

* `RK.B85.butcher1985_holds : Butcher1985 K` (Butcher 1985, `RKBound/B85/`);
* `RK.ThmA.statementA_holds : StatementA K` (proof.tex, Theorem A; `RKBound/P2/ThmA/`);
* `RK.statementB_holds : StatementB K` (proof.tex, Theorem B; `RKBound/P2/ThmB/`).

So an explicit Runge–Kutta method of order `p ≥ 9` has at least `p + 4` stages.
-/

namespace RK

variable {K : Type*} [Field K] [CharZero K]

/-- **Main theorem.** Over any field of characteristic zero, an explicit `s`-stage Runge–Kutta
method of order `p ≥ 9` has `s ≥ p + 4`. -/
theorem stage_bound_unconditional (a : Tab K) (b : Vec K) (s p : ℕ) (hp : 9 ≤ p)
    (hord : HasOrder a b s p) : p + 4 ≤ s :=
  stage_bound B85.butcher1985_holds ThmA.statementA_holds statementB_holds a b s p hp hord

/-- The same, for a strictly lower triangular Butcher matrix `M` and weights `b`. -/
theorem stage_bound_matrix_unconditional {s : ℕ} {M : Matrix (Fin s) (Fin s) K}
    (hM : StrictLower M) (b : Fin s → K) (p : ℕ) (hp : 9 ≤ p) (hord : MHasOrder M b p) :
    p + 4 ≤ s :=
  stage_bound_matrix B85.butcher1985_holds ThmA.statementA_holds statementB_holds hM b p hp hord

/-- No explicit Runge–Kutta method with 12 or fewer stages has order 9. -/
theorem no_order9_12stages_unconditional (a : Tab K) (b : Vec K) (s : ℕ) (hs : s ≤ 12) :
    ¬ HasOrder a b s 9 :=
  no_order9_12stages B85.butcher1985_holds ThmA.statementA_holds statementB_holds a b s hs

end RK
