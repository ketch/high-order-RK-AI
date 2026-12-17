import RKGen.Endpoint
import RKGen.Count
import RKGen.Field

/-!
# The theorem of `realization/nonlinear/PROOF.md` (assembly)

For every `p ≥ 3` there is an explicit Runge–Kutta method with rational coefficients, of order `p` on all rooted
trees (`RK.MHasOrder`), with exactly `Ngen p` stages (`general_exact`, PROOF steps 3', 4, 5, 7), and
`Ngen p ≤ (2/3) p^{3/2} + 3p` (`Ngen_le`, steps 4, 6). Hence `a(p) ≤ ⌊(2/3) p^{3/2} + 3p⌋` for `p ≥ 3`, over `ℚ` and
over every field of characteristic 0. Statements: `RKGen/Spec.lean`.
-/

namespace RKGen

/-- **The theorem of PROOF** (real-valued bound): an explicit rational method of order `p` with at most
`(2/3) p^{3/2} + 3p` stages, for every `p ≥ 3`. -/
theorem general_bound : GeneralBoundStatement := general_bound_of_exact general_exact

/-- **The theorem of PROOF as written there:** `a(p) ≤ ⌊(2/3) p^{3/2} + 3p⌋` for `p ≥ 3`. -/
theorem general_bound_floor : GeneralBoundFloorStatement := generalBoundFloor_of_bound general_bound

/-- The bound over every field of characteristic 0. -/
theorem general_bound_field : GeneralBoundFieldStatement := generalBoundField_of_exact general_exact

end RKGen
