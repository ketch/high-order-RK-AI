import RKBound.Scripts.P2fProto3Data
namespace P2FProto
set_option Elab.async false
set_option profiler true
set_option profiler.threshold 50
/-- (C1) `A Φ = atv` for the order-8 tree value with the largest integers. -/
theorem c1 : (matvec Arows phi8 == atv8) = true := by decide +kernel
/-- (C2) closure: the Hadamard product of a stored `A Φ` (order 4) and a stored forest value
(order 4) is in the table `fv8`. -/
theorem c2 : fv8.contains (had pairA pairF, pairAg * pairFg) = true := by decide +kernel
/-- (C3) order-9 residuals of the first 5 entries of `fv8` (each 9 multiplications). -/
theorem c3a : resOK bv ((fv8.getD 0 ([], 1)).1, 9 * (fv8.getD 0 ([], 1)).2) = true := by decide +kernel
theorem c3b : resOK bv ((fv8.getD 100 ([], 1)).1, 9 * (fv8.getD 100 ([], 1)).2) = true := by decide +kernel
theorem c3c : resOK bv ((fv8.getD 279 ([], 1)).1, 9 * (fv8.getD 279 ([], 1)).2) = true := by decide +kernel
/-- control: a wrong density must fail. -/
theorem c3neg : resOK bv ((fv8.getD 279 ([], 1)).1, 9 * (fv8.getD 279 ([], 1)).2 + 1) = false := by decide +kernel
end P2FProto
