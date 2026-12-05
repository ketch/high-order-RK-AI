import RKBound.P2.ThmA.GeoCertR1
import RKBound.P2.ThmA.GeoCertR23

/-!
# Thm A Step 5 and Appendix A: the three eliminations (statements)

The polynomial inputs (`GeoInput.lean`) of the rows (R1), (R2), (R3) of the geometric family
have no common zero at any natural n, in any field of characteristic zero:

* (R1) `Q1a(n,x) = Gya(n,x,y) = Pya(n,x,y) = 0` is impossible. y-step: Uy·Gy + Vy·Py = 4(n+7)·Q2
  (Sylvester adjugate, degree 1 in y), so Q2 = 0; x-step: U′·Q1 + V′·Q2 = D_R1 with
  D_R1 = 3522410053632 (n+1)⁴(n+2)⁴(n+3)²(n+8)² · g*(n) · f(n)⁶ · P10(n).
* (R2) `R2Th(n,x) = R2Vpsi(n,x) = 0` is impossible: U′·Th + V′·Vpsi = D_2 =
  497664 (n+2)⁶(n+3)²(n+7) · f(n) · g*(n).
* (R3) `R3Th = R3Vpsi = 0` is impossible: D_3 = 248832 (n+1)(n+3)⁶(n+4)(n+8) · g*(n).

## Production certificates (how the proof agent generates them)

Generator: `lean/scripts/p2e_gen_cert.py` (to be written by the proof agent, by adapting the
function `chain()` of `lean/scripts/p2e_emit.py`, which produced the checked prototype
`scripts/p2e_proto_R1_chain.lean`), with two modes:

* `R1`: reads `scripts/p2e_geom_data.json` (keys `Uy`, `Vy`, `Q2`, `cQ2`; the inputs `Gy`, `Py`,
  `Q1` are already in `GeoInput.lean` and must not be re-emitted) and `scripts/p2e_bezout_R1.json`
  (key `R1`, fields `U`, `V`, `D` = the reduced cofactors, *not* `Ufull`/`Vfull`/`R`), and writes
  `RKBound/P2/ThmA/GeoCertR1.lean`: about 90 kB (Uy 375 terms, Vy 336, Q2 247, U′ 945 terms
  ≤ 213 bits, V′ 261, D 44). Build (prototype): ≈ 35 s wall, ≈ 10 GB peak RSS, one thread.
* `R23`: reads `scripts/p2e_bezout_R2.json` and `scripts/p2e_bezout_R3.json` (key `psi`, fields
  `U`, `V`, `D`; the `phi` certificates are not used) and writes `GeoCertR23.lean`: about 15 kB
  (U′ 180/153 terms ≤ 69 bits, V′ 66/54, D 16/13 terms). `decide +kernel` (expected a few seconds)
  or `linear_combination` if faster.

The generator must (i) import `RKBound.P2.ThmA.GeoInput` and refer to `GeoIn.Q1a`, `GeoIn.Gya`,
`GeoIn.Pya`, `GeoIn.R2Th`, … instead of re-emitting them; (ii) emit the factor product of each D
from `RK.Cert.fA`, `gA`, `P10A`, `linA l` (file `Cert/Exceptional.lean`) and check it with the
`isZero` form (`decide +kernel` on a list equality hits deep recursion, prototype note (0));
(iii) set `maxRecDepth` high (prototype: 10⁶) and `maxHeartbeats 0` in the generated file only;
(iv) print the sizes. Then this file's three proofs follow the prototype's `chain`
(`cert3` / `cert2_zero` / `singleton_of_length` / `eval1_of_isZero` / the `*_ne` lemmas).
Build on the workstation with `ulimit -v 134217728`, one thread; check `#print axioms` (only
`propext`, `Classical.choice`, `Quot.sound`; no `native_decide`). The external exact check is
`scripts/check_p2e_geom.py` (independent; log `check_p2e_geom.log`).
-/

namespace RK.ThmA.GeoEl

open RK.Cert RK.ThmA.GeoIn

variable {K : Type*} [Field K] [CharZero K]

/-- (R1), Appendix A: Θ = Γ = Φ = 0 has no solution. -/
theorem R1_elim (n : ℕ) (x y : K) (hQ1 : eval2 (n : K) x Q1a = 0)
    (hG : eval3 (n : K) x y Gya = 0) (hP : eval3 (n : K) x y Pya = 0) : False := by
  sorry

/-- (R2), Appendix A: Θ_1 = 0 and U_1³ψ(Y) = 0 have no common solution. -/
theorem R2_elim (n : ℕ) (x : K) (hT : eval2 (n : K) x R2Th = 0)
    (hV : eval2 (n : K) x R2Vpsi = 0) : False := by
  sorry

/-- (R3), Appendix A: Θ_2 = 0 and U_2³ψ(Y) = 0 have no common solution. -/
theorem R3_elim (n : ℕ) (x : K) (hT : eval2 (n : K) x R3Th = 0)
    (hV : eval2 (n : K) x R3Vpsi = 0) : False := by
  sorry

end RK.ThmA.GeoEl
