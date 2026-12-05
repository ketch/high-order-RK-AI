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

/-- `n + l ≠ 0` for an integer `l > 0` (array form). -/
theorem peC_linA_ne (n : ℕ) (l : ℤ) (hl : 0 < l) : eval1 (n : K) (linA l) ≠ 0 := by
  rw [eval1_cast]
  refine Int.cast_ne_zero.mpr ?_
  simp only [linA, eval1_cons, eval1_nil, Int.cast_id, mul_zero, add_zero, mul_one]
  omega

/-- A nonzero integer constant (array form). -/
theorem peC_const_ne (n : ℕ) (c : ℤ) (hc : c ≠ 0) : eval1 (n : K) [c] ≠ 0 := by
  simpa using hc

omit [CharZero K] in
/-- Reading off `D` from the `isZero1` check: if `Da` is free of `x` with `Da = Dfac` and
`Da = 0` at `(n, x)`, then `Dfac(n) = 0`. -/
theorem peC_final (n x : K) (Da : P2) (Dfac : P1)
    (hc : isZero1 (add1 (Da.headD []) (neg1 Dfac)) = true ∧ Da.length = 1)
    (hD : eval2 n x Da = 0) : eval1 n Dfac = 0 := by
  rw [singleton_of_length Da hc.2, eval2_cons, eval2_nil, mul_zero, add_zero] at hD
  have hf := eval1_of_isZero n _ hc.1
  rw [eval1_add, eval1_neg, hD, zero_add, neg_eq_zero] at hf
  exact hf

set_option linter.unusedTactic false in
theorem peC_D1_ne (n : ℕ) : eval1 (n : K) GeoC1.DfacA ≠ 0 := by
  simp only [GeoC1.DfacA, eval1_mul]
  repeat' apply mul_ne_zero
  all_goals first
    | exact fA_ne n | exact gA_ne n | exact P10A_ne n
    | exact peC_linA_ne n _ (by norm_num) | exact peC_const_ne n _ (by norm_num)

set_option linter.unusedTactic false in
theorem peC_D2_ne (n : ℕ) : eval1 (n : K) GeoC23.D2facA ≠ 0 := by
  simp only [GeoC23.D2facA, eval1_mul]
  repeat' apply mul_ne_zero
  all_goals first
    | exact fA_ne n | exact gA_ne n | exact P10A_ne n
    | exact peC_linA_ne n _ (by norm_num) | exact peC_const_ne n _ (by norm_num)

set_option linter.unusedTactic false in
theorem peC_D3_ne (n : ℕ) : eval1 (n : K) GeoC23.D3facA ≠ 0 := by
  simp only [GeoC23.D3facA, eval1_mul]
  repeat' apply mul_ne_zero
  all_goals first
    | exact fA_ne n | exact gA_ne n | exact P10A_ne n
    | exact peC_linA_ne n _ (by norm_num) | exact peC_const_ne n _ (by norm_num)

/-- `4(n+7) ≠ 0`. -/
theorem peC_cQ2a_ne (n : ℕ) (x : K) : eval2 (n : K) x GeoC1.cQ2a ≠ 0 := by
  have h : eval2 (n : K) x GeoC1.cQ2a = ((4 * n + 28 : ℕ) : K) := by
    simp [GeoC1.cQ2a]; ring
  rw [h]; exact Nat.cast_ne_zero.mpr (by omega)

/-- (R1), Appendix A: Θ = Γ = Φ = 0 has no solution. -/
theorem R1_elim (n : ℕ) (x y : K) (hQ1 : eval2 (n : K) x Q1a = 0)
    (hG : eval3 (n : K) x y Gya = 0) (hP : eval3 (n : K) x y Pya = 0) : False := by
  have h1 := cert3 (n : K) x y GeoC1.Uya Gya GeoC1.Vya Pya [mul2 GeoC1.cQ2a GeoC1.Q2a]
    GeoC1.y_check
  rw [hG, hP, eval3_const, eval2_mul] at h1
  have hQ2 : eval2 (n : K) x GeoC1.Q2a = 0 := by
    have hm : eval2 (n : K) x GeoC1.cQ2a * eval2 (n : K) x GeoC1.Q2a = 0 := by rw [← h1]; ring
    rcases mul_eq_zero.1 hm with h | h
    · exact absurd h (peC_cQ2a_ne n x)
    · exact h
  have hD := cert2_zero (n : K) x GeoC1.Ua Q1a GeoC1.Va GeoC1.Q2a GeoC1.Da GeoC1.x_check hQ1 hQ2
  exact peC_D1_ne n (peC_final (n : K) x _ _ GeoC1.D_check hD)

/-- (R2), Appendix A: Θ_1 = 0 and U_1³ψ(Y) = 0 have no common solution. -/
theorem R2_elim (n : ℕ) (x : K) (hT : eval2 (n : K) x R2Th = 0)
    (hV : eval2 (n : K) x R2Vpsi = 0) : False := by
  have hD := cert2_zero (n : K) x GeoC23.U2a R2Th GeoC23.V2a R2Vpsi GeoC23.D2a GeoC23.R2_check hT hV
  exact peC_D2_ne n (peC_final (n : K) x _ _ GeoC23.D2_check hD)

/-- (R3), Appendix A: Θ_2 = 0 and U_2³ψ(Y) = 0 have no common solution. -/
theorem R3_elim (n : ℕ) (x : K) (hT : eval2 (n : K) x R3Th = 0)
    (hV : eval2 (n : K) x R3Vpsi = 0) : False := by
  have hD := cert2_zero (n : K) x GeoC23.U3a R3Th GeoC23.V3a R3Vpsi GeoC23.D3a GeoC23.R3_check hT hV
  exact peC_D3_ne n (peC_final (n : K) x _ _ GeoC23.D3_check hD)

end RK.ThmA.GeoEl
