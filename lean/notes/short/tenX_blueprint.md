# Blueprint: part tenX (round 5): `N, E > 0` and Step 6 of `thm:ten`

**Status (2026-12-16): phase 2 done.** Statements accepted and frozen by the supervisor. All proved
without `sorry`; `lake build RKShort.Algebra.TenExceptional` succeeds; every public theorem
(`tenN_eq`, `tenE_eq`, `tenN_exc`, `tenE_exc`, `tenN_pos`, `tenE_pos`, `ten_exceptional`) depends
only on `propext`, `Classical.choice`, `Quot.sound`. See "Routes used" at the end.

Brief: `brief_tenX.md`. File: `RKShort/Algebra/TenExceptional.lean`. Helper prefix `tenX_`.
Imports: `RKShort.TenDefs` (which imports `RKShort.Algebra.Orth`). TeX line numbers refer to the
working-tree `short_proofs.tex` of 2026-12-16.

Notation: `ang` = ⟨·⟩, `wt01` = t(1-t), `OrthTo w k f` (`Poly.lean`); `tenSigma ξ' = σ = (1-t)(t-ξ')`,
`tenTheta ξ = ϑ = t(t-ξ)`, `tenN ξ ξ' = N = ⟨σ²ϑ²⟩`, `tenE ξ ξ' = E = ⟨σ² J(ϑ²)⟩`,
`tenM α β ξ ξ' = M = (t-α)(t-β)(t-ξ)(t-ξ')` (`TenDefs.lean`). Below, `m = ξ'`, `q = m²`,
`N' = 21q² - 6q + 1`, `E' = 10q² - 5q + 1`, `D = 168q² - 49q + 3`.

## Public statements

```lean
theorem tenN_eq [CharZero K] (ξ ξ' : K) :
    tenN ξ ξ' = (42ξ²ξ'² - 42ξ²ξ' + 12ξ² - 42ξξ'² + 48ξξ' - 15ξ + 12ξ'² - 15ξ' + 5) / 1260
theorem tenE_eq [CharZero K] (ξ ξ' : K) :
    tenE ξ ξ' = (70ξ²ξ'² - 80ξ²ξ' + 25ξ² - 60ξξ'² + 75ξξ' - 25ξ + 15ξ'² - 20ξ' + 7) / 12600
theorem tenN_exc [CharZero K] (ξ' : K) : tenN (1 + ξ') ξ' = (21 (ξ'²)² - 6 ξ'² + 1) / 630
theorem tenE_exc [CharZero K] (ξ' : K) : tenE (1 + ξ') ξ' = (10 (ξ'²)² - 5 ξ'² + 1) / 1800
theorem tenN_pos (ξ ξ' : ℝ) : 0 < tenN ξ ξ'
theorem tenE_pos (ξ ξ' : ℝ) : 0 < tenE ξ ξ'
theorem ten_exceptional : TenExceptionalStatement
```
(`K` a field; the exact Lean text is in the file.) `tenN_eq`, `tenE_eq` are not asked for by the brief;
they are the first step of everything else and may help part tenG (interval bounds on N, E).

## Check of the TeX algebra (sympy, before writing Lean) [X]

* The closed forms `tenN_eq`, `tenE_eq` (from ⟨tᵏ⟩ = 1/(k+1), J tᵏ = tᵏ⁺¹/(k+1)); at ξ = 1 + m,
  ξ' = m they reduce to N'/630 and E'/1800 (TeX 1058).
* Step 6 equations. Let e_j = 840 ⟨t(1-t) M (t - (1+m)/2) tʲ⟩ (j = 0, 1, 2) with M written through
  σ₁ = α+β, σ₂ = αβ, and S = 2σ₁ - 2 = (2α-1)+(2β-1), r = (2α-1)(2β-1) (the TeX's s, r). The three
  TeX equations (TeX 1053–1057), T1, T2, T3, are T1 = -2e₀, T2 = -6e₀ + 12e₁, T3 = -6e₀ + 24e₁ - 24e₂.
  So they are correct, and equivalent to orthogonality to ℙ₂.
* eq:disc (TeX 1060): with S² - 4r = 4(β-α)², 630N = N', 1800E = E', eq:ba (β-α)N = 2E gives
  25 (S² - 4r) N'² = 49 E'², i.e. S² - 4r = (7R/5)², R = E'/N'. Correct.
* m = 0: T1 gives S = 0, T2 gives r = -1/3; S² - 4r = 4/3, (7/5)² = 49/25. Correct.
* m ≠ 0: (18m²-1)T1 - (14m²-1)T3 = 2m(Dr - 9q + 1), so Dr = 9q - 1 (needs m ≠ 0, which holds).
  The determinant of T1, T3 as a linear system in (r, S) is 2mD. The lex Gröbner basis of
  {T1, T2, T3} (S > r > m) contains m³(126q³ - 138q² + 51q - 5), so the cubic follows. Correct.
* The cubic's derivative 378q² - 276q + 51 has discriminant -936 < 0: increasing. Real root
  0.151655…; cubic(0.15) = -119/4000 < 0 < cubic(0.16) = 2239/15625.
* On [0.15, 0.16]: 9q - 1 ≥ 0.35; D(0.15) = -57/100, D(0.16) = -337/625 and D is increasing there
  (vertex at 49/336 < 0.15), so -0.57 ≤ D < 0; r = (9q-1)/D ≤ -0.35/0.57 < -0.61.
  N' ≥ 0.5725 and E' ≤ 0.475 there, so R < 0.83, and r ≥ -(7R/5)²/4 > -0.34. All TeX numbers correct.
* Supervisor's numbers reproduced: at m = 0, (β-α)² = 1/3 and (2E/N)² = 0.49.

## Proof plan

### `tenN_eq`, `tenE_eq`, `tenN_exc`, `tenE_exc` (any field of characteristic 0)
Expand the integrand as `∑ C cₖ * X^k` (k ≤ 8 for N; for E first `RK.polyJ (ϑ²)` =
`C (1/5) X⁵ - C (ξ/2)·… ` by `RK.polyJ_X_pow`/`polyJ_monomial` and linearity, then the product,
k ≤ 9), by `simp only [map_*]; ring` as in `alg_quartic_roots_q`; then
`simp only [map_add, map_sub, alg_ang_C_mul_X_pow]; push_cast; field_simp; ring`.
`tenN_exc`/`tenE_exc`: rewrite with `tenN_eq`/`tenE_eq`, then `ring`.

### `tenN_pos`, `tenE_pos` (algebraic, no integrals)
The TeX argues by positivity of the integrand (TeX 968). A shorter route in Lean, with the same
statement, uses the closed forms and sums of squares [X, identities checked in sympy]:
* With a = ξ + ξ', b = ξξ': 1260 N = 42b² - 42ab + 12a² + 24b - 15a + 5
  = 42(b - a/2 + 2/7)² + (3/2)(a - 1)² + 1/14 > 0. (`nlinarith`/`linear_combination` on the
  explicit identity, then `positivity`.)
* 12600 E = A ξ² + B ξ + C with A = 70ξ'² - 80ξ'+25, B = -60ξ'² + 75ξ' - 25, C = 15ξ'² - 20ξ' + 7.
  A > 0 (discriminant 6400 - 7000 < 0), and 4AC - B² = 5(120ξ'⁴ - 280ξ'³ + 247ξ'² - 98ξ' + 15),
  with 120ξ'⁴ - … + 15 = 120(ξ'² - (7/6)ξ' + 8/25)² + (positive definite quadratic in ξ')
  [the remainder 6.87ξ'² - 8.4ξ' + 2.71 has negative discriminant; exact rationals in phase 2].
  Then 4A·(12600 E) = (2Aξ + B)² + (4AC - B²) > 0 and A > 0 give E > 0.
If the supervisor prefers the TeX's integral argument (`ang_eq_integral` and
`intervalIntegral.integral_lt_integral_of_continuousOn_of_le_of_exists_lt` with 0 below), that is a
fallback; it needs nonnegativity of `J(ϑ²)(t) = t³(t²/5 - ξt/2 + ξ²/3)` on [0, 1] and a point of
positivity avoiding ξ, ξ'.

### `ten_exceptional`
1. Helper `tenX_ang_quintic`: for f = ∑_{k ≤ 5} C eₖ Xᵏ, ⟨t(1-t) f tʲ⟩ = ∑ eₖ (1/(j+k+2) - 1/(j+k+3))
   (as `alg_ang_q`, one degree higher). With `alg_orthTo_iff` this turns the hypothesis into three
   linear equations e₀ = e₁ = e₂ = 0 in α, β, m.
2. Define S, r as above; derive T1, T2, T3 by `linear_combination` from e₀, e₁, e₂.
3. From eq:ba and `tenN_exc`, `tenE_exc`: 25(S² - 4r)N'² = 49E'² (`linear_combination` of the
   square of eq:ba).
4. Helper `tenX_core (m S r : ℝ)`: T1, T2, T3, 25(S² - 4r)N'² = 49E'² ⊢ False.
   * m = 0: T1, T2 give S = 0, r = -1/3, and N' = E' = 1, so 100/3 = 49, false. (The inequality
     -100 r N'² ≤ 49 E'² alone does not suffice here: 100/3 ≤ 49.)
   * m ≠ 0, using only -100 r N'² ≤ 49 E'² (from S² ≥ 0): Dr = 9q - 1 (cancel 2m), the cubic (cancel m³; cofactors from sympy), then
     0.15 < q < 0.16 (monotonicity: cubic(q) - cubic(a) = (q - a)(positive)), D < 0 there, and
     multiplying -100 r N'² ≤ 49 E'² by -D > 0: 100(9q - 1)N'² + 49E'²D ≤ 0, while on [0.15, 0.16]
     100(9q-1)N'² ≥ 100·0.35·0.5725² > 11.4 and 49E'²D ≥ -49·0.475²·0.57 > -6.31. `nlinarith` with
     these intermediate bounds as separate `have`s.

## Gaps in the TeX
None found (all statements of TeX 964–968 and 1052–1066 checked above). Minor: TeX 1066 "the
equations imply Dr = 9q - 1" uses m ≠ 0 (cancelling 2m); this holds in that case.

## Routes used (phase 2)

* **`tenN_pos`, `tenE_pos` replace the TeX's integrand argument (TeX 964–968)** by the algebraic
  sum-of-squares route above (closed forms `tenN_eq`, `tenE_eq`, then `nlinarith` with the hints
  `(ξξ' - (ξ+ξ')/2 + 2/7)²`, `(ξ+ξ'-1)²` for N, and `A > 0`, `Q > 0`,
  `4A(12600E) = (2Aξ + B)² + 5Q` for E). No integrals; `ang_eq_integral` is not used, and
  `RKShort.Algebra.AngReal` is not imported.
* Closed forms: helpers `tenX_ang_sig` (`⟨σ² u tᵏ⟩` for general k) and `tenX_polyJ_C_mul_X_pow`,
  with `tenX_theta_sq`; then `push_cast; field_simp; ring`.
* Step 6: helpers `tenX_ang_wt` (`⟨t(1-t) u tᵏ tʲ⟩`), `tenX_quintic_expand` (monic quintic from its
  roots), `tenX_core` (T1–T3 and eq:disc ⊢ False; the case split m = 0 / m ≠ 0), `tenX_final`
  (on q = m²: root of the cubic in (3/20, 4/25) by monotonicity, then the bounds of TeX 1066 in the
  product form 100(9q-1)N'² ≤ 49(-D)E'², with N' ≥ 229/400, E' ≤ 19/40, -D ≤ 57/100,
  9q - 1 ≥ 7/20). The cubic comes from the explicit cofactors (sympy)
  m³·cubic = -3(147m⁶-168m⁴+44m²-1)/28·T1 - m(168m⁴-49m²+3)/14·T2 + 3(245m⁶-126m⁴+28m²-1)/28·T3.
