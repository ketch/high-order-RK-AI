# Blueprint: part alg (standalone algebra of short_proofs.tex)

**Status (2026-12-16): phase 2 done.** All five files are proved without `sorry`; `lake build` of
`RKShort.Algebra.{Orth,Order8,Order9,Differentiation,AngReal}` succeeds; every public theorem depends
only on `propext`, `Classical.choice`, `Quot.sound`. Lines: Orth 261, Order9 130, Differentiation 101,
Order8 48, AngReal 32. See "Routes used" at the end for where the proofs differ from the plan below.

Brief: `brief_alg.md`. Files:
`RKShort/Algebra/{Differentiation,Orth,Order8,Order9,AngReal}.lean`. Helper prefix `alg_`.
Imports: `RKShort.Poly` (and Mathlib's `Integrals.Basic` in `AngReal`); `Order8`, `Order9` import
`Orth`. TeX line numbers refer to the working-tree `short_proofs.tex` of 2026-12-16 (1357 lines).

Notation: `ang` = ⟨·⟩, `wt01` = t(1-t), `OrthTo w k f` = ⟨w f r⟩ = 0 for all r of degree ≤ k
(`RKShort/Poly.lean`).

## Check of the TeX algebra (sympy, before writing Lean) [X]

* π₃ ⟂ ℙ₂ and π₄ ⟂ ℙ₃ for t(1-t); π₃ = (t-1/2)(t²-t+1/7); π₃(1-t) = -π₃(t); π₃(0) = -1/14;
  res(π₃, π₄) = 1/29042496; Bézout: (5880t³-8820t²+3724t-392)π₃ + (-5880t²+5880t-1134)π₄ = 1.
* ⟨t(1-t)·t²(1-t)²⟩ = 1/140 (TeX 904).
* Case c₆ = c₇ (TeX 912–925): with a = ξ', Z = z-1/2, X = a², R = aZ/2, the quartic in T = t-1/2
  equals ((T-a)²-1/4)(T-a/2)(T-Z) and its T³ coefficient matches λ = -(5a/2+Z). The three displayed
  coefficient equations are correct as polynomial identities (the T equation after multiplying by a;
  no division by a is needed). Eliminating R = (1/12-2X)/5 gives -(168X²-49X+3)/420 = 0 and
  (231X²-68X+1)/210 = 0. 231·(first) - 168·(second) = 105X + 525 (the TeX writes -105X-525 = 0,
  the same equation). 168·25 + 49·5 + 3 = 4448. All correct.
* Gröbner bases over ℚ of the three systems (order 8; order 9 case a₇₆ = 0; case c₆ = c₇) are [1],
  so the three Lean statements are true over every field of characteristic 0.

## Target 1: `lem:differentiation` (TeX 803–820) — `Differentiation.lean`

```lean
def DifferentiationStatement (K : Type*) [Field K] : Prop :=
  ∀ (n : ℕ) (d z u v : Fin n → K) (ξ κ χ ρ : K),
    u ᵥ* Matrix.diagonal d = ξ • u → ξ ≠ 0 →
    (∀ P : K[X], P.natDegree ≤ 4 → X ^ 2 ∣ P →
      u ⬝ᵥ (aeval (Matrix.diagonal d) P *ᵥ z) = P.eval ξ ∧
      v ⬝ᵥ (aeval (Matrix.diagonal d) P *ᵥ z) = κ * (derivative P).eval ξ) →
    v ᵥ* (Matrix.diagonal d - χ • (1 : Matrix (Fin n) (Fin n) K)) = ρ • u →
    κ = 0 ∧ ρ = 0
theorem differentiation (K : Type*) [Field K] : DifferentiationStatement K
```
Match with the TeX: D = diag(d); "P ∈ t²ℙ₂" = (deg ≤ 4 and t² ∣ P); P(D) = `aeval D P`; rows are
vectors acting by `ᵥ*`, `⬝ᵥ`. No characteristic assumption (the TeX's K is any field here).

Proof (≈ 80 lines):
1. For P of degree ≤ 3 with X² ∣ P: `v (D-χ) P(D) z` computed two ways. Left: `vecMul_vecMul`,
   `dotProduct_mulVec`, `aeval (D-χ)·P(D) = aeval D ((X - C χ) * P)`, hypothesis at `(X - C χ) * P`
   (degree ≤ 4, X² ∣) gives κ((XP)'(ξ) - χP'(ξ)) = κ(P(ξ) + (ξ-χ)P'(ξ)). Right: ρ u P(D) z = ρP(ξ).
2. P = X²(X - C ξ): κ(ξ-χ)ξ² = 0, so κ(ξ-χ) = 0 (uses ξ ≠ 0). P = X²: κ(ξ² + 2ξ(ξ-χ)) = ρξ²,
   so ρ = κ (uses ξ ≠ 0).
3. If κ ≠ 0: χ = ξ, so v(D-ξ) = κu. Then u(D-ξ) = 0 (from `u ᵥ* D = ξ • u`), so v(D-ξ)² = 0;
   entrywise (`vecMul_diagonal`, `diagonal` of `d i - ξ`): v_i(d_i-ξ)² = 0 ⇒ v_i(d_i-ξ) = 0, so
   κu = 0, u = 0. But P = X² gives u P(D) z = ξ² ≠ 0. Contradiction.
Mathlib (grepped): `Matrix.vecMul_diagonal`, `Matrix.dotProduct_mulVec`, `Matrix.vecMul_vecMul`,
`Matrix.vecMul_sub`, `Matrix.sub_mulVec`, `Matrix.diagonalAlgHom`, `Polynomial.aeval_algHom_apply`,
`Polynomial.derivative_mul`. Note: ξ ≠ 0 *is* used (steps 2 and 3), as in the TeX.

## Target 2: weighted orthogonality toolkit — `Orth.lean`

Definitions (no `sorry`): `pi3 = (X - C (1/2))^3 - C (3/28) * (X - C (1/2))`,
`pi4 = (X - C (1/2))^4 - C (1/6) * (X - C (1/2))^2 + C (1/336)` (TeX 891–894).
Statements (all `[CharZero K]` except the first four and the monic/degree facts):
* `alg_orthTo_iff w k f : OrthTo w k f ↔ ∀ j ≤ k, ang (w * f * X^j) = 0`
  (`Polynomial.as_sum_range'`, linearity of `ang`).
* `alg_ang_X_pow k : ang (X^k) = ((k:K)+1)⁻¹` (`Polynomial.lsum_apply`, `sum_monomial_index`, as
  `RK.pair_X_pow`).
* `alg_ang_wt01 f : ang (wt01 * f) = RK.Lmom 1 (X * f)` (both sides linear; on `X^k`:
  1/(k+2) - 1/(k+3) = `catMom 1 (k+1)`; `RK.Lmom_X_pow`).
* `alg_orth_low_eq_zero : f.natDegree ≤ k → OrthTo wt01 k f → f = 0` via `alg_ang_wt01` and
  `RK.hankel_a_Lmom 1 1 (k+1)`.
* `pi3_monic`, `pi3_natDegree = 3`, `pi4_monic`, `pi4_natDegree = 4` (any field; `Monic` of
  `(X - C a)^n` minus lower degree: `Monic.sub_of_left`, `natDegree_X_sub_C`).
* `pi3_eq_factor : pi3 = (X - C (1/2)) * (X^2 - X + C (1/7))` (TeX 776; `C_*` pushes, `ring`).
* `pi3_orth : OrthTo wt01 2 pi3`, `pi4_orth : OrthTo wt01 3 pi4`: `alg_orthTo_iff`, then expand into
  `C c * X^k` terms and evaluate with `alg_ang_X_pow`; `norm_num`.
* `pi3_unique : f.Monic → f.natDegree = 3 → OrthTo wt01 2 f → f = pi3`: f - pi3 has degree ≤ 2
  (`degree_sub_lt_left`, equal leading coefficients), is orthogonal (linearity), so it is 0.
* `quartic_eq_pi4_add : f.Monic → f.natDegree = 4 → OrthTo wt01 2 f → ∃ c, f = pi4 + C c * pi3`:
  c = coeff (f - pi4) 3; then f - pi4 - C c * pi3 has degree ≤ 2 and is orthogonal.
* `pi3_comp_one_sub : pi3.comp (1 - X) = -pi3` (TeX 786; `comp` simp lemmas, `ring`).
* `pi3_pi4_no_common_root x : ¬ (pi3.eval x = 0 ∧ pi4.eval x = 0)` (TeX 894; the Bézout identity
  above, evaluated at x).
Estimate ≈ 250 lines. Risk: normalizing `ang (wt01 * f * X^j)` for explicit f; plan: a lemma
`alg_ang_C_mul_X_pow : ang (C c * X^k) = c / (k+1)`, rewrite each product into a sum of such terms
by `simp only [C_add, C_mul, ...]` + `ring_nf`, or compare coefficients. Uniqueness uses the Gram
nondegeneracy already in `RK.hankel_a`, so no positivity is needed (char 0 suffices).

## Target 3: order-8 closing step (`thm:eight`, TeX 770–794) — `Order8.lean`

```lean
def Order8ClosingStatement (K : Type*) [Field K] [CharZero K] : Prop :=
  ∀ ξ ξ' : K,
    OrthTo wt01 2 ((X - C ξ) * (X - C ξ') * (X - C ((1 + ξ') / 2))) →
    OrthTo wt01 2 ((X - C ξ) * (X - C ξ') * (X - C (ξ / 2))) → False
theorem order8_closing (K : Type*) [Field K] [CharZero K] : Order8ClosingStatement K
```
Match: the first cubic is the one of TeX 776–781 (from ω = -4(1-t)(t-ξ')(t-(1+ξ')/2) and the five-stage
orthogonality); the second is TeX 789 (the reflected factorization, already transformed by
π₃(1-t) = -π₃(t)). The Lean statement takes both cubics as hypotheses; the derivation of these
hypotheses from the tableau (lem:opening, cor:g, cor:five-stage-orthogonality, lem:reflection) is
item 16 of PLAN.md, not this part.
Proof (≈ 50 lines), as in the TeX: both cubics are monic of degree 3 → both `= pi3` (`pi3_unique`);
cancel `(X - C ξ) * (X - C ξ')` (`mul_left_cancel₀`, `X_sub_C_ne_zero`) → `C ((1+ξ')/2) = C (ξ/2)`
→ ξ = 1 + ξ'; compare X² coefficients (or evaluate at 0, 1, 2) of `pi3` with the roots
ξ, ξ', ξ/2 → ξ' = 0; then `eval 0 pi3 = -1/14 ≠ 0` but the factorization vanishes at ξ' = 0.

## Target 4: order-9 Step 3 algebra (TeX 891–925) — `Order9.lean`

```lean
def QuarticFactStatement (K) [Field K] [CharZero K] : Prop :=
  ∀ (f g : K[X]) (ξ : K), f.Monic → f.natDegree = 4 → g.Monic → g.natDegree = 4 →
    OrthTo wt01 2 f → OrthTo wt01 2 g → f.eval ξ = 0 → g.eval ξ = 0 → f = g
def Order9CaseA76Statement (K) [Field K] [CharZero K] : Prop :=
  ∀ ξ ξ' : K, OrthTo wt01 2 ((X - 1) * (X - C ξ') ^ 2 * (X - C ξ)) →
    OrthTo wt01 2 (X * (X - C ξ) ^ 2 * (X - C ξ')) → False
def Order9CaseC67Statement (K) [Field K] [CharZero K] : Prop :=
  ∀ ξ ξ' z : K,
    OrthTo wt01 2 ((X - C ξ) * (X - C ξ') * (X - C z) * (X - C ((1 + ξ') / 2))) →
    OrthTo wt01 2 ((X - C ξ) * (X - C ξ') * (X - C z) * (X - C (ξ / 2))) → False
theorem quartic_fact, order9_case_a76, order9_case_c67 (K) [Field K] [CharZero K] : …
```
Match: (a) is the italic "fact" of TeX 895–896 verbatim; (b) the two quartics of TeX 901 (written
with (t-1) as in the TeX); (c) the two quartics of TeX 909–911. As for order 8, the tableau
arguments that produce these hypotheses are item 18 of PLAN.md.
Proofs, following the TeX:
* (a) ≈ 30 lines: `quartic_eq_pi4_add` twice; if c ≠ c', subtracting the evaluations at ξ gives
  π₃(ξ) = 0 and then π₄(ξ) = 0, contradicting `pi3_pi4_no_common_root`; so c = c' and f = g.
* (b) ≈ 40 lines: (a) gives equality; cancel `(X - C ξ) * (X - C ξ')` → (X-1)(X-ξ') = X(X-ξ);
  coefficients → ξ' = 0, ξ = 1; then `ang (wt01 * (X^2 * (1-X)^2) * 1) = 1/140 ≠ 0` contradicts
  orthogonality with r = 1.
* (c) ≈ 80 lines: (a) gives equality, cancel → ξ = 1 + ξ'. With a = ξ', Z = z - 1/2, `quartic_eq_pi4_add`
  gives the quartic = π₄ + λπ₃; the T³ coefficient gives λ = -(5a/2+Z); then the three displayed
  equations in R = aZ/2, X = a² (as `have`s, each by coefficient comparison and `linear_combination`),
  then 168X²-49X+3 = 0, 231X²-68X+1 = 0, 105X+525 = 0, X = -5, and 4448 = 0, false in char 0
  (`norm_num`). Coefficient extraction: evaluate the polynomial identity at enough points, or
  `Polynomial.ext_iff` after writing both sides as `∑ C cᵢ * X^i`.
Fallback if the coefficient bookkeeping is heavy: derive the six orthogonality equations directly
(`alg_orthTo_iff`, r = 1, X, X² for both quartics) and close with a `linear_combination` certificate
from a Gröbner computation (the systems have basis [1]); this would be reported as a deviation from
the TeX route.

## Target 5: `AngReal.lean`

`theorem ang_eq_integral (f : ℝ[X]) : ang f = ∫ x in (0:ℝ)..1, f.eval x`.
Proof (≈ 30 lines): `Polynomial.induction_on'`; additivity: `map_add`, `intervalIntegral.integral_add`
with `Continuous.intervalIntegrable` (`Polynomial.continuous`); monomial `monomial n c`:
`eval = c * x^n`, `intervalIntegral.integral_const_mul`, `integral_pow` (gives (1 - 0)/(n+1)).

## Gaps in the TeX

None found so far. Remarks (not errors):
* TeX 814–818 (proof of lem:differentiation): the last step ("Jordan chain of length two") also needs
  u ≠ 0; it follows from u P(D) z = P(ξ) with P = t² and ξ ≠ 0. The Lean proof makes this explicit.
* TeX 919: "-105X - 525 = 0" is 231·(first) − 168·(second) up to sign; correct.

## Estimates and risks

Total ≈ 550 lines. Main risk: polynomial normal forms for `ang` of explicit products with symbolic
roots (Targets 2–4). Mitigation: one evaluation lemma for `ang (C c * X^k)`, and reduction of every
orthogonality hypothesis to three scalar equations via `alg_orthTo_iff`.

## Routes used (phase 2), and departures from the plan above

* **Coefficient form.** A polynomial of degree ≤ 4 is written `alg_q e0 e1 e2 e3 e4 = ∑ C eᵢ Xⁱ`
  (`alg_eq_q`); `alg_ang_q` computes ⟨t(1-t) q tʲ⟩, and `alg_orth2_eqs` turns `OrthTo wt01 2 q` into
  three linear equations in the eᵢ. The products of linear factors are expanded by
  `alg_cubic_roots_q`, `alg_quartic_roots_q`.
* **Uniqueness without `RK.hankel_a`.** `alg_orth_low_eq_zero` is proved only for k = 2, by solving
  the 3×3 linear system explicitly (`linear_combination`), not through `RK.Lmom`/`RK.hankel_a`.
  The planned helper `alg_ang_wt01` was dropped.
* **Order 8.** Instead of rewriting both cubics as `pi3` and cancelling common polynomial factors,
  the proof reads off the coefficients that the orthogonality equations force (the same as
  comparing with π₃): both root sums are 3/2 and the first root product is 1/14; then ξ = 1 + ξ',
  ξ' = 0, and 0 = 1/14. Mathematically this is the TeX argument written in coefficients.
* **Order 9.** As in the TeX: `quartic_fact` (via `quartic_eq_pi4_add` and the Bézout identity
  for π₃, π₄) gives the equality of the two quartics; the common factors are cancelled in `K[X]`
  (`mul_right_cancel₀`, `mul_left_cancel₀`) and evaluated at 0 (and 1). Case a₇₆ = 0 ends with
  ⟨t(1-t)·t²(1-t)²⟩ = 1/140 ≠ 0. Case c₆ = c₇ derives the three displayed equations of TeX
  914–917 (each a `linear_combination` of the orthogonality equations, the T-equation times a),
  then 168X²−49X+3 = 0, 231X²−68X+1 = 0, X + 5 = 0 and 4448 = 0, as in the TeX. The coefficients of
  these combinations were found with sympy; Lean checks each one.
* **`lem:differentiation`.** As planned. The TeX's last step ("Jordan chain") is done entrywise:
  v_i(d_i−ξ)² = 0 forces κu_i = 0, so u = 0, contradicting u P(D) z = ξ² for P = t².
