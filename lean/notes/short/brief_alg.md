# Brief: part alg (standalone algebra of short_proofs.tex)

Files you own: `lean/RKShort/Algebra/Differentiation.lean`, `lean/RKShort/Algebra/Orth.lean`,
`lean/RKShort/Algebra/Order8.lean`, `lean/RKShort/Algebra/Order9.lean`,
`lean/RKShort/Algebra/AngReal.lean`, blueprint `lean/notes/short/alg_blueprint.md`.
Workstation copy `~/rk_short_alg`, helper prefix `alg_`. These files import only `RKShort.Poly`,
`RKBound.*` and Mathlib (not `RKShort.Defs`, which another agent is writing).

## Targets

1. **`lem:differentiation`** (TeX 803–820). Over any field `K`, with `D = Matrix.diagonal d` on a
   finite index type (use `Fin n`), a column `z`, rows `u v`. "For every P ∈ t²ℙ₂" means
   `P.natDegree ≤ 4 ∧ X^2 ∣ P`; `P(D)` is `Polynomial.aeval D P`; `u P(D) z` is
   `u ⬝ᵥ (aeval D P *ᵥ z)`; `uD = ξu` is `u ᵥ* D = ξ • u`; `v(D-χI) = ρu` is
   `v ᵥ* (D - χ • 1) = ρ • u`. Conclusion `κ = 0 ∧ ρ = 0`. Keep the hypothesis ξ ≠ 0 of the TeX even
   if unused (note it in the blueprint).
2. **Weighted orthogonality toolkit** (`Orth.lean`), needed for 3 and 4: the monic orthogonal
   polynomials for the weight `wt01 = t(1-t)`: `pi3 = T³ - (3/28)T`, `pi4 = T⁴ - (1/6)T² + 1/336`
   with `T = X - 1/2` (TeX 891–894); `OrthTo wt01 2 pi3`, `OrthTo wt01 3 pi4`; uniqueness: a monic
   cubic orthogonal to ℙ₂ for `wt01` equals `pi3` (use `RK.hankel_a`/Gram nondegeneracy via
   `ang (X * (1 - X) * f) = RK.Lmom 1 (X * f)` or a direct computation); `pi3.comp (1 - X) = -pi3`;
   π₃ and π₄ have no common root (in any field of char 0).
3. **Order-8 closing step** (`thm:eight`, TeX 770–794), as a polynomial statement over a field of
   characteristic 0: for `ξ ξ' : K`, if `(X - C ξ) * (X - C ξ') * (X - C ((1 + ξ')/2))` and
   `(X - C ξ) * (X - C ξ') * (X - C (ξ/2))` are both `OrthTo wt01 2`, then `False`. (In the TeX the
   two cubics are both π₃; then ξ = 1 + ξ', the root sum gives ξ' = 0, and π₃(0) ≠ 0.)
4. **Order-9 Step 3 algebra** (TeX 891–925), over a field of characteristic 0:
   (a) the "fact" (895–896): two monic quartics, both `OrthTo wt01 2`, both vanishing at ξ, are equal;
   (b) case a₇₆ = 0 (898–904): if `(X - 1) * (X - C ξ')^2 * (X - C ξ)` and
       `X * (X - C ξ)^2 * (X - C ξ')` are both `OrthTo wt01 2`, then `False`;
   (c) case c₆ = c₇ (906–925): if `(X - C ξ)(X - C ξ')(X - C z)(X - C ((1+ξ')/2))` and
       `(X - C ξ)(X - C ξ')(X - C z)(X - C (ξ/2))` are both `OrthTo wt01 2`, then `False`.
   Check every displayed equation of 912–925 as you go (the coefficient comparisons, the
   elimination to 168X²−49X+3 = 0 and 231X²−68X+1 = 0, X = −5, 4448 ≠ 0). If one is wrong, report it
   and use a correct route.
5. **`AngReal.lean`**: `RKShort.ang f = ∫ x in (0:ℝ)..1, f.eval x` for `f : ℝ[X]`, so that ⟨·⟩ is
   the TeX's integral over ℝ.

## Phases

1. Blueprint `alg_blueprint.md` (for each target: Lean statement, TeX lines, proof steps naming
   Mathlib lemmas you checked by grep, estimated lines; risks; how each statement matches the TeX) and a
   compiling skeleton of all five files (sorry only in proof bodies). Then **stop and report**
   (short message). The supervisor checks the statements before you continue.
2. After the go-ahead: proofs, then `#print axioms` for each public theorem (in a scratch file you
   delete afterwards), then the final report.
