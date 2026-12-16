# Brief: part tenG (round 5; item 21 of PLAN.md, part): thm:ten Step 5 (the generic case)

Files you own: `lean/RKShort/Algebra/TenGeneric.lean` (split if it grows), blueprint
`lean/notes/short/tenG_blueprint.md`. Helper prefix `tenG_`.

You import `RKShort.Algebra.{Orth,Order8,Order9,AngReal}` (round 1: `pi3`, `pi4`, `pi4_orth`,
`OrthTo`, `wt01`, `alg_*` helpers, `ang_eq_integral`), Mathlib's Galois theory, and the shared,
frozen `lean/RKShort/TenDefs.lean` (supervisor): `tenSigma`, `tenTheta`, `tenN`, `tenE`, `tenM`,
`TenGenericStatement`. Part tenX proves `tenN_pos`, `tenE_pos` (`0 < tenN ξ ξ'`, `0 < tenE ξ ξ'` for all
real `ξ ξ'`) at the same time in `lean/RKShort/Algebra/TenExceptional.lean`; use `sorry`'d stand-ins
with prefix `tenG_stand_` until the supervisor announces them. Never edit files you do not own.

TeX: `writeup/proof/short_proofs.tex` 1034–1050 (Step 5); read 950–1033 for context.

## Target

`ten_generic : TenGenericStatement` (as defined in `TenDefs.lean`; the statement is frozen). Route
(TeX 1034–1050): the difference of the two quintics is `((ξ − 1 − ξ')/2) · M`, so `M ⊥ ℙ₂` for
`t(1-t)`; with `M(t − c) ⊥ ℙ₂` also `tM ⊥ ℙ₂`, so `M ⊥ ℙ₃` and `M = pi4` (monic of degree 4);
so `{α, β, ξ, ξ'}` are the roots of `pi4`. Then the Galois argument: `21y⁴ − 14y² + 1` (y = 2t − 1)
is irreducible over `ℚ` (its reciprocal is Eisenstein at 7); its Galois group acts transitively on the
roots; an automorphism `τ` sending `β` to the smallest root gives
`(τβ − τα) N(τξ, τξ') = 2 E(τξ, τξ')` with the left side negative and the right side positive.

This step is the hardest of the round for Lean. Before committing to the Galois route, look for a
cheaper one that is still a proof, for example: the product over the 24 orderings of
`(β − α) N(ξ, ξ') − 2 E(ξ, ξ')` is a symmetric function of the roots, hence rational, and nonzero
would imply each factor is nonzero — but computing it exactly may be heavy; or a direct argument on
the 24 assignments with interval bounds on the four real roots (each root of `pi4` lies in an
explicit rational interval; `(β − α) N − 2E` has fixed sign on each box if the boxes are fine enough,
which `norm_num`/`nlinarith` can check). Choose the route with the best chance; explain the choice in
the blueprint; report it in phase 1. Numerically, the smallest value of `|(β − α) N − 2E|` over the 24
orderings is about `1.6·10⁻⁵` (supervisor, sympy), so interval bounds must be tight.

## Phases

1. Blueprint (with the chosen route) + compiling skeleton (sorry only in proof bodies), built with
   `~/dh_lean/bin/check.sh ~/rk_short_tenG RKShort.Algebra.TenGeneric <cores>`. Then **stop and
   report** (under 250 words) and wait for the go-ahead.
2. After the go-ahead: proofs, build, `#print axioms`, final report (under 250 words).

Rules: `lean/notes/short/COMMON.md`. Workstation copy `~/rk_short_tenG`, cores given in your prompt.
