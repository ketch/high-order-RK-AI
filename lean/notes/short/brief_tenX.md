# Brief: part tenX (round 5; item 21 of PLAN.md, part): thm:ten Step 6 and the positivity of N, E

Files you own: `lean/RKShort/Algebra/TenExceptional.lean` (split if it grows), blueprint
`lean/notes/short/tenX_blueprint.md`. Helper prefix `tenX_`.

You import `RKShort.Algebra.{Orth,AngReal}` (round 1: `OrthTo`, `wt01`, `alg_*` helpers,
`ang_eq_integral`) and the shared, frozen `lean/RKShort/TenDefs.lean` (supervisor): `tenSigma`,
`tenTheta`, `tenN`, `tenE`, `tenM`, `TenExceptionalStatement`. Never edit files you do not own.

TeX: `writeup/proof/short_proofs.tex` 964–967 (N, E > 0) and 1052–1066 (Step 6); read 950–1051 for
context.

## Targets (state first; parts tenA and tenG use 1 and 2 at the same time)

1. `tenN_pos (ξ ξ' : ℝ) : 0 < tenN ξ ξ'` and `tenE_pos (ξ ξ' : ℝ) : 0 < tenE ξ ξ'` (TeX 964–967:
   `σ²`, `ϑ²`, `J ϑ²` are nonnegative on `[0, 1]` and vanish at finitely many points; use
   `ang_eq_integral` and positivity of the integral of a continuous nonnegative function that is not
   identically zero). Also the closed forms used in Step 6 (TeX 1059: for `ξ = 1 + ξ'`,
   `N = (21q² − 6q + 1)/630`, `E = (10q² − 5q + 1)/1800`, `q = ξ'²`) as lemmas over any field of
   characteristic 0 (`ring`/`simp` on `ang` of explicit polynomials).
2. `ten_exceptional : TenExceptionalStatement` (as defined in `TenDefs.lean`; frozen). Route (TeX
   1052–1066): the three orthogonality equations in `y = 2t − 1` (or directly in `t`), the case
   `m = 0`, the solution `r = (9q − 1)/D`, `D = 168q² − 49q + 3`, the cubic `126q³ − 138q² + 51q − 5`,
   its real root in `(0.15, 0.16)`, and the bound contradiction. Supervisor check (sympy, in the
   variable `t`): at the real roots of the system, `(β − α)²` would be `0.647…` but `(2E/N)²` is
   `0.332…`; at `m = 0` they are `1/3` and `0.49`. Note that `TenExceptionalStatement` gives
   `(β − α) N = 2E` (not only the square), and `α, β` real.

## Phases

1. Blueprint + compiling skeleton (sorry only in proof bodies), built with
   `~/dh_lean/bin/check.sh ~/rk_short_tenX RKShort.Algebra.TenExceptional <cores>`. Report the
   statements of target 1 quickly (others wait for them), then **stop and report** all (under 250
   words) and wait for the go-ahead.
2. After the go-ahead: proofs, build, `#print axioms`, final report (under 250 words).

Rules: `lean/notes/short/COMMON.md`. Workstation copy `~/rk_short_tenX`, cores given in your prompt.
