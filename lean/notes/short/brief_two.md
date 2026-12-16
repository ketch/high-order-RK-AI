# Brief: part two (round 5; item 20 of PLAN.md, part): lem:onestep and lem:two

Files you own: `lean/RKShort/OneStep.lean` and `lean/RKShort/Two.lean` (split further if a file grows
past about 700 lines), blueprint `lean/notes/short/two_blueprint.md`. Helper prefix `two_`.

You import rounds 1–4 (frozen; all proved) — in particular `RKShort.Algebra.Differentiation`
(`differentiation : DifferentiationStatement K`, lem:differentiation), `RKShort.Opening` (Steps 1–4 of
lem:opening are the model for Steps 1–4 here; reuse its helper ideas, not its statements),
`RKBound.P2.Hankel` / `RKBound.Gen.Hankel` (Gram nondegeneracy for weights `t^a (1-t)^ν`) — and the
shared, frozen `lean/RKShort/Situation.lean` (supervisor): `structure Sit K n` (fields: `A d z F p
s0`, `strictLower`, `F_mono`, `A_mem`, `D_mem`, `resid`, `delta`, `F_irrel`, facts (a)–(d) as
`col_eig`, `row_eig`, `pow_notMem`, `annih`, and `growth`), `restrFrom`, `relAnn`. Read it first.
Never edit it or any file you do not own. Your lemmas are about an arbitrary `S : Sit K n`; you do
not need the constructions of the situations (parts sit, sit2 do those).

TeX: `writeup/proof/short_proofs.tex` 1151–1316 (situations, facts, lem:onestep 1183–1197, lem:two
1199–1316). Read 666–720 (lem:opening) first: Steps 1–4 there are the template.

## Targets (state first; report the statements before proving)

1. `Sit.onestep` (lem:onestep): `S : Sit K n`, `[CharZero K]` if needed, `2 ≤ k`, `k + 2 ≤ S.p`,
   `S.F k ≠ ⊥`, `finrank K (S.F (k+1)) = finrank K (S.F k) + 1` ⊢ `F_k` restricts isomorphically to
   the first `dim F_k` relevant stages (indices `S.s0, …, S.s0 + dim F_k - 1`), and `F_{k+1}` to the
   first `dim F_k + 1`. Choose a precise form (e.g. the restriction map is injective and surjective
   onto functions on those indices, or: every assignment there is attained by exactly one column),
   and say why. Include the pivot facts you need as public lemmas if natural.
2. `Sit.two` (lem:two): `S : Sit K n`, `[CharZero K]`, `5 ≤ k`, `k + 5 ≤ S.p` ⊢
   `finrank K (S.F k) + 2 ≤ finrank K (S.F (k + 1))`.

The proof of lem:two has five steps (TeX 1203–1316): the four rows `r_1..r_4`, eq:ladder, eq:shift,
eq:rec, eq:quad (a polynomial identity in `j` of degree ≤ 2 evaluated at `j = 3, 4, 5`), eq:three,
and Step 5 with lem:differentiation and the nondegenerate pairing with weight `s²(1-s)²` on `ℙ₁`
(needs `k ≥ 5`). Plan one lemma per step. Check the TeX's algebra as you go (sympy is fine).

## Phases

1. Blueprint + compiling skeletons (sorry only in proof bodies), built with
   `~/dh_lean/bin/check.sh ~/rk_short_two RKShort.Two <cores>` (a `lake build`). Then **stop and
   report** the statements (under 250 words) and wait for the go-ahead.
2. After the go-ahead: proofs, build, `#print axioms` of every public theorem, final report (files,
   what is proved, axioms, gaps in the TeX, doubts; under 250 words).

Rules: `lean/notes/short/COMMON.md`. Workstation copy `~/rk_short_two`, cores given in your prompt.
