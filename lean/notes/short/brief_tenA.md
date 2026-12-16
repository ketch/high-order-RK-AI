# Brief: part tenA (round 5; item 22 of PLAN.md): thm:ten, Steps 1–4 and the theorem

Files you own: `lean/RKShort/TenSetup.lean` (Steps 1–4) and `lean/RKShort/Ten.lean` (thm:ten and its
corollaries); blueprint `lean/notes/short/tenA_blueprint.md`. Helper prefix `tenA_`.

You import rounds 1–4 (frozen; all proved) — in particular `Six` (`fourteen_count`, `six_eq_zero`),
`EndOpening`, `NineSetup` (the order-9 analogue of Step 1: `structure NineSetup`, `nine_setup`; reuse
its ideas, not its `n = 12` statements), `NineCases`, `Reflect`, `OpeningCor` (`five_stage_orth`),
`Algebra.AngReal` (`ang_eq_integral`) — and the shared, frozen `lean/RKShort/TenDefs.lean`
(supervisor): `tenSigma`, `tenTheta`, `tenN`, `tenE`, `tenM`, `TenGenericStatement`,
`TenExceptionalStatement`. Parts tenG and tenX prove `ten_generic : TenGenericStatement` and
`ten_exceptional : TenExceptionalStatement`, and tenX also `tenN_pos`, `tenE_pos` (over `ℝ`, all real
`ξ ξ'`: `0 < tenN ξ ξ'`, `0 < tenE ξ ξ'`), at the same time; use `sorry`'d stand-ins with prefix
`tenA_stand_` until the supervisor announces their names. Never edit files you do not own.

TeX: `writeup/proof/short_proofs.tex` 950–1066 (thm:ten); read 845–946 (order 9, lem:six,
eq:fourteen) first.

## Targets (state first; report the statements before proving)

1. **Steps 1–4 over any field of characteristic 0** (TeX 956–1032), for `T : GTab K n`,
   `hT : T.IsMinimal 10`, `n = 14`, and the hypothesis `tenE ξ ξ' ≠ 0` where Step 2 needs it (with
   `ξ = c₄`, `ξ' = c₁₀`): the conclusion of Steps 1–4 is that there are `α β` with
   `OrthTo wt01 2 (tenM α β ξ ξ' * (X - C ((1 + ξ') / 2)))`,
   `OrthTo wt01 2 (tenM α β ξ ξ' * (X - C (ξ / 2)))` (eq:quintics, the second via the reflection) and
   `(β - α) * tenN ξ ξ' = 2 * tenE ξ ξ'` (eq:ba). Choose the packaging (a structure like `NineSetup`
   for Steps 1–2 is fine) and the intermediate public lemmas (eq:noshort, `c₆ = c₇`, `c₈ = c₉`,
   `v A³ x = -E`, `v A² x = -N`, the supports of `V` and `X`). Check the constant factors (e.g.
   `(t − α)(t − β)(σ²)' ϑ` against `wt01 · M · (t − (1+ξ')/2)`), and that the reflection maps the data
   as the TeX says.
2. **`IsMinimal.ten`** (thm:ten over `ℝ`): `T : GTab ℝ n`, `T.IsMinimal 10 → 15 ≤ n`, from
   `fourteen` (n ≥ 14), Steps 1–4 for `n = 14` (with `tenE_pos`), and `ten_generic` /
   `ten_exceptional`. Corollaries `HasOrder.ten` and `classical_ten` over `ℝ`, as in `Count.lean`.

## Phases

1. Blueprint + compiling skeletons (sorry only in proof bodies), built with
   `~/dh_lean/bin/check.sh ~/rk_short_tenA RKShort.Ten <cores>` (a `lake build`). Then **stop and
   report** the statements (under 250 words) and wait for the go-ahead.
2. After the go-ahead: proofs, build, `#print axioms` of every public theorem (expect `sorryAx` from
   parts tenG/tenX while they are unfinished), final report (files, what is proved, axioms, gaps in
   the TeX, doubts; under 250 words).

Rules: `lean/notes/short/COMMON.md`. Workstation copy `~/rk_short_tenA`, cores given in your prompt.
