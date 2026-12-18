# Brief: blueprint for the lower bounds 5q-9 / 6q-19 / 6q-18 in Lean (FINDINGS 153, 160, 163)

Date: 2026-12-18. Assigned by the realization supervisor (user's request: Lean formalizations of further results).

First read `realization/prompts/agent_common_rules_2026-12-11.md` and follow it; then `lean/notes/short/COMMON.md` (build
and naming rules; prefix `gr_`), `realization/strategy_review/REVIEW.md` and `NEW_APPROACHES.md` (project rule).

## Situation

Lean already has (library `RKShort`, from `writeup/proof/short_proofs.tex`): the bounds 5q-11 (p = 2q >= 12) and 5q-8
(p = 2q+1 >= 11), `classical_higher_even`, `classical_higher_odd`. Another agent is formalizing the superlinear bound of
FINDINGS 50 in `lean/RKShort/Superlinear/` (blueprint `lean/notes/superlinear/blueprint.md`, checked); reuse its
definitions where they fit, but do not edit its files. The stronger hand-proved bounds for orders 18-31 are:
FINDINGS 153 (35 at order 18, 5q-9 / 5q-6; `realization/growth9b/NOTES.md`, parts of `growth9/NOTES.md`),
FINDINGS 160 (6q-19 / 6q-16; `realization/growth10/NOTES.md`), FINDINGS 163 (6q-18 / 6q-14 or 6q-15;
`realization/growth12/NOTES.md`), with their checks under `realization/checks/` (find them via FINDINGS).

## Goal for this session (blueprint only; no proofs unless the blueprint is done early)

1. `lean/notes/growth/blueprint.md`: the dependency graph of the lemmas behind FINDINGS 153, 160, 163 (which growth9/9b/
   10/11/12 lemmas are needed for which bound), each lemma restated precisely in the setting of RKShort's generalized
   tableaux (name the RKShort / Superlinear declarations reused), where each proof uses a computer count or an exact
   computation (and how to certify that in Lean: `decide +kernel` on a finite table, etc.), "Gaps in the source" for
   anything that does not translate, and a size estimate per lemma. Recommend which bound to formalize first (the best
   ratio of strength to size).
2. If time remains: a compiling skeleton `lean/RKShort/Growth/*.lean` of the recommended part, statements with `sorry`
   proof bodies only.

## Rules

* Files you own: `lean/notes/growth/`, `lean/RKShort/Growth/`. Do not edit other files.
* Workstation (only if you compile): `~/mk_lean_copy.sh ~/rk_short_main ~/rk_short_gr`, rsync the repository `lean/`
  into it, build with `~/dh_lean/bin/check.sh` on the cores the supervisor assigned, memory cap 24 GB.
* Do not stage or commit anything.
* Deadline: run `date` now and then. By 03:30 (+03 local time) stop and report in under 300 words (recommendation,
  size estimate, gaps found, file list).
