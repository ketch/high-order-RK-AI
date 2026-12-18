# Brief: DIRK lower bounds in Lean (FINDINGS 58: 5q-15 for p = 2q >= 12, 5q-12 for p = 2q+1 >= 13)

Date: 2026-12-18. Assigned by the realization supervisor (user's request: Lean formalizations of further results).

First read `realization/prompts/agent_common_rules_2026-12-11.md` and follow it; then `lean/notes/short/COMMON.md` (build
and naming rules; prefix `dk_`), `realization/strategy_review/REVIEW.md` and `NEW_APPROACHES.md` (project rule).

## Sources

`writeup/proof/dirk_bounds.tex` (read-only; checked in `realization/checks/dirk_note/`), `realization/dirk/lower/NOTES.md`,
its independent check `realization/checks/dirk_lower/CHECK.md` (some exclusions confirmed by Groebner bases over Q), and
FINDINGS 58. The explicit analog is already in Lean: `lean/RKShort/` (from `writeup/proof/short_proofs.tex`;
`classical_higher_even`, `classical_higher_odd`, generalized tableaux `GTab`, `Sit`, `Higher.lean`). The superlinear
bound was just formalized in `lean/RKShort/Superlinear/` (blueprint `lean/notes/superlinear/blueprint.md`); a growth
bound is being formalized in `lean/RKShort/Growth/` by another agent (do not edit its files).

## Goal

Lean theorems, over every field of characteristic 0: a DIRK method (A lower triangular, any diagonal; state the
definition next to `RK.StrictLower`, e.g. `RK.LowerTri`) whose caterpillar conditions (or all rooted-tree conditions,
`RK.MHasOrder`) hold through order p has at least 5q-15 stages if p = 2q >= 12 and 5q-12 if p = 2q+1 >= 13, together
with the small-order values the TeX proves. Reuse RKShort's machinery wherever the explicit proof carries over; say
precisely where the diagonal changes the argument.

## Phases

1. Blueprint `lean/notes/dirk/blueprint.md` (each step of the TeX proof mapped to Lean statements; RKShort declarations
   reused; how to certify any exact computation, e.g. Groebner exclusions by `linear_combination` certificates; "Gaps in
   the source"; size estimate) and a compiling skeleton `lean/RKShort/Dirk/*.lean` with `sorry` proof bodies only. Report
   to the supervisor (SendMessage to "main", under 250 words) — an independent checker will review — and continue with
   phase 2 without waiting; statements are frozen only after the check, so keep a list of any statement you change.
2. Proofs, bottom-up, in your files only.

## Rules

* Files you own: `lean/notes/dirk/`, `lean/RKShort/Dirk/`. Do not edit other files.
* Workstation: `~/mk_lean_copy.sh ~/rk_short_main ~/rk_short_dk`; rsync only the repository's `lean/RKShort/`,
  `lean/RKBound/` and `lean/RKShort.lean` into it (not `lakefile.toml` / `lake-manifest.json`, which now require an
  external package you don't need). Build with `~/dh_lean/bin/check.sh` on the cores the supervisor assigned, memory
  cap 32 GB, `ulimit -v 134217728`.
* No `sorry` in definitions; no `axiom`, `native_decide`, `implemented_by`, `ofReduceBool`.
* Do not stage or commit anything.
* Deadline: run `date` now and then. By 03:30 (+03 local time) stop, add a Status section to the blueprint (proved,
  open, how to resume, remaining sorry count) and report in under 300 words with the file list.
