# Brief: superlinear lower bound in Lean (FINDINGS 50): blueprint, skeleton, then proofs

Date: 2026-12-18. Assigned by the realization supervisor (user's request: Lean formalizations of further results).

First read `realization/prompts/agent_common_rules_2026-12-11.md` and follow it; then `lean/notes/short/COMMON.md`
(build and naming rules; they apply here with prefix `sl_`), `realization/superlinear/PROOF.md` (Theorem 1 with the
improved bound j+1 <= delta^2 + 3 delta + 1, Corollary 2), its independent check
`realization/checks/superlinear/CHECK.md` (and `table.py`, `lib.py` there), the parts of
`writeup/proof/short_proofs.tex` it uses (generalized tableaux, E_k, F_k, lem:sep, the growth by two per degree;
read-only), and how `lean/RKShort/` already formalizes those (`classical_higher_even`, `classical_higher_odd`, the
generalized-tableau definitions, `lem:sep`, the dimension counts). Skim `realization/strategy_review/REVIEW.md` and
`NEW_APPROACHES.md` (project rule).

## Goal

A Lean proof, over every field of characteristic 0 (or over ℝ if that is much easier; say which), that a method of
order p (our `RK.MHasOrder`, hence caterpillar order) has at least (2/3)(q-3)^{3/2} - q/2 stages, q = floor(p/2) >= 3 —
or an equivalent integer form (e.g. via the recursion d_{j+2} >= d_j + delta_min(j) and a closed-form lower bound) that
implies superlinear growth: state also `∀ C, ∃ p0, ∀ p ≥ p0, every method of order p has more than C·p stages`.

## Phases

1. **Blueprint** `lean/notes/superlinear/blueprint.md`: every step of Theorem 1 and Corollary 2 mapped to Lean
   statements on top of RKShort's definitions (name each RKShort declaration reused), the new definitions (blocks cut by
   pivots, CA - AC = A^2 on a block, nilpotency, the integration argument), "Gaps in the source" if a line does not
   translate, and a size estimate. **Skeleton**: `lean/RKShort/Superlinear/*.lean` (or another new folder) with all
   statements and `sorry` proof bodies, compiling. Then report to the supervisor (SendMessage to "main", under 250
   words) — an independent checker will review the blueprint against PROOF.md — and **continue** with phase 2 without
   waiting; statements are frozen only after the check, so keep a list of any statement you change.
2. **Proofs**, bottom-up, in your files only.

## Rules

* Files you own: `lean/notes/superlinear/`, new Lean files in a new folder (e.g. `lean/RKShort/Superlinear/`). Do not edit
  existing Lean files or the TeX; if a change is needed, ask the supervisor.
* Workstation copy: `~/mk_lean_copy.sh ~/rk_short_main ~/rk_short_sl` (do not modify `~/rk_short_main`), then rsync the
  current repository `lean/` into it. Build with `~/dh_lean/bin/check.sh` on the cores the supervisor assigned, memory cap 24 GB,
  `ulimit -v 134217728`.
* No `sorry` in definitions; no `axiom`, `native_decide`, `implemented_by`, `ofReduceBool`.
* Do not stage or commit anything.
* Deadline: run `date` now and then. By 03:30 (+03 local time) stop, update the blueprint with the state (proved,
  open, how to resume) and report: under 300 words, with the file list and the number of remaining `sorry`s.
