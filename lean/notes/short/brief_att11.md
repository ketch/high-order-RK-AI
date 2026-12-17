# Brief: att11 — exact minimum at order 11 in Lean (17 stages), using D. K. Zhang's Lean proof

Date: 2026-12-18. Assigned by the realization supervisor (user's request: Lean formalizations of further results).

First read `realization/prompts/agent_common_rules_2026-12-11.md` and follow it; then `lean/notes/short/COMMON.md`
(build and naming rules), `lean/notes/short/ATTAIN_PLAN.md`, `lean/RKShort/Attain/Spec.lean` (`RealStages`,
`OrderStatement`, `Least10Statement`), `lean/RKShort/Attain/Main10.lean` (how `least10` combines the lower bound with the
method), and `lean/ZHANG_CHECK.md` Section 1 (our earlier check of Zhang's order-11 Lean proof). Also skim
`realization/strategy_review/REVIEW.md` and `NEW_APPROACHES.md` (project rule; they are about search strategy).

## Goal

`least11 : IsLeast (RealStages 11) 17` (as `Least11Statement : Prop := IsLeast (RealStages 11) 17` in a new
`Spec11.lean` or similar, reusing `RealStages` from `Spec.lean`), with
* the lower half from our `classical_higher_odd` (5q-8 = 17 at p = 2q+1 = 11) via `RK.MHasOrder.mCaterpillarOrder`;
* the attainment half from Zhang's Palomar theorem `erk_order_eleven_attained` (repository
  github.com/dzhang314/RKResearch, commit d325941d905e530e22816382d7b6d726466a42ed, folder
  `ai-generated/palomar/erk11`, Apache-2.0; Zhang has no objection to our reuse; keep attribution, add a line to
  `THIRD_PARTY.md` only if files are copied). A copy is on the workstation at `~/rk_lean_ext/RKResearch` (read only: never
  modify it or build inside it; copy what you need into your own folder).
* a bridge theorem, proved in Lean: Zhang's `ERK A ∧ HasOrder 11 A b` (his trees: `leaf | butcherProduct base branch`,
  `Φ (base ◂ branch) = Φ base * (A *ᵥ Φ branch)`, `factorial` = γ) implies our `RK.StrictLower A ∧ RK.MHasOrder A b 11`
  (our `RK.RTree`, children as a list). The natural route: map each of our trees to one of his by folding the
  children with the Butcher product, and prove that order, γ and Φ are preserved (structural induction). Only this
  direction is needed.

## How to depend on Zhang's code

Find out how large the module closure of `Solution.lean` is and whether its namespaces clash with ours (`RK`, ...).
Prefer, in this order: (a) a Lake `require` pinned to the commit with the subdirectory (same Mathlib commit fc4f59e;
make sure Lake does not fetch a second Mathlib), in a **separate library target** (e.g. `RKZhang11`) so that
`lake build RKShort` is unchanged; (b) copying the needed files into `lean/` under their own folder with the license
header, if they are small (say under 2 MB in total). Write the choice and the reason in your notes; the supervisor
decides about committing third-party files.

## Rules

* Files you own: new files under `lean/RKShort/Attain/` (or a new folder for the bridge) with the helper prefix `att11_`,
  notes `lean/notes/short/att11_notes.md`. Do not edit existing Lean files; if one must change, ask the supervisor
  (SendMessage to "main").
* Workstation copy: make your own with `~/mk_lean_copy.sh ~/rk_short_main ~/rk_short_att11` (built copy of the current
  `lean/`; do not modify `~/rk_short_main`), then rsync the current repository `lean/` files into it. Build with
  `~/dh_lean/bin/check.sh` as in COMMON.md, on the cores the supervisor assigned, memory cap 48 GB (`systemd-run --user --scope -p
  MemoryMax=48G -p MemorySwapMax=0` if check.sh does not cap it), `ulimit -v 134217728` for Lean.
* No `sorry`, `axiom`, `native_decide`, `implemented_by`, `ofReduceBool`. End with `#print axioms least11` =
  [propext, Classical.choice, Quot.sound] and a full build log.
* Do not stage or commit anything (only the supervisor commits).
* Deadline: run `date` now and then. By 03:30 (+03 local time) stop, write the notes (what is proved, what remains, how
  to resume) and report: under 300 words, with the file list, the build command, the axioms output and the build time.
