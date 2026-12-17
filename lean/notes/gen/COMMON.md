# Common instructions for agents formalizing realization/nonlinear/PROOF.md (RKGen)

* Source: `realization/nonlinear/PROOF.md` (steps 1–7) and the files it cites: LOWER = `realization/quadratic/lower/NOTES.md`
  (Lemmas 1–3), CONSTRUCT = `realization/quadratic/construct/NOTES.md` (Theorems 1–2), ORDINARY =
  `realization/quadratic/construct/ORDINARY.md`; the two checks `realization/checks/cgpt_count_bound_{a,b}/` (hand checks
  and implementations: use them to test definitions of index functions). Plan and frozen statements:
  `lean/notes/gen/GENERAL_PLAN.md`; state: `lean/notes/gen/STATE.md`. All these sources are read-only for you.
* **Gaps.** If a step of PROOF.md (or LOWER, CONSTRUCT, ORDINARY) is false, needs an unstated hypothesis, or (for M2) does
  not translate into the tree calculus (identities of coefficient functions on rooted trees; see GENERAL_PLAN.md 2(a)),
  stop work on that step and report it at once to the supervisor with the file and line, what fails, and a proposed
  repair. Do not repair it silently and never edit the sources.
* Lean 4.36.0 / Mathlib v4.36.0 (pinned). Library `RKGen` in the `lean/` Lake project; it may import any `RKBound.*` and
  `RKShort.*` module. Useful: `RK.RTree` (+ `order`, `gamma`, `RK.leaf`), `RK.Tab`, `RK.Vec`, `RK.mEw`, `RK.mEwL`,
  `RK.MHasOrder`, `RK.MCaterpillarOrder`, `RK.StrictLower`, `RK.ofTab`, `RK.mHasOrder_iff` (`RKBound/Order.lean`,
  `RKBound/Matrix.lean`, `RKBound/Defs.lean`); RKShort's `GTab` (a system (A, C, η) with Aη = Cη), `GTab.HasOrder` (word
  conditions), `classicalTab`, `hasOrder_classicalTab_iff` (`RKShort/Defs.lean`, `RKShort/Bridge.lean`); the
  certificate checker `RKShort/Attain/{Cert,Arith,Model,Sound}.lean` and its generator
  `lean/notes/short/attain/gen_cert.py`. Mathlib sources: `<copy>/.lake/packages/mathlib/Mathlib` on the workstation; grep
  there. Do not search online.
* Builds only on the workstation, in your own copy, through
  `ssh -o BatchMode=yes <user>@<workstation> '~/dh_lean/bin/check.sh ~/<copy> RKGen/Your/File.lean <cores>'` (one file)
  or `... RKGen.Your.Module <cores>` (`lake build`; needed before another file imports yours). Edit locally under `lean/`,
  then `rsync -a <local file> <user>@<workstation>:<copy>/<same relative path>`. Use only your cores. Never rebuild
  Mathlib or `.lake/packages`. Do not build Lean on the laptop; laptop Python only for quick checks (under a minute and
  1 GB).
* Memory: `check.sh` runs are capped at 128 GB virtual; keep them below about 30 GB resident. Heavier kernel runs only as
  the brief allows: a detached job under `systemd-run --user --scope -q -p MemoryMax=96G -p MemorySwapMax=0`, after
  `free -g` shows at least about 110 GB available, output and a PID file in your copy, peak RSS recorded, one such job at a
  time in the whole team.
* Helper lemmas: give every helper (private or not) your part's prefix; names clash across files even when `private`.
* No `sorry` in definitions, ever. In the skeleton phase `sorry` is allowed only in proof bodies. No `axiom`,
  `native_decide`, `implemented_by`, `unsafe`, `Lean.ofReduceBool`, `skipKernelTC`. Raised `maxHeartbeats` is fine.
* Public statements: frozen ones (GENERAL_PLAN.md Section 1, and those the supervisor accepts from your skeleton) must not
  change; if one is false or unprovable as written, stop and report.
* After about 6 failed compile cycles on one goal, split the lemma; if still stuck, report where.
* Delete scratch files when done (locally and in your copy). Do not stage or commit anything. Do not write cores, PIDs,
  the workstation address or home paths into notes.
* Final message under 250 words: files, what is proved, `#print axioms` of the public theorems, gaps found, doubts.
