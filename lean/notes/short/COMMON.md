# Common instructions for agents formalizing short_proofs.tex (RKShort)

* Source: `writeup/proof/short_proofs.tex` (read-only; do not edit it or its `.bib`). Plan and ranked
  list: `lean/notes/short/PLAN.md`. If you find a gap or error in a TeX proof, write it up in your
  blueprint under "Gaps in the TeX" (TeX line, what fails, what repair you used) and report it; never
  change the TeX.
* Lean 4.36.0 / Mathlib v4.36.0 (pinned). Library `RKShort` in the `lean/` Lake project; it may import
  any `RKBound.*` module. Useful existing declarations (grep them, do not search online):
  `RK.Word`, `RK.Letter`, `RK.RTree` (+ `order`, `gamma`, `RK.leaf`, `RK.addLeaf`) in
  `RKBound/Order.lean`; `RK.polyJ`, `RK.wpoly`, `RK.pair`, `RK.Lmom` in `RKBound/P2/Calc.lean`;
  `RK.polyJ_X_mul`, `RK.Lmom_polyJ_iter` in `RKBound/P2/CalcJ.lean`; `RK.hankel_a`, `RK.hankel_b_ne`,
  `RK.hankel_one` (Gram nondegeneracy for weights t^a (1-t)^ν) in `RKBound/P2/Hankel.lean` and
  `RKBound/Gen/Hankel.lean`; `RK.StrictLower`, `RK.MCaterpillarOrder`, `RK.MHasOrder` in
  `RKBound/Matrix.lean`; `RK.RTree.IsCat` in `RKBound/Caterpillar.lean`. Mathlib sources are on the
  workstation under `<copy>/.lake/packages/mathlib/Mathlib`; grep there for lemma names.
* Shared definitions (frozen, do not edit): `lean/RKShort/Poly.lean` (`RKShort.ang` = ⟨·⟩,
  `RKShort.Jstar` = J*, `RKShort.wt01` = t(1-t), `RKShort.OrthTo w k f`).
* Builds only on the workstation, in your own copy, through
  `ssh -o BatchMode=yes <user>@<workstation> '~/dh_lean/bin/check.sh ~/rk_short_<part> RKShort/Your/File.lean <cores>'`
  (one file, `lake env lean`) or `... RKShort.Your.Module <cores>` (`lake build`; needed before another
  file imports yours). The script runs the job detached with the memory cap and prints the log ending in
  `EXIT=<code>`. Use only your assigned cores. Edit locally under `lean/`, then
  `rsync -a <local file> <user>@<workstation>:rk_short_<part>/<same relative path>` before compiling.
  Never rebuild Mathlib or `.lake/packages` in your copy. Do not build Lean on the laptop.
* Helper lemmas: give every helper (private or not) your part's prefix (e.g. `alg_`, `base_`);
  helper names clash across files even when `private`.
* No `sorry` in definitions, ever. In the skeleton phase `sorry` is allowed only in proof bodies.
  No `axiom`, `native_decide`, `implemented_by`, `unsafe`, `set_option ... skipKernelTC`. Raised
  `maxHeartbeats` is fine.
* Public statements: every target from the TeX gets a `def …Statement : Prop` (or is stated directly
  with a docstring naming the TeX label and lines), and the theorem is typed by it. After the
  skeleton is accepted, do not change any public statement; if one is false or unprovable as written,
  stop and report.
* After about 6 failed compile cycles on one goal, split the lemma; if still stuck, report where.
* Delete scratch files when done (locally and in your copy). Do not stage or commit anything.
* Final message under 250 words: files, what is proved, `#print axioms` output for the public theorems,
  gaps found in the TeX, anything you doubt.
