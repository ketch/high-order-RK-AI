# Brief for Phase II proof agents

Project: /Users/user/Research/Projects/2026_high_order_exact_RK/lean (Lean 4 v4.36.0, Mathlib fc4f59e).
Read the blueprint and check of your part (`notes/p2<part>_*_blueprint.md`, `*_check.md`), the
interface notes `notes/phase2_interface_fixes.md`, and the stub files of your part under `RKBound/P2/`.

Rules:
- Edit ONLY the file(s) named in your task. Replace each `sorry` by a proof. Never change a statement
  (name, hypotheses, conclusion) or a definition; if a statement is false or unprovable as written,
  stop and report it with a counterexample or the reason. You may add helper lemmas in your file; give
  them names starting with your prefix (given in your task) so nothing clashes across files.
- No `sorry`, `admit`, `native_decide`, new `axiom`, or `set_option debug.skipKernelTC`.
  (`decide +kernel` is fine.)
- Do not commit; do not edit other files (except new scripts `lean/scripts/<prefix>_*` if needed, or
  files your task explicitly names). Never make anything up.
- Builds on the workstation only (`ssh -o BatchMode=yes <user>@<workstation>`). Make your own copy:
  `~/mk_lean_copy.sh <base copy named in your task> ~/rk_lean_<prefix>` (hard-links Mathlib; never
  rebuild or update packages there). rsync your file in, build with
  `export PATH=$HOME/.elan/bin:$PATH; cd ~/rk_lean_<prefix> && ulimit -v 134217728 && taskset -c <your CPUs> lake env lean RKBound/P2/<File>.lean`
  (or `lake build RKBound.P2.<File>` when another file needs its .olean). Run anything longer than a few
  seconds as `nohup setsid ... > log 2>&1 < /dev/null &`, record the PID, stop only by PID.
- Laptop: only reading, editing, quick Python (under a minute, 1 GB); no Lean builds there.
- When done: copy the final file back to the laptop path, confirm it builds with no `sorry`
  (`grep -n sorry` and a clean build), run `#print axioms` on the main lemmas of your file (only
  propext, Classical.choice, Quot.sound), delete your workstation copy, and report: lemmas proved,
  any statement problems, build time and peak memory.
