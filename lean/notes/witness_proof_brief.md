# Brief for witness proof agents (Phase II, part f)

Project: /Users/user/Research/Projects/2026_high_order_exact_RK/lean (Lean 4 v4.36.0, Mathlib fc4f59e).
Read: `notes/p2f_witness_blueprint.md`, its check `notes/p2f_witness_blueprint_check.md`, and the stub
files `RKBound/Witness/{Defs,Arith,Tableau,Cover,RealPoint,Main}.lean`. The generated data and
check files (`Witness/Data/`, `Witness/Check/`, `CertOK.lean`) are already proved; do not touch them.

Rules:
- Edit ONLY the file(s) named in your task. Replace each `sorry` by a proof. Never change a statement
  (name, hypotheses, conclusion) or a definition; if a statement is false or unprovable as written,
  stop and report it with a counterexample or the reason. You may add helper lemmas in your file; give
  them names starting with your prefix (given in your task) so nothing clashes across files.
- No `sorry`, `admit`, `native_decide`, new `axiom`, or `set_option debug.skipKernelTC`.
- Do not commit; do not edit other files. Never make anything up.
- Builds on the workstation only (`ssh -o BatchMode=yes <user>@<workstation>`). Make your own copy:
  `~/mk_lean_copy.sh ~/rk_lean_wstub ~/rk_lean_w_<prefix>` (hard-links Mathlib; never rebuild or update
  packages there). rsync your file in, build with
  `cd ~/rk_lean_w_<prefix> && ulimit -v 134217728 && taskset -c <your CPUs> lake env lean RKBound/Witness/<File>.lean`
  (or `lake build RKBound.Witness.<File>` when other files need its .olean). Run anything longer than a
  few seconds as `nohup setsid ... > log 2>&1 < /dev/null &`, record the PID, stop only by PID.
  The hand-written files take a generic `D : Data`, so they never load the 14 MB of data.
- Laptop: only reading and editing; no Lean builds there.
- In non-interactive ssh, `lake` is not on PATH: use `~/.elan/bin/lake`.
- When done: copy the final file back to the laptop path, confirm it builds with no `sorry`
  (`grep -n sorry` and a clean build), run `#print axioms` on the main lemmas of your file (only
  propext, Classical.choice, Quot.sound), delete your workstation copy, and report: lemmas proved,
  any statement problems, build time.
