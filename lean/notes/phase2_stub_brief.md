# Brief for Phase II stub agents (parts a–e: StatementA, StatementB)

Project: /Users/user/Research/Projects/2026_high_order_exact_RK/lean (Lean 4 v4.36.0, Mathlib fc4f59e,
library `RKBound`). Goal of Phase II: prove `StatementA K` and `StatementB K` (`RKBound/Main.lean`) over
every `[Field K] [CharZero K]`, following `writeup/proof/proof.tex` and the checked blueprints
`notes/p2{a,b,c,d,e}_*_blueprint.md` with their checks `*_check.md`.

A stub agent writes Lean files that contain **all definitions and exact theorem statements, with
`sorry` proofs**, so that parallel proof agents can later fill in one file each without changing any
statement. Stages: S-a (part a, shared tools) and S-e (part e) first; then S-b; then S-c and S-d; then
the assembly of `StatementA`/`StatementB`.

Required reading: the blueprint(s) of your part and their check(s); `notes/phase2_interface_fixes.md`
(items 1–19; resolve every item that touches your part, and say how); the existing definitions in
`RKBound/Defs.lean`, `Peel.lean`, `Main.lean`, `Gen/Hankel.lean`, `Gen/Rank.lean` (definitions and
statements, not proofs). Files already written by earlier stub stages are fixed: import and use them;
if one of their statements is wrong or missing something you need, do not edit it, report it.

Rules:
- Write only the files your task names (new files under `RKBound/P2/`), plus your baseline snapshot.
  Do not edit existing files (in particular not `RKBound.lean`, `Main.lean`, `proof.tex`). Do not commit.
- Every statement must be exactly what a proof agent can prove: correct 0-based indices, bounded
  supports (fix 3), every nonvanishing hypothesis explicit, no ordering on K. A wrong stub costs a
  proof agent hours: check each statement against the blueprint and, when cheap, by exact computation
  (sympy/rational arithmetic; scripts in `lean/scripts/p2stub_<part>_*.py`).
- Files of 5–25 lemmas; helper names for later proof agents need a per-file prefix, so name
  your declarations in a namespace per file or with distinct names (no two files may declare the same
  name, even `private`).
- Definitions must be real (no `sorry` in a `def`), and short lemmas that only unfold definitions
  should be proved now. Where the blueprint gives a top-level combination of lemmas in your part (e.g.
  `systemA_false` from its cases), prove it from the stubs: this tests the interfaces.
- No `admit`, `native_decide`, new `axiom`, or `set_option debug.skipKernelTC`.
- Build on the workstation only (`ssh -o BatchMode=yes <user>@<workstation>`). Make your own copy:
  `~/mk_lean_copy.sh ~/rk_lean_formal ~/rk_lean_stub_<part>`, then rsync the laptop's `lean/` into it
  (excluding `.lake`, and excluding `RKBound/Witness*`), build with
  `export PATH=$HOME/.elan/bin:$PATH; cd ~/rk_lean_stub_<part> && ulimit -v 134217728 && taskset -c <your CPUs> lake build RKBound.P2.<File>`
  (or `lake env lean <file>`). Anything longer than a few seconds: `nohup setsid ... > log 2>&1 < /dev/null &`,
  record the PID, stop only by PID. Laptop: reading, editing, quick Python only; no Lean builds.
- Never make anything up. If the blueprint is unclear or a statement looks false, check it by
  computation and report.
- When done: every file builds with only `sorry` warnings; write a baseline of all declaration headers
  of your files to `notes/p2stub_<part>_baseline.txt` (one line per `theorem|lemma|def|structure|abbrev`,
  name and full statement; a script like `scripts/wit_baseline.py` is fine); delete nothing of others;
  report: files, number of declarations and of `sorry`s per file, how each interface item was resolved,
  which lemmas you expect to be hard (and why), any statement problems, open questions. Keep your
  workstation copy (the next stage will use it); tell the supervisor its path.
