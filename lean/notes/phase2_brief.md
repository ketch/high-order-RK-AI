# Phase II blueprint brief (shared by all Phase II blueprint agents)

Goal of Phase II (see `lean/FORMALIZATION_PLAN.md`, sections "Phase II" and "Phase II certificate
strategy"): prove in Lean 4 / Mathlib, over every field `K` with `[Field K] [CharZero K]`,

- `StatementA K : ∀ m, F K m 8 11` and `StatementB K : ∀ n, F K n 9 12` (`RKBound/Main.lean`), so
  that `stage_bound` (order p ≥ 9 needs s ≥ p+4 stages) holds without hypotheses
  (`butcher1985_holds` is already proved in `RKBound/B85/Main.lean`);
- separately, a real 13-stage order-9 witness (sharpness).

Source: `writeup/proof/proof.tex` (revised; commits d12fa77, 6dcd1f5, 734e54d), its exact check script
`writeup/proof/check_proof.py`. In proof.tex, `\Sp_n(p,s)` is `Cat n p s` in Lean; the weight exponent of
Thm A is n (Lean's `StatementA` calls it m).

Existing Lean you must reuse (read the definitions, not every proof):
- `RKBound/Defs.lean`: `Tab K`, `Vec K`, words, `nodes`, `catMom n k = k!/(n+k+1)!`, `IsG`, `Cat`, `Cat1`, `F`.
- `RKBound/Peel.lean`: peeling, padding; `RKBound/Main.lean`: `two_ends`, `not_cat1_9_12`, `stage_bound`.
- `RKBound/Gen/Hankel.lean`: beta-moment Gram/Hankel matrices nonsingular over any char-0 field;
  `RKBound/Gen/Rank.lean`: `rank_dichotomy`, `staircase`. `RKBound/Gen/Basic.lean`, `Reduce.lean`
  (stage deletion for reducible tableaux, 1975 work) may also be reusable.
- Tableaux are 0-based in Lean (`nodes a (s-1)` is the last node c_s); proof.tex is 1-based.

What a blueprint must contain (write it to the file named in your task, Markdown):
1. A list of Lean-ready nodes (definitions, lemmas, theorems), each with a precise statement in terms
   of the existing Lean definitions (or new definitions you specify), its proof sketch at the level of
   individual algebraic steps, and its dependencies (node names, including nodes owned by other
   blueprint parts: refer to them by their proof.tex label).
2. Every case split and every nonvanishing obligation made explicit (which quantity is nonzero and why;
   no ordering on K may be used: positivity arguments must be done over ℝ/ℚ and transferred, or
   replaced by exact certificates).
3. Errors, gaps or misprints found in proof.tex, each with a computed counterexample or corrected
   statement. Check every displayed formula and index you rely on with exact computation (sympy,
   rational arithmetic); put scripts in `lean/scripts/p2<part>_*.py` and record their output.
4. A size estimate (number of Lean lemmas, which are hard), and a proposed split into Lean files of
   5–25 lemmas each.

Rules:
- Do not edit proof.tex, existing Lean files, or anything outside your own output files. Do not commit.
- Never make anything up; if something in proof.tex is unclear or you cannot verify it, say so.
- Laptop: only quick checks (under about 1 minute and 1 GB). Heavier computation (and any Lean
  build) on the workstation `ssh -o BatchMode=yes <user>@<workstation>`: launch with
  `nohup setsid ... > log 2>&1 < /dev/null &`, record PIDs, stop only by PID, `taskset` on the CPUs your
  task names, `ulimit -v 134217728` for Lean, `ulimit -v 33554432` for Python. For Lean, make your own
  copy with `~/mk_lean_copy.sh ~/rk_lean_formal ~/rk_lean_<task>` (never rebuild packages there;
  delete the copy when done).
- If reading a paper you cannot access would substantially help, say so and give the citation.
- Report at the end: file paths, the node list in one line each, errors found, open questions.
- In non-interactive ssh on the workstation, `lake` is not on PATH: use `~/.elan/bin/lake`.
