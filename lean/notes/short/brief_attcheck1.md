# Brief: independent statement check, attainment round 1

First read `lean/notes/short/ATTAIN_PLAN.md`, `lean/notes/short/CHECK-attain-def.md` (the definition review, done) and
`lean/notes/short/att_blueprint.md`. You write one file: `lean/notes/short/CHECK-attain-round1.md`. Do not edit any other
file. Do not stage or commit. You check statements; you do not write proofs.

## Items

1. **Tableau entries.** `lean/RKShort/Attain/Spec.lean` defines `butcher5A/b`, `butcher6A/b`, `rk79F4A/b`,
   `cooperVerner8A/b` over ℝ. Check every entry against the **original sources**, independently of the project's
   generated inputs and scripts: `figures/structure/rkstruct.py` `_classical` (erk5, erk6, and the default branch for
   Cooper–Verner, where `w` is a numerical stand-in for √21) and `data/rk79_F4_order7.txt`. Write your own parser for the
   Lean literals (`!![…]`, `![…]`, rationals, `u + v * Real.sqrt 21`) and compare exactly (fractions / sympy), entry by
   entry, including zeros and the matrix sizes. Also check numerically that each real tableau satisfies the row-sum and
   a few order conditions (sanity only).
2. **Targets.** `OrderStatement`, `RealStages`, `Least5Statement` … `Least8Statement`: they say what
   `ATTAIN_PLAN.md` says (strictly lower triangular, all rooted trees through order p, over ℝ, `IsLeast`).
3. **Checker interface.** In `lean/RKShort/Attain/Cert.lean`: can `check_sound` / `checkLower_sound` be true for the wrong
   reason, or false? E.g. could `Arith.Eval` hold for a map that makes the conclusion unrelated to the tableau; does
   `Cert.mat`/`Cert.wts` (with `getD`) read the certificate's tableau as intended; does `check` test every condition
   that the span-closure lemma (`realization/checks/tools/spancheck/NOTES.md` Section 1) needs (leaf, extensions,
   products including the case `v = w`, grades, truncation, the functional, lengths)? Compare with the proof plan in
   the blueprint. Note any hypothesis the proof will need that `check` does not test.
4. **Bridges.** In `lean/RKShort/Attain/Main.lean`, `att_evalCV8` evaluates the quadratic extension of
   `RKShort/Attain/Arith.lean` at `√21`: check that the certificate's `ℚ(√21)` data and `quad … (qp 21 1) (qp 0 1)` mean
   `v² = 21`. The theorems `least5` … `least8` and the lower-bound theorems they use.
5. **Non-vacuity and negative control.** Use the Python mirror of the checker in `lean/notes/short/attain/gen_cert.py`
   (read it; do not edit it) or your own code to confirm that a perturbed tableau (change one entry slightly) makes
   the certificate check fail.

Workstation (optional scratch compiles only): copy `~/rk_short_attR`; through
`ssh -o BatchMode=yes <user>@<workstation> '~/dh_lean/bin/check.sh ~/rk_short_attR Scratch.lean <cores>'` after
`rsync` of the current `lean/RKShort/Attain/` files into the copy (other agents are still proving; their `sorry`s are
expected). Never build Lean on the laptop; laptop Python only for quick checks (under a minute).

Write `CHECK-attain-round1.md`: a verdict per item, the exact comparisons you ran (script kept in
`lean/notes/short/attain/check_spec_entries.py`; you own that one file too), and any problem with a concrete example.
Final message under 200 words.
