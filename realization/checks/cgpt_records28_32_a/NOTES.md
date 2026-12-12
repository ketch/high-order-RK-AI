# Notes: check A of `cgpt/certify-records-28-32/` (2026-12-12)

Independent checker A for the realization supervisor. The full report, with verdicts, labels and corrections, is
`CHECK.md`; this file only summarizes.

Results:
- [P, I, Q] All four new tableaux hold: exact explicit methods with real algebraic coefficients of classical order exactly
  28 (88 stages), 31 (107) and 32 (115, two different methods), within 6.2e-68, 2.2e-67, 2.1e-59 and 5.0e-46 of the
  archived decimals. What each rests on: `CHECK.md` Section 2.7.
- [I] `run.sh` reproduces every certificate and every exported coefficient byte for byte, both as a replay and from scratch
  (no stored chart or box); ChatGPT's changes to `cgpt/exact33-34/` leave the five exact33-34 results byte-identical.
- [I] 43 of 43 negative controls rejected; all seven systems square (15, 15, 70, 210, 271, 271, 271).
- [N] Forest tests on the new exports and the archives: `CHECK.md` Section 4.
- Seven corrections, none changing a result; the important one for committing: three inputs of `run.sh` outside the new folder are untracked
  (`CHECK.md` Section 3, items 1-2).

Method: read the code and the proofs it relies on; reran everything on a scratch copy on the workstation;
own instrumented controls; own exact checks of the exports; the project's `exact_opening.py` and `forest_random.py`.
Reproduce: last paragraph of `CHECK.md`. Open: nothing for this check.
