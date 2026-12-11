# Checker B of realization/parallel/p9/NOTES.md: working notes

Date: 2026-12-11. The results, labels, verdict and reproduction commands are in `CHECK.md`; this file lists only what
is not there.

- Programs (all written for this check): `chk_block.jl` (BLOCK-form model, BigFloat refinement, perturbation test),
  `search.py` (full-tableau formulation, MINPACK LM, float64 screen), `followup.py` (long continuation of chosen
  starts), `polish_full.jl` (BigFloat polish of full-tableau points; writes "a i j value" / "b i value" files),
  `gen_full_ms.py` (msolve input in the full-tableau formulation). The note's `check_tab.py` was used only as an
  independent reader of my stored control tableaux.
- Methods stored (`methods/`): two tableaux of linear order 9 (not classical order 9), 19 stages, depth 10, two
  stages per level, 80 digits, defects <= 1.2e-73 and 2.2e-77. They are positive controls, not new results:
  the note already has a depth-10 control (its k11), and FINDINGS 179 reports such solutions.
- Workstation use: cores 57 and 45, one process each, 16 GB cap per job; all jobs finished, nothing is running.
  Two msolve control runs (p = 4 widths (2,1,1) and p = 5 widths (1,1,1,1,1), full formulation) were stopped by
  the out-of-memory killer at the 16 GB cap; they are controls and need not be rerun.
- Laptop: one msolve control (full formulation, p = 7) ran for 50 s and reached 7 GB resident before its time limit,
  above the 1 GB guideline for quick laptop checks; later msolve runs were moved to the workstation.
- Open (outside my scope): the complex solution of the note's Section 3.1; the XIFREE / JORDAN counts of Section 3.3;
  the REALC test that the note left open (Section 3.4).
