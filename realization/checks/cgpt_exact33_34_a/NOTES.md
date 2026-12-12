# Notes: check A of `cgpt/exact33-34/` (2026-12-12)

The report is `CHECK.md` (verdicts, what the claim rests on, corrections, reproduction commands). In short:

- [P, I] All five exact tableaux hold (order 33 / 122 stages: A33t_1, A33t_2, A33u_1; order 34 / 131 stages: B34a_1, B34a_59).
- [I] `run.sh` reproduced on the workstation: all five exports byte-identical, all eight boxes and charts byte-identical,
  every logged number identical; 2 min 16 s total, largest case 14.5 s (the 58 s limit was not raised), 275 MB peak.
- [I] 17 negative controls of the Krawczyk tests rejected; [X] the project's `exact_opening.py` passes on all six openings.
- [N] Forest tests (Section 4 of CHECK.md): the new exports satisfy all trees through order p to about 1e-110, the
  archives to about 1e-71; order p+1 fails in both.
- Six corrections, all on wording or robustness; none changes a result.
- No methods were found by this check (nothing in `methods/`). Workstation folder: `~/rk_cgpt_exact3334_a/` (scratch copy;
  can be deleted). Cores 23 and 24 are free once the forest jobs end (Section 4 of CHECK.md).
