# Notes: second check of the truncated-GBS methods (2026-12-11)

Full report with the verdict: `CHECK.md` (notation there). Labels: [P] proved, [X] exact computation over Q, [H]
heuristic, [Q] quoted.

Results:

- [X] `../../checks/parallel_conj_a/methods/s25_p9_d9_truncgbs246810_exact.txt`: strictly lower triangular, all 486
  trees of order <= 9 hold exactly, all 719 of order 10 fail; depth 9; my own schedule on 3 processors in 9 steps.
  **P(9) <= 3 [X].**
- [X] `.../s36_p11_d11_truncgbs24681012_exact.txt`: all 3047 trees of order <= 11 hold, all 4766 of order 12 fail;
  depth 11; my own schedule on 4 processors in 11 steps. **P(11) <= 4 [X].**
- [X] Rebuilt from GBS(2, ..., 2r) with my own code for r = 2..8: after deleting the last stage of the n = 2r chain,
  the order-(2r-1) conditions have a unique solution b (full column rank reached exactly at order 2r-1); classical
  order exactly 2r-1, depth 2r-1. Identical to the stored files for r = 5, 6. New: r = 7 (49 stages, order 13,
  4 processors) and r = 8 (64 stages, order 15, 5 processors), so **P(13) <= 4 [X]**.
- [P] The schedule on ceil((r+1)/2) processors exists for every r (McNaughton, as in
  `../../checks/literature_a/CHECK.md` Section 3). [H] That the order is 2r-1 for every r is open.
- [X, r = 2..8] On the truncated chain, b(y_(2m-1)) = -2(r-m) w and b(y_(2m)) = 2(r-m) w (w = GBS weight of its odd
  stages). No derivation.
- [H] Novelty: in the literature read (project notes plus van der Houwen-Sommeijer 1990 report, van der Houwen 1993,
  van der Houwen-Sommeijer 1996), odd p at depth p has only ceil(p/2) processors; midpoint extrapolation there is
  for even orders. P(11) <= 4 at depth 11 does not appear. Unread and possibly relevant: H. H. Simonsen, PhD thesis,
  University of Trondheim, 1990 (`CHECK.md`, Section 4).

Reproduce: `python3 verify_stored.py FILE P ORDER`; `python3 build_truncgbs.py R [STORED]` (R <= 6 on the laptop in
seconds; R = 7 and `LIGHT=1` R = 8 on the workstation, 97 s and 390 s); `python3 control_solver.py`.
Methods: `methods/` (r = 2..8, exact rationals). Workstation folder `rk_chk_truncgbs` (same files; no jobs running).

Open: proof of order 2r-1 for all r; whether P(11) = 3 (the conjecture ceil(p/4) of `../NOTES2.md` predicts 3; the
counting bound gives only 2); Simonsen's thesis.
