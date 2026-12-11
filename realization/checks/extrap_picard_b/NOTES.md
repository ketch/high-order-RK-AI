# Notes of check B of `realization/parallel/extrap_picard/NOTES.md`

Date: 2026-12-11. The verdict, the corrections and all results with labels are in `CHECK.md`; this file says only
how to reproduce and what is open.

Reproduce (from this folder; laptop, seconds unless noted):
- `python3 build_check.py 11 ../../parallel/extrap_picard/methods/s31_p11_d11_oddgbs3_5_7_9_11_exact.txt`
  (any odd p <= 15; p = 15 takes about 5 s and 0.4 GB);
- `python3 controls.py`; `python3 check_stored_schedules.py ../../parallel/extrap_picard/methods`;
- `python3 table_check.py 7 16` (about 8 s);
- `python3 skel_search_b.py 6 9 1,2,3,4,5,6,7,8 branch` (about 3 s; p = 7 takes 1-2 min, p = 8 with n <= 9 about
  5-20 min per shard: run on the workstation with `run_ws.sh`);
- `python3 picard_b.py 9 1 1/2,1 1/3,2/3,1 1/4,1/2,3/4,1`;
- `MAXNFEV=3000 python3 lastlayer_b.py 8 2 odd 20 12` (workstation, `run_ws_ll.sh`).

Open (not done in this check): the wider p = 8 libraries of the note (n <= 12; H = k/n) were not rerun (they stay
[M]); the "plain Picard output" column, `poly_claim.py`, `greedy.py`, `localsearch.py` and the PIRK statements were
not checked; Kiehl 1995 and Simonsen's thesis were not read; Hairer-Ostermann 1990 (doi:10.1007/BF01385634) is not in
`literature/` and would help with the novelty question.
