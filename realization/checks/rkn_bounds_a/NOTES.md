# Notes of checker A for `realization/rkn/bounds/NOTES.md` (Lemma G)

2026-12-11. The check itself, with the verdict, is `CHECK.md`. Summary with labels:

- Lemma G (d_(k+2) >= d_k + 2 for j0+3 <= k <= p-4, columns and rows) holds [P, checked line by line]; the proof uses
  minimality only through the two spanning properties, so it holds for every generalized tableau with both spanning
  properties after the START/END normalization [P].
- S_RKN(p) >= floor((3p-11)/2) for 11 <= p <= 100: recounted independently (`chk_count.py`), same table [X]; Theorem 3
  plays no role for p <= 107 [X].
- Tests: no violation of Lemma G in 19 + 66 + 4524 + 140 cases on known RKN methods, exact RK methods
  turned into RKN methods, RK methods built modulo a prime up to order 46, and random direct sums [M, N].
- At k = j0+1 the inequality fails for spanning tableaux (Hairer 1982 order 10 [N]; Hairer 1977 and DEP 1987b order 8
  [M]); not shown for minimal ones. At k = j0+2 (open) no counterexample among the test tableaux.

Reproduce (laptop, seconds): `python3 run_tests.py known`, `python3 run_tests.py rkq`, `python3 run_tests.py combo 8 10`,
`python3 chk_count.py 100`, `python3 lemG_test.py ../../rkn/methods_known/hairer1982_o10_s11_table2.txt 10 mp`.
The `built` runs need a private copy of `realization/nonlinear/build` (NLBUILD) and numba; they ran on the workstation
(`~/rk_chk_rknG_a/run.sh P1 P2 SEEDS LOG`, core 43, ulimit -v 16 GB).

Open: Lemma G at k = j0+2 (the notes' open item 1); whether the raw (9,9) solutions of the RKN search are methods.
