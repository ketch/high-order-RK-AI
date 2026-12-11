# Checker B of realization/rkn/order10/NOTES.md: notes

The results, labels, method and reproduction are in `CHECK.md`. In brief:

- The verdict is **holds with corrections** (CHECK.md, top).
- New method [N]: `methods/s9_p9_full_91_2249_refined.txt`, a 9-stage explicit RKN method of order 9. It does not have
  structure H: it has a triple node and d_2 != 0. It lies on a 3-dimensional family. It was obtained from the
  unresolved point 2249 of the morning's run by imposing c_1 = 0, c_9 = 1, b_9 = 0 and refining with Gauss-Newton.
  The refinement converges quadratically to residual 6e-362.
- Further family points of the 1250, 2883, 483, 2315 and 2249 methods, and Hairer's (10, 11) method refined with
  c_1 = 0, c_11 = 1, b_11 = 0 exact, are in `methods/` (80 digits, headers give source and residual).
- Open items: CHECK.md Section 7.
