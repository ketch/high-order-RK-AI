# Check B of the Zhang-archive reviews: notes

2026-12-11, one AI agent, laptop only. Full results, verdicts, corrections and labels: `CHECK.md`.

**Results (short).** `ERK.md` holds; `DIRK.md` and `GENERAL.md` hold with corrections (CHECK.md, corrections 1-4).
- [N] Our five 19-stage order-12 tableaux: order 12 holds (<= 2.0e-96), order 13 fails; invariants dim E_g =
  1, 2, 4, 6, 8, 11, 14, 16, 17, 18, 19, f_g = 0, 0, 1, 2, 3, 5, 7, 10, 12, 14, 16, aligned, (bA)_18 != 0, one-spill
  (dim(F_5 + C F_5) = 6 < 7), c_19 = 1, b_19 != 1/42, e_19 in E_6: as in ERK.md.
- [M] Zhang's finite-field record DIRK witnesses (order 11 mod 331, order 12 mod 131): all trees through the order hold,
  first row zero; [X, reading] only one non-SDIRK DIRK matrix in the archive's JSON files has a nonzero first row.
- [N] Our 20-stage order-14 DIRKs: e_0..e_11 = 1, 2, 3, 5, 7, 9, 12, 15, 17, 18, 19, 20, C(2), c_20 = 1, a_20,20 = 0.
- [N] The 4-stage order-5 DIRK with c_1 != 0 lies at b_1 = 0, a_44 = 0 (refined in `methods/`); 3- and 4-stage methods
  are minimal at orders 4 and 5 by Theorem 10 of `realization/dirk/lower/NOTES.md` [P, checked earlier].
- [X] Midpoint extrapolation (Zhang's construction, both parities): 1 + floor(p^2/4) stages, exact order p, p = 2..16;
  our oddGBS files agree. [X] `s92_p20_d20_pipe_exact.txt` has exact order 20 over Q (was [M]).
- [X] Refined Moenius bounds: 858 / 863 at p = 256, 203 at p = 100; ours larger at every p = 12..100.

**Method.** Own code only (`code/`): rooted trees by child multisets; stage vectors in Python-integer fixed point
(120-130 digits); ranks by two-pass Gram-Schmidt with the gap recorded and a fail-fast window (accept > 1e-30, reject
< 1e-60); exact span-closure order verifier over Q or F_p, cross-checked against brute-force tree enumeration; Gauss-Newton
refinement in mpmath. Archive data were read as JSON/CSV with `python3 -I`; no archive code was run.

**Reproduce.** Commands at the end of `CHECK.md`. Logs in `logs/`, control inputs in `controls/`.

**Methods stored** (`methods/`, layout `a i j value` / `b i value`, `#` header with source and residual):
`s3_p4_dirk_a11_2over5_refined.txt`, `s4_p5_dirk_a11_3over10_b1_0_a44_0_refined.txt` (50 digits), and
`midpoint_extrap/s{1+floor(p^2/4)}_p{p}_midpoint_extrap.txt` for p = 2..16 (exact rationals; known constructions, Zhang's).

**Open.** Not checked: the [P*] arguments of DIRK.md, the L/W ranks of ERK.md, Zhang's commit dates, the readings of
Zhang's case notes, the value 3182 at p = 500.
