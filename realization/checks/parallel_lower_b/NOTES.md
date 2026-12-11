# Checker B of realization/parallel/lower/NOTES.md

Date: 2026-12-11. The verdict and all results are in `CHECK.md` (holds with corrections). Summary with labels:

- Lemmas 1, 2, 3 of the note hold [P, checked line by line]; no violation in about 25,000 exact tests [X] and 25,000
  numerical tests on the stored methods [N]; positive controls detect violations.
- Corollary 3a: off-by-one gap in the proof; corrected range [j, 2k+3-g_k(j)] proved [P]; stated form neither proved
  nor refuted.
- Midpoint extrapolation, d_k = k(k-1)/2 for p = 8, 12, 16 [X], g_k(j) tables identical to the note's [M] logs; the
  note's verbal description of which k deviate from k+1-j is wrong for p = 16.
- Section 4.2 trade-off: holds within the layer model [P].
- Section 5: the reduction misses the reflected end with d_4 = 4; repaired [P]: D(1) is impossible for a minimal tableau
  with two stages in its last step, so only the column end (b hat-mu_1 != 0, widths 1, 2, 2) remains. S(17) >= 33 is
  the proven bound [Q, FINDINGS 166].

Reproduce: see the last section of `CHECK.md`. Open: whether the stated (stronger) Corollary 3a holds; the case
d_4 = 4, d_5 = 5 of Section 5. No workstation jobs; no methods found (none stored).
