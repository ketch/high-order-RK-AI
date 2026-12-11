# Checker B of `realization/rkn/bounds/NOTES.md`: notes

Date 2026-12-11. The results, labels and verdict are in `CHECK.md`; this file only lists how to reproduce them.

- Verdict: Lemma G holds [P] (independent proof in `CHECK.md` Section 1; the author's proof also checked);
  S_RKN(p) >= floor((3p-11)/2) for 11 <= p <= 100 reproduced by an independent program [X]; consistent with all known
  upper bounds [X on quoted bounds]. Five wording corrections (C1-C5), none changes a number.
- Reproduce (laptop, under 1 s each): `python3 recount.py 100 >| recount_out.txt`; `python3 consistency.py`;
  `python3 span_check.py ../../rkn/methods_known/hairer1982_o10_s11_table2.txt`; and, for the dimension vectors of
  Hairer's order-10 method, in `realization/rkn/`: `python3 cutspaces.py methods_known/hairer1982_o10_s11_table2.txt 8 15`
  (rank tolerance 1e-15, since the stored data have 20 digits).
- Open (not attempted): Lemma G at k = j0+2 (would give S_RKN(9) >= 9, S_RKN(10) >= 10 by the author's count).
- No workstation jobs; core 50 unused.
