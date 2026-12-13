# Notes: check A of the necessity of the cuts Q and I (order 14, 24 stages, case A2)

The full report is `CHECK.md`. Summary of results:

- [P] Q = 0 at every common-quartic A2 end (uses only f_5 != 0); [X] the identity Res_{4,3}(F,L) = a_4^5 det M.
- [P] At every genuine ordinary II-beta F2 end the multihomogeneous resultant R_129 of P_G(c), D - cE, U - cV vanishes,
  with no nonvanishing condition; R_129 = const * I * J_4^15, so I = 0 when J_4 != 0.
- [P] The identity I Res(D,E)^3 J_4^15 = Res(F,B) (up to a constant); one gap in the first-division argument closed.
  [X] divisibility and quotient degree 69 on random lines; orders (1,3,24) at four points of J_4 = 0; generic
  first division on random lines; planted controls including Res(D,E) = 0.
- [P, given quoted exclusions rerun with identical output] J_4 != 0 at every end off the common-quartic cubic;
  [X] q_* in V exactly on the (3,3) cubic.
- [M] End-to-end controls at genuine II-beta F2 ends modulo 10,007: I-conditions at 8 regular ends, Q = 0 at 4
  common-quartic ends; perturbations break both.
- [R] Eight ChatGPT scripts rerun with SymPy 1.14: identical output (file names of stored tableaux aside).

Open: nothing for this item. The verdict depends on the quoted inputs listed in CHECK.md Section 4.

Reproduction: see CHECK.md Section 7. No methods were found (none were sought), so there is no methods/ folder.
