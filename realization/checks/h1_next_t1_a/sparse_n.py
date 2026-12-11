"""sparse_n.py -- checker A: for the space of h1_next 3.3 (ex_b3x3_sparse.json), can the second stage of a kill be a
down stage (n = 1)?  f_1 must lie in some L_c (history 0); L_c != 0 only at the special nodes of level 1 (0, 3/61).
For each such c, f_1 spans L_c (checked 1-dim); f_2 is a stage functional with history in <f_1>; its node must be c
(g = f_1 in G_c' forces c' = c, since (S+T-c'R) f_1 = (c - c') R f_1 and R f_1 != 0), or its history is 0 (f_2 in some
L_c').  We test both kinds exactly: down iff Cand cap (M_1 + K) is larger than Cand cap M_1."""
from fractions import Fraction as Fr
import mycl as L, blocks as B
sp_ = L.Space(L.rows_to_polys(L.load_rows('../../h1_next/ex/ex_b3x3_sparse.json')))
m = sp_.m
Kb = L.nullspace(sp_.Rm, m)
for c in [Fr(0), Fr(3, 61)]:
    Lc, _ = B.fparts(sp_, [], c)
    print('node', c, 'dim L_c', len(Lc))
    f1 = Lc[0]
    MK = L.span_basis([f1] + Kb, m)
    for c2 in [Fr(0), Fr(3, 61), Fr(5), Fr(-7, 3)]:
        cand, _ = B.fparts(sp_, [f1], c2)
        d1 = len(B.intersect(cand, MK, m)); d0 = len(B.intersect(cand, [f1], m))
        print('   f_2 at node', c2, 'dim Cand', len(cand), 'cap(M1+K)', d1, 'cap M1', d0, '-> down possible' if d1 > d0 else '-> no down')
# S_2 rank on W and kills sampled: a random kill (greedy over the special nodes) and its n
