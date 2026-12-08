"""Further exact facts on gamma. usage: python3 gamma_more.py
(1) RK4: P_3 from gamma_own.py is the polynomial printed in the proof of Proposition 8 of the paper.
(2) s7_p5_rational.txt: with only xi^7_k, xi^6_k, xi^5_{k-1} nonzero, P_2 is one negative term.
(3) better upper bounds for the two methods with all a_ij > 0 (vertices found by local search, signs exact).
(4) control: a negative coefficient gives P_i < 0 for small xi also if the method is confluent."""
import random
from fractions import Fraction as F
from gamma_own import polys, vertex
from order5_check import load
h = F(1, 2); A = [[F(0)]*4, [h, F(0), F(0), F(0)], [F(0), h, F(0), F(0)], [F(0), F(0), F(1), F(0)]]; b = [F(1, 6), F(1, 3), F(1, 3), F(1, 6)]
x = dict(zip(range(1, 11), [(1, 3), (1, 2), (1, 1), (1, 0), (2, 2), (2, 1), (2, 0), (3, 1), (3, 0), (4, 0)]))
T = {(2, 6, 9): 2, (5, 8, 10): 2, (1, 5, 8, 10): -1, (2, 5, 8, 10): -1, (2, 6, 8, 10): -1, (2, 6, 9, 10): -1}
assert polys(A, b)(4, 0)[3] == {frozenset(x[i] for i in m): F(v, 24) for m, v in T.items()}; print('(1) P_3 of RK4 as in the paper')
M = '../../nonneg/construct/methods/'; A, b = load(M + 's7_p5_rational.txt'); on = {(7, 0), (6, 0), (5, 1)}
r = {m: v for m, v in polys(A, b)(7, 0)[2].items() if m <= on}; assert r == {frozenset(on): -b[6]*A[6][5]*A[5][4]} and b[6]*A[6][5]*A[5][4] > 0; print('(2) single term', -b[6]*A[6][5]*A[5][4])
for fn, ds in ((M + 's7_p5_positive_rational.txt', range(400, 318, -4)), ('nonconfluent.txt', range(520, 380, -5))):
    A, b = load(fn); up = vertex(polys(A, b)(7, 0), [F(j, 1000) for j in ds], random.Random(11), 60); print('(3)', fn.split('/')[-1], up)
h = F(1, 4); A = [[F(0)]*3, [h, F(0), F(0)], [F(1, 2), -h, F(0)]]; b = [F(1, 3)]*3; P = polys(A, b)(3, 0)      # c_2 = c_3
on = {(3, 0), (2, 1)}; r = {m: v for m, v in P[2].items() if m <= on}; assert list(r.values()) == [-F(1, 12)]; print('(4) confluent method with a_32 < 0: P_2 restricted to xi^3_k, xi^2_{k-1} is', -F(1, 12), 'xi xi')
