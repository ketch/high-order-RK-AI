"""The bound for G'' in certify.py: sum_jk |d_j d_k (f-g)| <= 2 (f+g)(x0 + rho + 1) on the box. Compared with the exact value of
sum_jk d_j d_k (f+g) at x0 = second derivative of s -> (f+g)(x0 + s e) at 0 (e = 1 at the unknowns), from a central difference with s = 10^-15 in integers.
Also the constant K of the notes, the test eta + (q + K rho) rho <= rho with it, and the data in the table of Section 1.
usage: python3 second_derivative.py"""
import numpy as np
from fractions import Fraction as Fr
from certify_own import setup, box_test
from rk import N, D, Point, size
M = '../../nonneg/construct/'
for p, nm in ((6, 's10'), (7, 's14'), (8, 's20')):
    s, L, q, free, x, E, nT, V = setup(f'{M}methods/{nm}_p{p}_certified.txt', f'{M}data/{nm}_p{p}_start.jsonl', p); rho = 10 ** (D - 40); h = 10 ** (D - 15)
    sh = lambda d: Point(s, {k: v + (d if k in set(V) else 0) for k, v in x.items()})
    P0, Pp, Pm, P1 = sh(0), sh(h), sh(-h), sh(N + rho); J = np.array([[float(Fr(a - b, N ** (size(e[1]) - 1))) for a, b in zip(*P0.dfg(e, V))] for e in E]); nB = np.abs(np.linalg.inv(J)).sum(1).max()
    ex, bd, rat = 0, 0, 0
    for e in E:
        n = N ** size(e[1]); v = float(Fr(sum(Pp.fg(e)) + sum(Pm.fg(e)) - 2*sum(P0.fg(e)), n)) * 1e30; b = float(Fr(2*sum(P1.fg(e)), n)); ex = max(ex, v); bd = max(bd, b); rat = max(rat, v/b)
    ok, eta, qq, _, _ = box_test(s, x, V, E); K = nB*bd
    print(f'p {p}: |B| {nB:.1e}; largest sum of second derivatives of f+g {ex:.1e}, bound 2(f+g)(x0+rho+1) {bd:.1e}, largest quotient over equations {rat:.2f}; K {K:.1e}; eta+(q+K rho)rho <= rho: {eta + (qq + K*1e-40)*1e-40 <= 1e-40}'); assert rat <= 1
    c = [float(Fr(v, N)) for v in P0.c]; print('   entries', f'{min(x.values())/N:.2g} .. {max(x.values())/N:.2g}', 'nodes with b > 0', [round(c[i-1], 3) for i in range(1, s+1) if ('b', i) in x], 'smallest nonzero node %.3g, largest %.3g' % (min(c[1:]), max(c)))
