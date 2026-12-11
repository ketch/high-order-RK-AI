import sys, ast, random
import numpy as np
from core import *
import kills
fn = sys.argv[1]; p = int(sys.argv[2])
S = Space(ast.literal_eval(open(fn).read())); ms = ModSpace(S, p)
print('x', S.x, 'b', S.b, 'good', ms.good, 'dim W+JW', S.dim_WJW() - S.x, 'dim W+tW', S.dim_WtW() - S.x)
for c in range(p):
    L = ms.L(c); N = ms.N(c)
    if L.shape[1] or N.shape[1]:
        print('c', c, 'dimL', L.shape[1], 'dimN', N.shape[1], 'rank R on N', rank_p((ms.CW @ N) % p, p) if N.shape[1] else 0)
Sc, lev = ms.closure(); print('levels', lev)
rng = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 1)
from collections import Counter
cnt = Counter()
ms.Wpolys = polys_mod_p(S, p); ms.Bpolys = np.array([[red(a, p) for a in Bi] for Bi in S.B], dtype=np.int64)
for s in range(int(sys.argv[4]) if len(sys.argv) > 4 else 50):
    F, cs, Y = kills.random_kill(ms, rng, 'cut')
    Rm = (ms.CW @ F) % p; n = 0
    while n < ms.m and rank_p(Rm[:, :n + 1], p) == n + 1: n += 1
    cnt[(n, tuple(cs[:n+1]))] += 1
print(cnt.most_common(20))
