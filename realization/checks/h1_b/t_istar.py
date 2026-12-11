"""For given spaces: is S_2 cap G_c = L_c for every c (mod p)?  dim S_2 vs x."""
import sys, ast
import numpy as np
from lemi import *
def istar(W, p):
    inv = invariants_q(W); ms = good_prime(W, inv, p)
    lv = ms.levels12()
    S2 = colbasis_p(np.hstack([N for L, N in lv.values()]), p)
    S1 = colbasis_p(np.hstack([L for L, N in lv.values()]), p)
    bad = []
    for c in range(p):
        Gm = ((ms.MJ + ms.Mt - c * ms.MW) @ S2) % p
        G = (S2 @ null_p(Gm, p, S2.shape[1])) % p
        L = ms.Lc(c)
        if rank_p(np.hstack([G, L]) if L.shape[1] else G, p) > L.shape[1]: bad.append(c)
    return inv['x'], inv['b'], S1.shape[1], S2.shape[1], bad, ms.closure()[2]
for fn in sys.argv[1:]:
    W = ast.literal_eval(open(fn).read())
    for p in (41, 53):
        print(fn, p, 'x b dimS1 dimS2 nodes-with-S2capGc>Lc closure-dims:', istar(W, p))
