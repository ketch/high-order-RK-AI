"""Rank of <W, tW, JW> (W = T_7(15)) at both ends of the 27-stage tableaux over F_31 of ../order15_27c ([O2] Prop. 2 (a): <= 5)."""
import sys, numpy as np
from endspaces import T, Tright, rref, inv
for fn in sys.argv[1:]:
    d = np.load(fn); q = int(d['q']); A = [[int(x) % q for x in r] for r in d['A']]; b = [int(x) % q for x in d['b']]; c = [int(x) % q for x in d['c']]
    pad = lambda p_, n=9: (list(p_) + [0] * n)[:n]
    Jp = lambda p_: [0] + [p_[j] * inv(j + 1, q) % q for j in range(len(p_))]
    tp = lambda p_: [0] + list(p_)
    r = []
    for W in ([p_ for x, p_ in T(A, c, 7, 15, q)], [p_ for x, p_ in Tright(A, c, b, 7, 15, q)]):
        S = [pad(f) for w_ in W for f in (w_, tp(w_), Jp(w_))]
        r.append(len(rref(S, q)[0]))
    print(fn.split('/')[-1], 'rank <W,tW,JW> left, right:', r)
