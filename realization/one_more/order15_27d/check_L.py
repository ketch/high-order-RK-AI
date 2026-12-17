"""Positive control at the 27-stage tableaux over F_31 of ../order15_27c: is T_7(12) = U+tU+JU with U = T_6(12) = <Jv0,(t-w)v0>,
and is W = T_7(15) the radical of B on L (self pair: L' = L as polynomials up to the reflection)?  usage: python3 check_L.py FILE.npz ..."""
import sys, numpy as np
from endspaces import T, Tright, rref, Bform, inv
for fn in sys.argv[1:]:
    d = np.load(fn); q = int(d['q']); A = [[int(x) % q for x in r] for r in d['A']]; b = [int(x) % q for x in d['b']]; c = [int(x) % q for x in d['c']]
    pad = lambda p, n=8: (list(p) + [0] * n)[:n]
    Jp = lambda p: [0] + [p[j] * inv(j + 1, q) % q for j in range(len(p))]
    tp = lambda p: [0] + list(p)
    rk = lambda S: len(rref([pad(x) for x in S], q)[0]) if S else 0
    out = []
    for side, fT in (('L', lambda k, s: T(A, c, k, s, q)), ('R', lambda k, s: Tright(A, c, b, k, s, q))):
        T5 = fT(5, 11)
        if len(T5) != 1: out.append('%s: dim T_5(11) = %d' % (side, len(T5))); continue
        v0 = T5[0][1]; U = [p for x, p in fT(6, 12)]; L = [p for x, p in fT(7, 12)]; W = [p for x, p in fT(7, 15)]
        ws = [w for w in range(q) if rk(U + [[(x - w * y) % q for x, y in zip(pad(tp(v0)), pad(v0))]]) == rk(U)]
        res = '%s: v0 %s, dim U %d, Jv0 in U %s, w %s' % (side, v0, len(U), rk(U + [Jp(v0)]) == rk(U), ws)
        if len(ws) == 1:
            w = ws[0]; u1 = Jp(v0); u2 = [(x - w * y) % q for x, y in zip(pad(tp(v0)), pad(v0))]
            S = [u1, u2, tp(u1), tp(u2), Jp(u1), Jp(u2)]
            res += ', rank(U+tU+JU) %d, = L: %s' % (rk(S), rk(S) == rk(L) == rk(S + L))
            G = [[Bform(pad(f), pad(g), q) for g in L] for f in L]
            res += ', rank of B on L %d' % len(rref(G, q)[0])
        out.append(res)
    print(fn.split('/')[-1], ' | '.join(out))
