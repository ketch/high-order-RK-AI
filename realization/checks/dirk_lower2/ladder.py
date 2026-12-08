"""Proposition 7 of dirk/lower2/NOTES.md on the stored methods [N].   usage: python3 ladder.py ORDER FILE..."""
import sys, collections
from mpmath import mp, mpf
from rules import Num, Rank, colspace, load
mp.dps = 105; p = int(sys.argv[1]); C = collections.Counter(); R = Num()
for fn in sys.argv[2:]:
    A, b = load(fn); n = len(b); c = [mp.fsum(r) for r in A]
    for T in ((A, c, [mpf(1)]*n), ([[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)], [1-c[n-1-i] for i in range(n)], [b[n-1-i] for i in range(n)])):
        A1, D, z = T; mul = lambda v: [mp.fsum(A1[i][j]*v[j] for j in range(i+1)) for i in range(n)]; pw = [z]; m = p//2
        for j in range(m+3): pw.append([x*y for x, y in zip(D, pw[-1])])
        F = {0: {}}
        for k in range(1, m+3):
            g = list(F[k-1].values()); g = g+[mul(v) for v in g]+[[x*y for x, y in zip(D, v)] for v in g]; a = mul(pw[k-1]); g.append([k*x-y for x, y in zip(a, pw[k])]); F[k] = colspace(R, g, n)
        order = [max(j for j in F if i not in F[j]) for i in range(n)]
        def X0(j, s):                     # X_j(s) = 0 ?
            rk = Rank(R)
            for i in range(1, s+1):
                if i in F[j]: continue
                r = [mpf(0)]*n; r[i] = mpf(1)
                for q, f in F[j].items():
                    if q < i: r[q] = -f[i]
                v = [mp.fdot(r, pw[l]) for l in range(1, j+1)]; M = max(max(map(abs, v)), mpf(10)**-30)
                if not rk.add([x/M for x in v]): return False
            return True
        for k in range(5, m+1):
            st = [i for i in range(1, n) if order[i] >= k][:6]
            if len(st) < 6: continue
            seq = tuple(min(order[i]-k, 2) for i in st); hyp = X0(k-2, st[1]) and X0(k-1, st[3]) and X0(k, st[5])
            C['hypotheses hold' if hyp else 'hypotheses fail', 'orders 001122' if seq == (0, 0, 1, 1, 2, 2) else 'other orders'] += 1
            if hyp: assert seq != (0, 0, 1, 1, 2, 2); assert all(R.zero(A1[i][i]) for i, e in zip(st, (0, 0, 1, 1, 2, 2)) if order[i]-k >= e)
print(p, dict(C))
