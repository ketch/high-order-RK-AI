"""Own check of Section 6 of dirk/lower2/NOTES.md: the stored 25-stage tableaux of order 16 for linear problems [N].
Integers scaled by 2^420 (the files have about 109 decimals).  All words of length <= 15 (65535 conditions), the words of length 16
(they must fail), dimensions, d_6, type, and the structure of Proposition 8 at both ends.   usage: python3 lin16.py FILE..."""
import sys, numpy as np
from fractions import Fraction as Fr
from mpmath import mp, mpf
from rules import Num, colspace, load
mp.dps = 125; B = 420
toi = lambda x: int(mp.nint(x*mpf(2)**B))
def words(apply_, start, L):
    """levels 0..L of (word as tuple, vector); the new letter is applied last"""
    lev = [[((), start)]]
    for l in range(L): lev.append([((c,)+w, apply_(c, v)) for w, v in lev[-1] for c in 'AC'])
    return lev
def value(left, right):
    """b left right 1 -> <left right (J,t) 1>; left is stored with the letter next to b LAST in time, i.e. reversed"""
    c = Fr(1); m = 0
    for x in reversed(right):                       # right = (outermost letter first)
        if x == 'A': c /= m+1
        m += 1
    for x in left:                                  # left[0] is the letter applied last to the row = innermost
        if x == 'A': c /= m+1
        m += 1
    return c/(m+1)
for fn in sys.argv[1:]:
    A, b = load(fn); n = len(b); c = [mp.fsum(r) for r in A]
    Ai = np.array([[toi(x) for x in r] for r in A], dtype=object); ci = np.array([toi(x) for x in c], dtype=object); bi = np.array([toi(x) for x in b], dtype=object)
    R = words(lambda x, v: (v @ Ai if x == 'A' else v*ci) >> B, bi, 8)
    C = words(lambda x, v: (Ai @ v if x == 'A' else v*ci) >> B, np.array([1 << B]*n, dtype=object), 8)
    worst = [0, 0]; cnt = [0, 0]; fail = 0
    for l in range(17):
        lr = min(l, 8) if l < 16 else 8; lc = l-lr
        M = np.array([v for _, v in R[lr]], dtype=object) @ np.array([v for _, v in C[lc]], dtype=object).T
        for i, (w, _) in enumerate(R[lr]):
            for j, (u, _) in enumerate(C[lc]):
                q = value(w, u); ex = (q.numerator << B)//q.denominator; e = abs((M[i, j] >> B)-ex); k = l == 16
                cnt[k] += 1; worst[k] = max(worst[k], e); fail += k and e > (1 << (B-200))
    print('%s: %d stages, %d conditions of length <= 15, largest error %s; length 16: %d conditions, %d fail, largest error %s' % (fn.split('/')[-1], n, cnt[0], mp.nstr(mpf(worst[0])/mpf(2)**B, 3), cnt[1], fail, mp.nstr(mpf(worst[1])/mpf(2)**B, 3)), flush=True)
    for side in ('left', 'right'):
        T = (A, c, [mpf(1)]*n) if side == 'left' else ([[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)], [1-c[n-1-i] for i in range(n)], [b[n-1-i] for i in range(n)])
        A1, D1, z = T; K = Num(); F = {}; d = []
        mul = lambda v: [mp.fsum(A1[i][j]*v[j] for j in range(i+1)) for i in range(n)]
        pw = [z]
        for j in range(9): pw.append([x*y for x, y in zip(D1, pw[-1])])
        for k in range(1, 9):
            g = list(F.values()); g = g+[mul(v) for v in g]+[[x*y for x, y in zip(D1, v)] for v in g]; a = mul(pw[k-1]); g.append([k*x-y for x, y in zip(a, pw[k])]); F = colspace(K, g, n); d.append(len(F))
        # P_8 = tQ, Q the Jacobi polynomial of degree 7 for the weight t(1-t): Q = sum (-1)^i C(7,i) C(8+i+1,i+1) t^i up to a factor
        from math import comb
        def Q(m): return [Fr((-1)**i*comb(m, i)*comb(m+2+i, i+1)) for i in range(m+1)]
        for m in (6, 7):
            assert all(sum(x*(Fr(1, i+a+2)-Fr(1, i+a+3)) for i, x in enumerate(Q(m))) == 0 for a in range(m))
        def col(m): return [mp.fsum(mpf(x.numerator)*pw[i+1][s] for i, x in enumerate(Q(m))) for s in range(n)]
        def rows(v):   # largest |r v| over normalized rows on the stages 2..24 orthogonal to F_8
            out = []
            for i in range(1, n-1):
                if i in F: continue
                r = [mpf(0)]*n; r[i] = mpf(1)
                for p, f in F.items():
                    if p < i: r[p] = -f[i]
                m = max(map(abs, r)); out.append(abs(mp.fdot(r, v))/m)
            return len(out), max(out)
        nr, v8 = rows(col(7)); _, v7 = rows(col(6))
        x = col(7); last = [mpf(0)]*n; last[n-1] = mpf(1)
        for p, f in F.items(): last[p] = -f[n-1]
        print('  %-5s d_1..d_8 = %s; a_11, c_1 = %s, %s (type O); last stage: a_nn %s, 1-c_n %s, |column n of A| %s; %d rows on 2..24, |r(P_8)| <= %s, control |r(P_7)| up to %s; row of stage 25 on P_8: %s' % (side, d, mp.nstr(A1[0][0], 2), mp.nstr(D1[0], 2), mp.nstr(A1[n-1][n-1], 2), mp.nstr(1-D1[n-1], 2), mp.nstr(max(abs(A1[i][n-1]) for i in range(n)), 2), nr, mp.nstr(v8, 3), mp.nstr(v7, 3), mp.nstr(mp.fdot(last, x)/max(map(abs, last)), 3)), flush=True)
