"""D. K. Zhang's DIRK method of order 13 with 18 stages (dzhang314/RKResearch, ai-generated/research/dirk13-eighteen-repeated-pair-real).  NUMERICAL: 165 digits, ball arithmetic of
his replay.py for the coefficients, then own code with mpmath: order conditions, dimensions of F_k and of the row spaces by elimination with full pivoting (gaps are printed), types.
python3 zhang13.py DIR    DIR = folder that contains the two folders dirk13-eighteen-repeated-pair-real and dirk13-two-free-copy-eight-bank (needs python-flint, sympy, mpmath)"""
import sys, os
sys.dont_write_bytecode = True; sys.path.insert(0, os.path.join(sys.argv[1], 'dirk13-eighteen-repeated-pair-real'))
import replay
from mpmath import mp, mpf, mpmathify
A, b = replay.make(); mp.dps = 100
f = lambda x: mpf(x.mid().str(120, radius=False)); err = max(float(x.rad()) for r in A+[b] for x in r); print('largest radius of a coefficient %.1e' % err)
A = [[f(x) for x in r] for r in A]; b = [f(x) for x in b]; n = len(b); c = [sum(r) for r in A]; p = 13
seen = [mpf(0), mpf(1)]                                   # largest vector treated as 0, smallest treated as nonzero
def big(v):
    m = max(map(abs, v))
    if m < mpf(10)**-30: seen[0] = max(seen[0], m); return False
    seen[1] = min(seen[1], m); return True
def rank(V):
    """full pivoting on normalized vectors; returns rank, smallest accepted pivot, largest rejected entry"""
    V = [[x/max(map(abs, v)) for x in v] for v in V if big(v)]; acc = mpf(1); r = 0
    while True:
        m, i, j = max(((abs(x), i, j) for i, v in enumerate(V) for j, x in enumerate(v)), default=(mpf(0), 0, 0))
        if m < mpf(10)**-30: return r, acc, m
        acc = min(acc, m); w = V.pop(i); V = [[x - v[j]/w[j]*y for x, y in zip(v, w)] for v in V]; r += 1
def basis(V):
    """independent subset, by the same elimination with stored vectors"""
    out = []; E = []
    for v0 in V:
        if not big(v0): continue
        s = max(map(abs, v0))
        v = [x/s for x in v0]
        for w, j in E: g = v[j]/w[j]; v = [x - g*y for x, y in zip(v, w)]
        j = max(range(n), key=lambda i: abs(v[i]))
        if abs(v[j]) > mpf(10)**-30: E.append((v, j)); out.append([x/s for x in v0])
    return out
def mv(M, v): return [sum(a*x for a, x in zip(r, v)) for r in M]
def side(M, d, z, K, w):
    F = []; new = []; pw = z; dims = [0]; lo, hi = mpf(1), mpf(0); res = mpf(0)
    for k in range(1, K+1):
        a = mv(M, pw); pw = [x*y for x, y in zip(d, pw)]; cand = [u for v in new for u in (mv(M, v), [x*y for x, y in zip(d, v)])] + [[k*x - y for x, y in zip(a, pw)]]
        res = max([res] + [abs(sum(x*y for x, y in zip(w, v))) for v in cand]) if k <= p-1 else res
        G = basis(F + cand); new = G[len(F):]; F = G; r, x, y = rank(F + cand); assert r == len(F); lo = min(lo, x); hi = max(hi, y); dims.append(r)
    return dims, lo, hi, res
quad = max(abs(sum(x*y**r for x, y in zip(b, c)) - mpf(1)/(r+1)) for r in range(p)); print('quadrature residual', mp.nstr(quad, 3))
At = [[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)]; ct = [1-x for x in c][::-1]; one = [mpf(1)]*n; bt = b[::-1]; types = ''; D = []
for nm, M, d, z, w in (('columns', A, c, one, b), ('rows', At, ct, bt, one)):
    dims, lo, hi, res = side(M, d, z, 12, w); t = 'O' if rank([M[i] + [d[i] if i == j else mpf(0) for j in range(n)] for i in range(n)])[0] < n else 'N'
    print(nm, 'type', t, 'dim F_0..F_12 =', dims, ' smallest pivot', mp.nstr(lo, 3), ' largest rejected', mp.nstr(hi, 3), ' max |pairing of F_k, k <= 12|', mp.nstr(res, 3)); types += t; D.append(dims)
    assert res < mpf(10)**-35 and lo > mpf(10)**-25 and hi < mpf(10)**-35
print('largest vector treated as zero', mp.nstr(seen[0], 3), ' smallest treated as nonzero', mp.nstr(seen[1], 3)); assert seen[0] < mpf(10)**-38 and seen[1] > mpf(10)**-20
print('nonzero diagonal entries at', [i+1 for i in range(n) if abs(A[i][i]) > mpf(10)**-30]); cnt = 7 + D[0][6] + D[1][6] + (types == 'OO')
print('types', types, 'count', cnt, 'stages', n); assert cnt <= n and quad < mpf(10)**-35
low = {'O': [0,0,0,1,2,3,5], 'N': [0,0,1,2,3,4,6]}
for t, d in zip(types, D): assert all(x >= y for x, y in zip(d, low[t])); assert d[7] >= d[6]+1
