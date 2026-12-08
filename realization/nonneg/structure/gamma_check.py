"""Positivity coefficient gamma(A,b) (Fekete, Ketcheson, Loczi 2018), checks for NOTES.md, Section 2.
1. Criterion (T) against the polynomials P_i themselves, computed symbolically from the recursion of the stages
   (not from the path formula), for all zero patterns of extended tableaux with s = 3 and random ones with s = 4.
2. Numerical size of gamma for the exact 7-stage method of order 5: P_i is multilinear, so its minimum on a cube is attained
   at a vertex; P_1 by enumeration of 2^14 vertices, P_2 by 2^21, higher i by random descent (upper bounds for gamma only).
Run: python3 gamma_check.py"""
import itertools, random
import numpy as np, sympy as sp
def polys(A, b):
    """coefficients P_0..P_s of u_{k-i}, from the definition; x[l][m]: stage l in cell k-m"""
    s = len(b); x = [[sp.Symbol('x%d_%d' % (l, m)) for m in range(s+1)] for l in range(s)]
    from functools import lru_cache
    @lru_cache(None)
    def Y(l, m):   # stage l in cell k-m as list of coefficients of u_k, u_{k-1}, ... u_{k-s}
        v = [sp.Integer(int(i == m)) for i in range(s+1)]
        for q in range(l):
            if A[l][q] != 0:
                d = diff(q, m); v = [v[i]+A[l][q]*d[i] for i in range(s+1)]
        return tuple(sp.expand(t) for t in v)
    @lru_cache(None)
    def diff(q, m):
        if m+1 > s: y1 = tuple([sp.Integer(0)]*(s+1))      # influences cells beyond k-s only
        else: y1 = Y(q, m+1)
        y0 = Y(q, m); return tuple(sp.expand(x[q][m]*(y1[i]-y0[i])) for i in range(s+1))
    v = [sp.Integer(int(i == 0)) for i in range(s+1)]
    for q in range(s):
        if b[q] != 0: d = diff(q, 0); v = [v[i]+b[q]*d[i] for i in range(s+1)]
    vs = [y for r in x for y in r]
    return [sp.Poly(sp.expand(t), *vs) for t in v]
def minimal_ok(P):
    for f in P:
        T = [(frozenset(i for i, e in enumerate(m) if e), c) for m, c in f.terms() if c != 0]
        assert all(max(m) <= 1 for m, _ in f.terms())
        for m, c in T:
            if c < 0 and not any(n < m for n, _ in T): return False
    return True
def critT(A, b):
    s = len(b); G = [list(r)+[0] for r in A]+[list(b)+[0]]
    e = lambda i, j: G[i][j] != 0
    return all(e(h, j) or e(i, l) for h in range(s+1) for i in range(h) if e(h, i) for j in range(i) if e(i, j) for l in range(j) if e(j, l))
def reachable(A, b):
    s = len(b); R = set(i for i in range(s) if b[i] != 0)
    for i in reversed(range(s)):
        if i in R: R |= set(j for j in range(i) if A[i][j] != 0)
    return len(R) == s
def part1():
    random.seed(1); cnt = [0, 0]
    def test(s, bits, signs=None):
        E = [(i, j) for i in range(s+1) for j in range(i)]
        G = [[0]*s for _ in range(s+1)]
        for (i, j), t, sg in zip(E, bits, signs or [1]*len(E)): G[i][j] = t*sg*sp.Rational(random.randint(1, 9), random.randint(1, 9))
        A, b = G[:s], G[s]
        if not reachable(A, b): return
        ok = minimal_ok(polys(A, b)); nonneg = all(v >= 0 for r in G for v in r)
        assert ok == (nonneg and critT(A, b)), (A, b, ok); cnt[ok] += 1
    for bits in itertools.product([0, 1], repeat=6): test(3, bits)
    for _ in range(60): test(4, [random.random() < .7 for _ in range(10)])
    for _ in range(40): test(3, [random.random() < .8 for _ in range(6)], [random.choice([1, 1, 1, -1]) for _ in range(6)])
    print('criterion agrees with the polynomials; numbers of tableaux with gamma = 0 and > 0:', cnt)
def part2():
    from order5_example import method
    A, b = method(); A = np.array(A, float); b = np.array(b, float); s = 7
    V = np.array(list(itertools.product([0, 1], repeat=s)), float)
    def mats(d):
        R = [np.linalg.inv(np.eye(s)+A*(d*v)) for v in V]
        rows = np.array([(b*(d*v))@r for v, r in zip(V, R)]); M = np.array([r@(A*(d*v)) for v, r in zip(V, R)]); w = np.array([r.sum(1) for r in R])
        return rows, M, w
    rng = np.random.default_rng(0)
    def mins(d, nmax, tries=300):
        rows, M, w = mats(d); out = [(1-rows.sum(1)).min()]
        out.append((rows@w.T).min())
        rm = np.einsum('ai,bij->abj', rows, M).reshape(-1, s); out.append((rm@w.T).min())
        for n in range(3, nmax+1):      # alternate exact minimization over one cell at a time
            best = 0
            for _ in range(tries):
                idx = rng.integers(128, size=n+1); old = None
                for sweep in range(6):
                    for m in range(n+1):
                        L = rows[idx[0]] if m > 0 else None
                        for q in range(1, min(m, n)): L = L@M[idx[q]]
                        r = w[idx[n]] if m < n else None
                        for q in range(n-1, m, -1): r = M[idx[q]]@r
                        val = rows@r if m == 0 else (w@L if m == n else (M@r)@L)
                        idx[m] = val.argmin(); cur = val.min()
                    if cur == old: break
                    old = cur
                best = min(best, cur)
            out.append(best)
        return out
    for d in (0.05, 0.1, 0.13, 0.15, 0.2, 0.3, 0.5): print(d, ['%.1e' % v for v in mins(d, 7, 60)], flush=True)
if __name__ == '__main__': part1(); part2()
