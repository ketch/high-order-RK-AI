"""Exact test (mod a prime) of the general two-step block argument (A^2 = 0 on blocks), from the definitions.
Run: python3 test_interval.py     (one core, under one minute)
Rows are lists over F_P; a subspace of rows is stored as {last nonzero index: row}, rows reduced from the right."""
import random, sys
P = 2147483629
def addl(B, r):
    r = r[:]
    for j in range(len(r) - 1, -1, -1):
        if r[j]:
            if j in B: f = r[j]; b = B[j]; r = [(x - f*y) % P for x, y in zip(r, b)]
            else: iv = pow(r[j], -1, P); B[j] = [x*iv % P for x in r]; return True
    return False
def inspan(B, r): return not addl(dict(B), r)
def addf(B, r):
    r = r[:]
    for j in range(len(r)):
        if r[j]:
            if j in B: f = r[j]; b = B[j]; r = [(x - f*y) % P for x, y in zip(r, b)]
            else: iv = pow(r[j], -1, P); B[j] = [x*iv % P for x in r]; return True
    return False
def perp(cols, n):
    """rows of length n orthogonal to the given columns, echelon by last index"""
    B = {}
    for c in cols: addf(B, c)
    piv = sorted(B)                       # reduce fully
    for a in piv:
        for b in piv:
            if b < a and B[b][a]: f = B[b][a]; B[b] = [(x - f*y) % P for x, y in zip(B[b], B[a])]
    R = {}
    for s in range(n):
        if s not in B:
            v = [0]*n; v[s] = 1
            for a in piv: v[a] = -B[a][s] % P
            assert addl(R, v)
    return R
def mv(A, v): return [sum(a*x for a, x in zip(r, v) if a and x) % P for r in A]
def vm(v, A):
    out = [0]*len(v)
    for x, r in zip(v, A):
        if x: out = [(o + x*a) % P if a else o for o, a in zip(out, r)]
    return out
def spaces(A, d, z, K):
    """spanning sets of F_1..F_K and E'_1..E'_K"""
    F = [[]]; pw = [z]; new = []; B = {}; allF = []
    for k in range(1, K + 1):                                  # F_k from F_{k-1}
        cand = [mv(A, v) for v in new] + [[x*y % P for x, y in zip(d, v)] for v in new]
        nxt = [x*y % P for x, y in zip(d, pw[-1])]; iv = pow(k, -1, P)
        cand.append([(x - iv*y) % P for x, y in zip(mv(A, pw[-1]), nxt)]); pw.append(nxt)
        new = [v for v in cand if addf(B, v)]; allF = allF + new; F.append(allF)
    return F, [F[k] + pw[1:k+1] for k in range(K + 1)]
stat = dict(intervals=0, nonempty=0, tight=0, maxq=0)
def check(A, d, z, K, o, name, p=None, show=False):
    """drop stage 1 if o = 1.  Block argument for all k <= K-2"""
    n = len(d); F, E = spaces(A, d, z, K)
    if o: assert all(v[0] == 0 for v in E[K])
    cut = lambda S: [v[o:] for v in S]
    A1 = [r[o:] for r in A[o:]]; d1 = d[o:]; m = n - o
    V = [perp(cut(S), m) for S in F]; X = [perp(cut(S), m) for S in E]; res = []
    for k in range(1, K - 1):
        dF = [m - len(V[j]) for j in range(k, k + 3)]; g, G = dF[1] - dF[0], dF[2] - dF[0]
        Pi = set(V[k]) - set(X[k]); N = len(Pi)
        bad = sorted((set(V[k]) - set(V[k+2])) | (set(X[k]) - set(X[k+2])))
        assert set(X[k]) <= set(V[k]) and len(bad) <= 2*G + 2
        edges = [-1] + bad + [m]; tot = 0
        for a, b in zip(edges, edges[1:]):
            I = [s for s in V[k] if a < s < b]; q = len(set(I) & Pi); stat['intervals'] += 1
            # free stages up to a
            fr = len([s for s in set(V[k]) - set(V[k+1]) if s <= a]); tot += q
            assert q <= 2*(fr + 1), (name, k, a, b, q, fr)
            if q:
                stat['nonempty'] += 1; stat['tight'] += q == 2*(fr + 1); stat['maxq'] = max(stat['maxq'], q)
                S = {}                                           # V_a + X_b
                for s, r in V[k].items():
                    if s <= a: addl(S, r)
                for s, r in X[k].items():
                    if s < b: addl(S, r)
                for s, r in V[k+2].items():
                    if s < b: assert inspan(S, vm(vm(r, A1), A1)), (name, k, 'A^2 not 0')
        assert tot + len([s for s in bad if s in Pi]) == N <= 2 + 4*(G + 1)*(g + 1) + G, (name, k)
        if p and k <= p - 3: assert N >= min(k, p - k), (name, k, N)
        res.append((k, dF[0], g, G, N))
    if show: print(name, 'n =', n, ' (k, d_k, g, G, dim of functionals):', res)
def extrap(p, ns):
    """Euler extrapolation with step numbers ns; returns A, c, b with the first stage shared"""
    n = 1 + sum(x - 1 for x in ns); A = [[0]*n for _ in range(n)]; c = [0]*n; b = [0]*n; i = 1
    for x in ns:
        h = pow(x, -1, P); w = 1
        for y in ns:
            if y != x: w = w*x*pow(x - y, -1, P) % P
        idx = [0] + list(range(i, i + x - 1)); i += x - 1
        for l, s in enumerate(idx):
            b[s] = (b[s] + w*h) % P
            if l: c[s] = l*h % P
            for t in idx[:l]: A[s][t] = h
    return A, c, b
def transpose(A, c, b):
    n = len(c); return [[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)], [(1 - x) % P for x in c][::-1], b[::-1]
if __name__ == '__main__':
    for p in (6, 8, 9, 10):
        A, c, b = extrap(p, range(1, p + 1))
        assert all(sum(r) % P == x for r, x in zip(A, c))
        for j in range(p): assert sum(x*pow(y, j, P) for x, y in zip(b, c)) % P == pow(j + 1, -1, P)
        check(A, c, [1]*len(c), p - 1, 1, f'extrapolation p={p} columns', p, True)
        At, dt, zt = transpose(A, c, b)
        check(At, dt, zt, p - 1, 0, f'extrapolation p={p} rows', p, True)
    random.seed(1); R = random.randrange
    for trial in range(1500):                       # random systems: no order conditions at all
        n = R(5, 15); nodes = [R(P) for _ in range(R(1, 5))] + [0]; dens = random.choice((.2, .4, .7, 1))
        A = [[R(1, P) if j < i and random.random() < dens else 0 for j in range(n)] for i in range(n)]
        check(A, [random.choice(nodes) for _ in range(n)], [R(P) for _ in range(n)], R(4, 9), 0, 'random')
    print('statistics', stat); print('all assertions hold')
