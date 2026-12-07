"""Tests from the definitions, exact rational arithmetic unless stated.  Run: python3 test_tableaux.py  (under 1 minute)
1. Extrapolated implicit midpoint (order 2q, q(q+1)/2 stages, all a_ii != 0), implicit Euler (order p), trapezoidal rule: conditions,
   dimensions of E_k, F_k and of the row spaces, pivots (Lemma 5), Theorem 6, its version with zero diagonal entries, Theorem 9.
2. Lemma 7 (growth by one dimension) and Lemma 5 for random lower triangular systems modulo a prime."""
from fractions import Fraction as Q
import random
def add(B, r, P=0):
    r = list(r)
    for j in range(len(r)):
        if r[j]:
            if j in B: f = r[j]; b = B[j]; r = [(x - f*y) % P if P else x - f*y for x, y in zip(r, b)]
            else:
                iv = pow(r[j], -1, P) if P else 1/r[j]; B[j] = [x*iv % P if P else x*iv for x in r]; return True
    return False
def rank(R, P): B = {}; return sum(add(B, r, P) for r in R)
def eigencolumn(B, A, d, P):
    """is there y != 0 in span B with Ay = ka y and Dy = la y ?"""
    rows = list(B.values()); Ar = [mv(A, r, P) for r in rows]
    return any(rank([[(x - ka*y) % P for x, y in zip(u, r)] + [(c - la)*y % P for c, y in zip(d, r)] for u, r in zip(Ar, rows)], P) < len(rows)
               for ka in {A[i][i] for i in range(len(d))} for la in set(d))
def mv(A, v, P=0):
    o = [sum(a*x for a, x in zip(r, v) if a) for r in A]
    return [x % P for x in o] if P else [Q(x) for x in o]
def spaces(A, d, z, K, P=0):
    """echelon bases (pivot -> column) of E_0..E_K and F_0..F_K"""
    F = {}; Fs = [{}]; Es = []; pw = list(z); new = []; pows = [pw]
    for k in range(K):
        cand = []
        for v in new: cand += [mv(A, v, P), [x*y % P if P else x*y for x, y in zip(d, v)]]
        Ap = mv(A, pw, P); pw = [x*y % P if P else x*y for x, y in zip(d, pw)]; pows.append(pw)
        cand.append([((k+1)*x - y) % P if P else (k+1)*x - y for x, y in zip(Ap, pw)]); new = [v for v in cand if add(F, v, P)]; Fs.append(dict(F))
    for k in range(K+1):
        E = dict(Fs[k])
        for v in pows[:k+1]: add(E, v, P)
        Es.append(E)
    return Es, Fs
def extrap(kind, steps, powers):
    """direct sum of m-step composite methods, m in steps; extrapolation weights cancel h^e, e in powers.  kind: midpoint, euler, trapezoid (stages 0..m)"""
    n = len(steps); M = [[Q(1)]*n] + [[Q(1, m)**e for m in steps] for e in powers]; rhs = [Q(1)] + [Q(0)]*(n-1)
    M = [r + [x] for r, x in zip(M, rhs)]
    for i in range(n):
        p = next(r for r in range(i, n) if M[r][i]); M[i], M[p] = M[p], M[i]; f = M[i][i]; M[i] = [x/f for x in M[i]]
        for r in range(n):
            if r != i: f = M[r][i]; M[r] = [x - f*y for x, y in zip(M[r], M[i])]
    W = [M[i][n] for i in range(n)]
    A = []; b = []; off = 0; tot = sum(m + (kind == 'trapezoid') for m in steps)
    for m, w in zip(steps, W):
        h = Q(1, m)
        if kind == 'trapezoid':
            for i in range(m+1):
                r = [Q(0)]*tot
                for j in range(i+1): r[off+j] = (h/2 if j in (0, i) else h) if i else Q(0)
                A.append(r)
            b += [w*(h/2 if j in (0, m) else h) for j in range(m+1)]; off += m+1
        else:
            for i in range(m):
                r = [Q(0)]*tot
                for j in range(i+1): r[off+j] = h if j < i or kind == 'euler' else h/2
                A.append(r)
            b += [w*h]*m; off += m
    return A, [sum(r) for r in A], b
def caterpillar_order(A, c, b, pmax):
    """largest p <= pmax such that b w 1 = <w(J,t)1> for all words of length <= p-1"""
    level = [([Q(1)]*len(b), [Q(1)])]; p = 0
    while p < pmax:
        for v, P in level:
            if sum(x*y for x, y in zip(b, v)) != sum(a/(i+1) for i, a in enumerate(P)): return p
        p += 1; seen = {}
        for v, P in level:
            for w in ((mv(A, v), [Q(0)] + [a/(i+1) for i, a in enumerate(P)]), ([x*y for x, y in zip(c, v)], [Q(0)] + P)): seen[(tuple(w[0]), tuple(w[1]))] = w
        level = list(seen.values())
    return p
def tree_order(A, b, pmax):
    """classical order, all rooted trees: stage vectors u of trees with density"""
    s = len(b); T = {1: [([Q(1)]*s, 1)]}          # order -> list of (product over children of A u, gamma)
    def forests(total, mx):                         # multisets of trees with total order
        if total == 0: yield [Q(1)]*s, 1; return
        for o in range(min(total, mx[0]), 0, -1):
            for idx in range((mx[1] if o == mx[0] else len(AT[o])-1), -1, -1):
                u, g = AT[o][idx]
                for v, g2 in forests(total-o, (o, idx)): yield [x*y for x, y in zip(u, v)], g*g2
    AT = {}
    for n in range(1, pmax+1):
        if n > 1: T[n] = [(v, n*g) for v, g in forests(n-1, (n-1, len(AT[n-1])-1))]
        for u, g in T[n]:
            if sum(x*y for x, y in zip(b, u)) != Q(1, g): return n-1
        AT[n] = [(mv(A, u), g) for u, g in T[n]]
    return pmax
def transpose(A, c, b):
    n = len(b); return [[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)], [1-x for x in c][::-1], b[::-1]
def checks(name, A, c, b, p):
    n = len(b); q = (p-1)//2
    for side, (M, d, z) in (('columns', (A, c, [Q(1)]*n)), ('rows', transpose(A, c, b))):
        E, F = spaces(M, d, z, min(q+2, p-1)); dims = [len(f) for f in F]; Z = {i for i in range(n) if not M[i][i]}
        for k in range(q+1): assert len(E[k]) == k+1+len(F[k])
        for j in range(len(E)-2): assert set(E[j]) - Z <= set(F[j+2]), (name, side, j)          # Lemma 5
        for j in range(q-1):
            D = dims[j+2]-dims[j]; G = set(E[j]) - set(F[j]); assert len(G) == j+1
            assert D >= j+1-len(G & Z) and j+1 <= D*D+3*D+1
        print(f'  {name}, {side}: n = {n}, p = {p}, zero diagonal entries {len(Z)}, dim F_0.. = {dims}')
        if not Z: assert all(dims[k] >= k*k//4 for k in range(min(q+3, len(dims))))
if __name__ == '__main__':
    for q in range(1, 6):
        A, c, b = extrap('midpoint', range(1, q+1), [2*i for i in range(1, q)])
        if q <= 4: assert caterpillar_order(A, c, b, 2*q+1) == 2*q
        if q <= 4: assert tree_order(A, b, min(2*q+1, 8)) == min(2*q, 8)
        assert len(b) == q*(q+1)//2; checks('midpoint', A, c, b, 2*q)
    for p in range(2, 7):
        A, c, b = extrap('euler', range(1, p+1), range(1, p)); assert caterpillar_order(A, c, b, p+1) == p; checks('implicit Euler', A, c, b, p)
    for q in range(2, 5):
        A, c, b = extrap('trapezoid', range(1, q+1), [2*i for i in range(1, q)]); assert caterpillar_order(A, c, b, 2*q+1) >= 2*q; checks('trapezoid', A, c, b, 2*q)
    # random systems
    random.seed(3); P = 10007; used = {'O': 0, 'N': 0}; tot = 0
    for trial in range(60000):
        n = random.randint(4, 9); typ = random.choice('ON'); nodes = [random.randrange(P) for _ in range(random.randint(1, 3))] + [0]; diag = [0] + [random.randrange(1, P) for _ in range(random.randint(0, 2))]; dens = random.choice((.3, .5, 1))
        A = [[(random.choice(diag) if i == j else random.randrange(1, P) if random.random() < dens else 0) if j <= i else 0 for j in range(n)] for i in range(n)]
        d = [random.choice(nodes) for _ in range(n)]; z = [1]*n
        if typ == 'O': A[0][0] = d[0] = 0
        else: A[0][0] = d[0] = d[0] or 1
        for i in range(1, n): A[i][0] = (d[i] - sum(A[i][1:i+1])) % P
        # z cyclic?
        B = {}; st = [z]; add(B, z, P)
        while st:
            v = st.pop()
            for w in (mv(A, v, P), [x*y % P for x, y in zip(d, v)]):
                if add(B, w, P): st.append(w)
        if len(B) < n: continue
        if typ == 'N':      # no row u != 0 with uA = 0 and uD = 0
            if rank([A[i] + [d[i] if i == j else 0 for j in range(n)] for i in range(n)], P) < n: continue
        tot += 1; o = 1 if typ == 'O' else 0; E, F = spaces(A, d, z, 8, P)
        Zs = {i for i in range(n) if not A[i][i]}
        for j in range(7): assert set(E[j]) - Zs <= set(F[j+2])
        assert len(F[3 if o else 2]) >= 1 or n == 1
        for k in range(3 if o else 2, 8):
            a = len(F[k])
            if not a or len(F[k+1]) != a+1: continue
            if eigencolumn(F[k], A, d, P): continue          # excluded for methods by Lemma 4(a)
            assert sorted(F[k]) == list(range(o, o+a)) and sorted(F[k+1]) == list(range(o, o+a+1)), (typ, k, sorted(F[k]), sorted(F[k+1])); used[typ] += 1
    print('random systems:', tot, 'cyclic; growth by one dimension verified:', used); assert min(used.values()) > 200
    print('all assertions hold')
