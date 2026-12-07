"""Own code (nothing imported from ../../dirk/lower): tableaux (A, C, eta, b) with A lower triangular, exact modulo a prime P.
F_k = columns that have an expression of length <= k in the words w(A,C) eta with polynomial zero; computed from
  F_k = F_{k-1} + A F_{k-1} + C F_{k-1} + <k A C^{k-1} eta - C^k eta>.
Order p of the caterpillar conditions <=> b C^r eta = 1/(r+1) for r <= p-1 and b F_{p-1} = 0."""
import numpy as np
class Ech:
    """growing subspace of F_P^n, echelon form (pivot = first nonzero position)"""
    def __init__(s, P): s.P = P; s.b = {}
    def red(s, v):
        v = [int(x) % s.P for x in v]
        for j in range(len(v)):
            if v[j] and j in s.b:
                f = v[j]; w = s.b[j]; v = [(x - f*y) % s.P for x, y in zip(v, w)]
        return v
    def add(s, v):
        v = s.red(v)
        for j, x in enumerate(v):
            if x: i = pow(x, -1, s.P); s.b[j] = [y*i % s.P for y in v]; return True
        return False
    def copy(s): t = Ech(s.P); t.b = dict(s.b); return t
    def __len__(s): return len(s.b)
    def rows(s): return [s.b[j] for j in sorted(s.b)]
def mv(M, v, P): return [sum(a*x for a, x in zip(r, v) if a) % P for r in M]
def vm(v, M, P): return mv(list(zip(*M)), v, P)
def rank(M, P): e = Ech(P); return sum(e.add(r) for r in M)
def null_left(M, P):
    """basis of {u : u M = 0}"""
    m, n = len(M), len(M[0]); e = [[int(x) % P for x in M[i]] + [int(i == j) for j in range(m)] for i in range(m)]; r = 0
    for c in range(n):
        q = next((i for i in range(r, m) if e[i][c]), None)
        if q is None: continue
        e[r], e[q] = e[q], e[r]; iv = pow(e[r][c], -1, P); e[r] = [x*iv % P for x in e[r]]
        for i in range(m):
            if i != r and e[i][c]: f = e[i][c]; e[i] = [(x - f*y) % P for x, y in zip(e[i], e[r])]
        r += 1
    return [x[n:] for x in e[r:]]
def spaces(A, C, z, K, P):
    """lists E[0..K], F[0..K] of Ech; C is a full matrix"""
    F = Ech(P); Fs = [F.copy()]; pw = [[x % P for x in z]]; new = []
    for k in range(1, K+1):
        cand = [mv(M, v, P) for v in new for M in (A, C)]
        a = mv(A, pw[-1], P); pw.append(mv(C, pw[-1], P)); cand.append([(k*x - y) % P for x, y in zip(a, pw[-1])])
        new = [v for v in cand if F.add(v)]; Fs.append(F.copy())
    Es = []
    for k in range(K+1):
        e = Fs[k].copy()
        for v in pw[:k+1]: e.add(v)
        Es.append(e)
    return Es, Fs, pw
def order(A, C, z, b, pmax, P):
    _, F, pw = spaces(A, C, z, pmax, P); p = 0
    while p < pmax and (p+1)*sum(x*y for x, y in zip(b, pw[p])) % P == 1 and all(sum(x*y for x, y in zip(b, f)) % P == 0 for f in F[p].rows()): p += 1
    return p
def krylov(A, C, z, P):
    e = Ech(P); e.add(z); st = [z]
    while st:
        v = st.pop()
        for M in (A, C):
            w = mv(M, v, P)
            if e.add(w): st.append(w)
    return e
def T(M): return [list(r) for r in zip(*M)]
def restrict(A, C, z, b, P):
    """restriction to U = span of the w z; matrices in a basis of U"""
    B = krylov(A, C, z, P); piv = sorted(B.b); R = [B.b[j] for j in piv]          # reduce fully
    for i in range(len(R)-1, -1, -1):
        for l in range(i):
            f = R[l][piv[i]]
            if f: R[l] = [(x - f*y) % P for x, y in zip(R[l], R[i])]
    co = lambda v: [v[j] % P for j in piv]
    Am = T([co(mv(A, r, P)) for r in R]); Cm = T([co(mv(C, r, P)) for r in R]); return Am, Cm, co(z), [sum(x*y for x, y in zip(b, r)) % P for r in R]
def minimal(A, C, z, b, P):
    """w z span the columns and b w span the rows; dimensions and types do not depend on the basis"""
    A, C, z, b = restrict(A, C, z, b, P); At, Ct, bt, zt = restrict(T(A), T(C), b, z, P); return T(At), T(Ct), zt, bt
def side(A, C, z, K, P):
    """type (O/N) and dim F_0..F_K, dim E_0..E_K"""
    n = len(z); typ = 'O' if rank([list(A[i]) + list(C[i]) for i in range(n)], P) < n else 'N'
    E, F, _ = spaces(A, C, z, K, P); return typ, [len(f) for f in F], [len(e) for e in E]
def both(A, C, z, b, K, P):
    n = len(z); D = [[(int(i == j) - C[j][i]) % P for j in range(n)] for i in range(n)]
    return side(A, C, z, K, P), side(T(A), D, b, K, P)
def lower(typ, p):
    """the claims: lower bounds for dim F_k, k <= floor(p/2) (Lemmas 4 and E); p < 12: Lemma 4 only"""
    q = p//2
    if p < 12: return [max(0, k-2) if typ == 'O' else max(0, k-1) for k in range(q+1)]
    return [([0,0,0,1,2,3,5][k] if k <= 6 else 2*k-7) if typ == 'O' else ([0,0,1,2,3,4][k] if k <= 5 else 2*k-6) for k in range(q+1)]
def Delta(j):
    D = 0
    while D*D + 3*D + 1 < j+1: D += 1
    return D
def check(name, A, c, b, p, P, z=None, exact=True, quiet=False):
    """full test of one method with nodes c: order, reduction to the minimal one, types, dimensions against all claims, and the count"""
    n = len(b); z = z or [1]*n; C = [[c[i] if i == j else 0 for j in range(n)] for i in range(n)]
    assert all(A[i][j] % P == 0 for i in range(n) for j in range(i+1, n)), 'not lower triangular'
    o = order(A, C, z, b, p+1, P); assert o >= p and (o == p or not exact), (name, o)
    M = minimal(A, C, z, b, P); m = len(M[2]); assert order(*M, p, P) == p
    q = p//2; K = min(p-1, q+3); l, r = both(*M, K, P); zeros = sum(A[i][i] % P == 0 for i in range(n))
    for s in (l, r):
        typ, F, E = s; lo = lower(typ, p)
        assert all(F[k] >= lo[k] for k in range(q+1)), (name, typ, F, lo)
        u = p//2 if typ == 'O' else (p-1)//2                                          # uniqueness, Lemma 3
        assert all(E[k] == k+1+F[k] for k in range(u+1)); assert E[q] >= q + F[q]
        for k in range(K):                                                            # Lemma 4(d), Lemma B(i), Lemma D
            if F[k]: assert F[k+1] >= F[k]+1
            if p >= 12 and (7 if typ == 'O' else 6) <= k <= p-6: assert F[k+1] >= F[k]+2, (name, typ, k, F)
        if p >= 12:
            g = [F[k+1]-F[k] for k in range(K)]; k5 = 5 if typ == 'O' else 4
            assert not (g[k5] == 1 and g[k5+1] == 1); assert typ == 'N' or not g[3] == g[4] == g[5] == 1
        for j in range(u-1): D = F[j+2]-F[j]; assert j+1 <= D*D+3*D+1 and D >= j+1-zeros      # Theorem 9, Lemma 5
    dl, dr = l[1], r[1]; tt = l[0] + r[0]                                              # the counts in the proof of Theorem 10
    if p % 2: cnt = q+1+dl[q]+dr[q]+(tt == 'OO')
    else: cnt = {'OO': q+1+max(dl[q]+dr[q-1], dl[q-1]+dr[q]), 'ON': q+1+dl[q]+dr[q-1], 'NO': q+1+dl[q-1]+dr[q], 'NN': q+max(dl[q]+dr[q-1], dl[q-1]+dr[q])}[tt]
    assert m >= cnt
    if not quiet: print(f'{name}: p={p} n={n} minimal {m} types {tt} count {cnt}; dim F: {dl}; rows: {dr}', flush=True)
    return l, r
