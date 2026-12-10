"""Independent verifier of effective order (written from scratch).
Trees: nested sorted tuples, () = single vertex.  Group product (chi*psi)(t) =
sum over root-containing subtrees R of t (incl. empty and t) chi(forest t\\R) psi(R)
= 'chi first, then psi'."""
import sys, itertools, functools
import numpy as np
from mpmath import mp, mpf
mp.dps = 100

def order(t): return 1 + sum(order(c) for c in t)
@functools.lru_cache(None)
def trees_of(n):
    if n == 1: return [()]
    out = set()
    def parts(m, maxc):  # multisets of children with total order m, each tree index-sorted
        pass
    # generate children multisets by partitions of n-1 into orders
    def rec(rem, minkey, cur):
        if rem == 0: out.add(tuple(sorted(cur))); return
        for k in range(1, rem+1):
            for c in trees_of(k):
                rec_key = (k, c)
                if rec_key < minkey: continue
                rec(rem-k, rec_key, cur+[c])
    rec(n-1, (0, ()), [])
    return sorted(out, key=lambda t: repr(t))
def all_trees(p): return [t for n in range(1, p+1) for t in trees_of(n)]
def is_cat(t):
    nl = [c for c in t if c != ()]
    return len(nl) <= 1 and all(is_cat(c) for c in nl)
@functools.lru_cache(None)
def gamma(t):
    g = order(t)
    for c in t: g *= gamma(c)
    return g
@functools.lru_cache(None)
def trunks(t):
    """all (pruned tuple, trunk) with trunk a root-containing subtree of t"""
    res = [((), ())]
    # build children one at a time
    parts = [((), [])]  # (pruned, trunk children list)
    for c in t:
        new = []
        for pr, tc in parts:
            new.append((pr + (c,), tc))                 # cut edge to c
            for (p2, tr2) in trunks(c):                 # keep edge
                new.append((pr + p2, tc + [tr2]))
        parts = new
    return [(tuple(sorted(pr)), tuple(sorted(tc))) for pr, tc in parts]
def proper_cuts(t):
    return [(P, R) for P, R in trunks(t) if len(P) > 0]   # P nonempty (R always nonempty)

def weights(A, b, trs):
    s = len(b); one = [mpf(1)]*s
    Phi = {}; APhi = {}
    for t in trs:  # trs sorted by order
        v = list(one)
        for c in t:
            w = APhi[c]; v = [v[i]*w[i] for i in range(s)]
        Phi[t] = v
        APhi[t] = [sum(A[i][j]*v[j] for j in range(s)) for i in range(s)]
    return {t: sum(b[i]*Phi[t][i] for i in range(s)) for t in trs}

def prod_forest(f, P):
    r = mpf(1)
    for t in P: r *= f[t]
    return r

def star(chi, psi, t):
    tot = chi[t] + psi[t]
    for P, R in proper_cuts(t): tot += prod_forest(chi, P)*psi[R]
    return tot

def solve_beta(alpha, p, restrict=None):
    """returns beta dict, residual dict per order (max |gamma*r|), residual r(t)"""
    e = {t: mpf(1)/gamma(t) for t in all_trees(p+1)}
    sel = (lambda t: True) if restrict is None else restrict
    beta = {(): mpf(0)}
    resid = {}
    for n in range(2, p+1):
        T = [t for t in trees_of(n) if sel(t)]
        U = [u for u in trees_of(n-1) if sel(u)]
        ui = {u: k for k, u in enumerate(U)}
        for u in U: beta[u] = mpf(0)
        # r(t) at beta(n-1) = 0
        c = []
        rows = []
        for t in T:
            r = alpha[t] - e[t]
            row = {}
            for P, R in proper_cuts(t):
                bP = prod_forest(beta, P); bR = beta[R]
                r += prod_forest(alpha, P)*bR - bP*e[R]
                if P == ((),) and order(R) == n-1: row[ui[R]] = row.get(ui[R], 0) + 1
                if len(P) == 1 and order(P[0]) == n-1 and R == (): row[ui[P[0]]] = row.get(ui[P[0]], 0) - 1
            c.append(r); rows.append(row)
        if n == 2 or not U:
            r = c
        else:
            L = np.zeros((len(T), len(U)))
            for i, row in enumerate(rows):
                for j, v in row.items(): L[i, j] = v
            assert np.linalg.matrix_rank(L) == len(U), ("L rank deficient", n)
            Pi = np.linalg.pinv(L)
            x = [mpf(0)]*len(U); r = list(c)
            for it in range(40):
                sc = max(abs(v) for v in r)
                if sc == 0: break
                dx = Pi @ np.array([float(v/sc) for v in r])
                x = [x[j] - sc*mpf(float(dx[j])) for j in range(len(U))]
                r = [c[i] + sum(v*x[j] for j, v in rows[i].items()) for i in range(len(T))]
                if sc*float(np.max(np.abs(dx))) < mpf(10)**(-mp.dps+5)*max(1, max(abs(v) for v in x)): break
            for u, v in zip(U, x): beta[u] = v
        resid[n] = max([abs(gamma(t)*r[i]) for i, t in enumerate(T)] + [mpf(0)])
    return beta, resid

def effective_order(A, b, pmax, restrict=None):
    trs = all_trees(pmax+1) if restrict is None else [t for t in all_trees(pmax+1) if restrict(t)]
    al = weights(A, b, trs)
    d1 = abs(al[()] - 1)
    beta, resid = solve_beta(al, pmax+1 if False else pmax, restrict) if False else solve_beta(al, pmax, restrict)
    return al, d1, resid

def load(fn):
    A = {}; b = {}; s = 0
    for ln in open(fn):
        w = ln.split()
        if not w or w[0] == '#': continue
        if w[0] == 'a': A[(int(w[1]), int(w[2]))] = mpf(w[3]); s = max(s, int(w[1]))
        elif w[0] == 'b': b[int(w[1])] = mpf(w[2]); s = max(s, int(w[1]))
    AA = [[A.get((i+1, j+1), mpf(0)) for j in range(s)] for i in range(s)]
    bb = [b.get(i+1, mpf(0)) for i in range(s)]
    return AA, bb
