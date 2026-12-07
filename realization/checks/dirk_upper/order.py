"""Order tests from (A, b) only: c = A1.  Own code of the checker."""
import numpy as np
from fld import Field

def trees(maxn):
    """rooted trees as (children list with indices in non-increasing order); lists by order"""
    T = []; byo = {1: [0]}; T.append((1, ()))
    for n in range(2, maxn + 1):
        new = []
        def rec(rest, maxidx, ch):
            if rest == 0: new.append((n, tuple(ch))); return
            for i in range(min(maxidx, len(T) - 1), -1, -1):
                if T[i][0] <= rest: rec(rest - T[i][0], i, ch + [i])
        rec(n - 1, len(T) - 1, [])
        byo[n] = list(range(len(T), len(T) + len(new))); T.extend(new)
    return T, byo

def tree_test(F, A, b, maxn):
    """number of violated conditions for each order 1..maxn"""
    T, byo = trees(maxn); s = len(b); dens = []; AP = []; bad = {}
    one = F.num(1)
    for n in range(1, maxn + 1):
        bad[n] = [0, len(byo[n])]
        for i in byo[n]:
            v = F.arr([one] * s); g = n
            for c in T[i][1]: v = F.red(v * AP[c]); g *= dens[c]
            dens.append(g)
            if F.dot(b, v) != F.num(1, g): bad[n][0] += 1
            if n < maxn: AP.append(F.dot(A, v))
    return bad

def linear_test(F, A, b, maxp):
    """largest p <= maxp with b w(A,C)1 = <w^> for |w| <= p-1 (all words)"""
    s = len(b); c = F.red(A.sum(axis=1)) if F.P == 0 else (A % F.P).sum(axis=1) % F.P; D = maxp + 1
    def ap(M):
        X = M[:, :s]; Q = M[:, s:]; AX = F.dot(X, A.T); CX = F.red(X * c)
        JQ = F.zeros(*Q.shape); tQ = F.zeros(*Q.shape)
        for d in range(D - 1): JQ[:, d + 1] = F.red(Q[:, d] * F.num(1, d + 1)); tQ[:, d + 1] = Q[:, d]
        return np.concatenate([np.concatenate([AX, JQ], axis=1), np.concatenate([CX, tQ], axis=1)])
    M = F.zeros(1, s + D); M[0, :s + 1] = F.num(1)
    chk = np.concatenate([b, F.arr([F.red(-F.num(1, d + 1)) for d in range(D)])])
    for l in range(maxp):
        if any(v != 0 for v in F.dot(M, chk)): return l
        M = F.rref(np.concatenate([M, ap(M)]))[0]
    return maxp

def series_test(F, A, b, maxp, seed=0):
    """y' = h f(y), dimension 2: f1 = cubic polynomial + 1/(1+a y1+b y2), f2 = quadratic + exp-like series u with u'=...
    returns the largest p <= maxp with y1 - y(1) = O(h^(p+1)).  All vertices may have any number of children."""
    import random
    R = random.Random(seed); P = F.P; assert P
    s = len(b); q = [R.randrange(1, P) for _ in range(30)]
    class Ser:                                                  # online evaluation of f on truncated series (m x s arrays)
        def __init__(o, w): o.y = [[], []]; o.m = {}; o.inv = []; o.w = w; o.sq = {}
        def conv(o, X, Y, m):
            t = np.zeros(o.w, dtype=np.int64)
            for i in range(m + 1): t = (t + X[i] * Y[m - i]) % P
            return t
        def f(o, m):
            """coefficient of h^m of f(y), given y up to h^m"""
            y1, y2 = o.y
            for k, (X, Y) in dict(a=(y1, y1), b=(y1, y2), c=(y2, y2)).items(): o.m.setdefault(k, []).append(o.conv(X, Y, m))
            cub = [(o.conv(o.m['a'], y1, m)), o.conv(o.m['b'], y2, m), o.conv(o.m['c'], y2, m), o.conv(o.m['a'], y2, m)]
            d0 = lambda i: (q[0] * y1[i] + q[1] * y2[i]) % P    # denominator 1 + q0 y1 + q1 y2, inverse series
            if m == 0: o.den0 = np.array([pow(int((1 + v) % P), -1, P) for v in d0(0)], dtype=np.int64); o.inv.append(o.den0)
            else:
                t = np.zeros(o.w, dtype=np.int64)
                for i in range(1, m + 1): t = (t + d0(i) * o.inv[m - i]) % P
                o.inv.append((-t * o.den0) % P)
            inv2 = o.conv(o.inv, y1, m)
            base = [np.full(o.w, int(m == 0), dtype=np.int64), y1[m], y2[m], o.m['a'][m], o.m['b'][m], o.m['c'][m]] + cub + [o.inv[m], inv2]
            out = []
            for k in (0, 1):
                t = np.zeros(o.w, dtype=np.int64)
                for i, v in enumerate(base): t = (t + q[2 + 12 * k + i] * v) % P
                out.append(t)
            return out
    y0 = [R.randrange(1, P) for _ in range(2)]
    ex = Ser(1); st = Ser(s)
    for d in (0, 1): ex.y[d].append(np.array([y0[d]], dtype=np.int64)); st.y[d].append(np.full(s, y0[d], dtype=np.int64))
    for m in range(maxp):
        fe = ex.f(m); fs = st.f(m)                              # k = h f(U): coefficient of h^(m+1)
        for d in (0, 1):
            e1 = fe[d] * pow(m + 1, -1, P) % P; ex.y[d].append(e1)
            if F.dot(b, fs[d]) != e1[0]: return m
            st.y[d].append(F.dot(A, fs[d]))
    return maxp
