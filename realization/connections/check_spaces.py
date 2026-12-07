"""Checks for CONNECTIONS.md, Sections 1 and 2 (word spaces).   python3 check_spaces.py
Z_k  (written F_k in PLAN.md): word combinations of length <= k with exact polynomial 0, applied to 1.
(a) exact rationals, random explicit tableaux: F_k = span{w q_j 1: |w|+j<=k, 2<=j} = span{u R v 1: |u|+|v|<=k-2},
    q_j = A C^(j-1) - C^j/j, R = CA - AC - A^2.
(b) exact rationals, 8-stage continuous order-5 tableau (Owren-Zennaro): dim E_4 = 8 = 5 + dim F_4.
(c) high precision, stored 13-stage order-9 tableaux: full left space Vfull_j = {L q: deg q <= j+1, exact functional 0}
    against V_j generated from h1, h2 (PLAN.md), and dim E_k + dim Vfull_j <= s for j+k+2 <= p."""
import json, random, sys, os, itertools
from fractions import Fraction as Q
import mpmath as mp
mp.mp.dps = 140

def rank(rows, tol=None):
    rows = [list(r) for r in rows]; r = 0; rej = 0; acc = mp.inf
    if not rows: return 0
    n = len(rows[0]); used = []
    while rows:
        if tol is None:
            hit = next(((i, j) for i, x in enumerate(rows) for j in range(n) if x[j] != 0), None)
            if hit is None: break
            i, j = hit
        else:
            v, i, j = max((abs(x[j]), i, j) for i, x in enumerate(rows) for j in range(n))
            if v < tol: rej = v; break
            acc = min(acc, v)
        p = rows.pop(i); r += 1
        rows = [[a - x[j] / p[j] * b for a, b in zip(x, p)] for x in rows]
        for x in rows: x[j] = 0 * x[j]
    if tol is not None: assert acc > 1e10 * max(rej, mp.mpf(10)**-100), (acc, rej)
    return r

def mv(A, x): return [sum((a * b for a, b in zip(r, x)), 0 * x[0]) for r in A]
def vm(x, A): return [sum((x[i] * A[i][j] for i in range(len(x))), 0 * x[0]) for j in range(len(x))]
def had(c, x): return [a * b for a, b in zip(c, x)]
def comb(a, x, b, y): return [a * p + b * q for p, q in zip(x, y)]

def E_F(A, c, one, K):
    """columns by word length; F from word vector minus multiple of C^n 1 (exact poly of a length-n word is const*t^n)"""
    level = [(one, Q(1))]; E = [one]; F = []; cp = one; Es = [[one]]; Fs = [[]]
    for n in range(1, K + 1):
        new = []
        for v, k in level: new += [(mv(A, v), k / n), (had(c, v), k)]
        cp = had(c, cp); level = new
        E = E + [v for v, _ in level]
        F = F + [[x - y * k.numerator / k.denominator for x, y in zip(v, cp)] for v, k in level]
        Es.append(E); Fs.append(F)
    return Es, Fs

def gens(A, c, one, K):
    words = {0: [one]}
    allw = lambda vs, n: [vs] if n == 0 else [vs] + allw([mv(A, v) for v in vs] + [had(c, v) for v in vs], n - 1)
    qg, rg = [], []
    cp = {0: one}
    for j in range(1, K + 1): cp[j] = had(c, cp[j - 1])
    for j in range(2, K + 1):
        q = comb(1, mv(A, cp[j - 1]), Q(-1, j), cp[j])
        for l in allw([q], K - j): qg += l
    V = allw([one], K - 2)
    for lv, vs in enumerate(V):
        Rv = []
        for v in vs:
            Av = mv(A, v); Rv.append([a - b - d for a, b, d in zip(had(c, Av), mv(A, had(c, v)), mv(A, Av))])
        for l in allw(Rv, K - 2 - lv): rg += l
    return qg, rg

def a():
    random.seed(1)
    for s in (9, 28):
        A = [[Q(random.randint(-5, 5), random.randint(1, 4)) if j < i else Q(0) for j in range(s)] for i in range(s)]
        one = [Q(1)] * s; c = mv(A, one); Es, Fs = E_F(A, c, one, 5)
        for k in (2, 3, 4, 5):
            q, r = gens(A, c, one, k); d = rank(Fs[k])
            assert d == rank(q) == rank(r) == rank(Fs[k] + q + r)
        print('(a) s=%d: F_k = span(w q_j 1) = span(u R v 1), k=2..5, dim F_5 = %d' % (s, d))

def b(path):
    d = json.load(open(path)); s = 8
    A = [[Q(x) for x in r] + [Q(0)] * (s - len(r)) for r in d['A']]
    one = [Q(1)] * s; c = mv(A, one); Es, Fs = E_F(A, c, one, 4)
    print('(b) continuous order 5, s=8: dim E_k', [rank(x) for x in Es], 'dim F_k', [rank(x) for x in Fs])
    assert rank(Es[4]) == 8 and rank(Fs[4]) == 3

def load(f):
    L = [l.split() for l in open(f) if l.strip() and not l.startswith('#')]
    s = max(int(l[1]) for l in L); A = [[mp.mpf(0)] * s for _ in range(s)]; bb = [mp.mpf(0)] * s
    for l in L:
        if l[0] == 'a': A[int(l[1]) - 1][int(l[2]) - 1] = mp.mpf(l[3])
        elif l[0] == 'b': bb[int(l[1]) - 1] = mp.mpf(l[2])
        else: raise ValueError(l)
    return A, bb, s

def c_(f, p=9):
    A, L, s = load(f); one = [mp.mpf(1)] * s; c = mv(A, one); tol = mp.mpf(10)**-45
    assert abs(sum(L) - 1) < tol
    K = 5; Es, Fs = E_F(A, c, one, K)
    dE = [rank(x, tol) for x in Es]; dF = [rank(x, tol) if x else 0 for x in Fs]
    # left: pairs (L u, g_u) with int (u^ f) = int g_u f ; g poly coefficient list
    def gA(g):  # t -> int_t^1 g
        P = [Q(0)] + [x / (i + 1) for i, x in enumerate(g)]; return [sum(P)] + [-x for x in P[1:]]
    def gC(g): return [Q(0)] + g
    lev = [(L, [Q(1)])]; allp = list(lev); Vfull = []
    J = 3
    for n in range(1, J + 2):
        lev = [q for r, g in lev for q in ((vm(r, A), gA(g)), (had(c, r), gC(g)))]; allp += lev
        piv = {}; ker = []
        # L C^i has g = t^i: subtract to make the functional 0 exactly
        LC = [L]
        for i in range(n): LC.append(had(c, LC[-1]))
        for r, g in allp:
            x = list(r)
            for i, gi in enumerate(g):
                if gi: x = [u - w * gi.numerator / gi.denominator for u, w in zip(x, LC[i])]
            ker.append(x)
        Vfull.append(ker)
    Y = [1 - x for x in c]; LY = had(Y, L)
    h1 = comb(1, vm(L, A), -1, LY); h2 = comb(2, vm(LY, A), -1, had(Y, LY))
    V = [[h1]]
    for j in range(J): V.append(V[-1] + [vm(v, A) for v in V[-1]] + [had(Y, v) for v in V[-1]] + [h2])
    dV = [rank(x, tol) for x in V]; dW = [rank(x, tol) for x in Vfull]
    for j in range(J + 1):
        assert rank(V[j] + Vfull[j], tol) == dW[j]            # V_j inside Vfull_j
        k = p - 2 - j
        if k <= K: assert max(abs(sum(a * b for a, b in zip(x, y))) for x in Vfull[j] for y in Es[k]) < tol
    print('(c)', os.path.basename(f), 'dim E', dE, 'dim F', dF, '| dim V_0..3', dV, '| dim Vfull_0..3', dW,
          '| E_4+Vfull_3 = %d, E_5+Vfull_2 = %d (s=%d)' % (dE[4] + dW[3], dE[5] + dW[2], s))

if __name__ == '__main__':
    a()
    if len(sys.argv) > 1: b(sys.argv[1])
    for f in sys.argv[2:]: c_(f)
