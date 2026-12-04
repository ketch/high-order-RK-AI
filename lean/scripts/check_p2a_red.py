#!/usr/bin/env python3
"""Independent test of lem:red as written in blueprint node 47 (0-based formulas), on random rational
REDUCIBLE tableaux of several kinds (not only a duplicated stage).

For each tableau: compute M(A) = span{P(wc)} exactly, take a RANDOM vector x in its orthogonal
complement (random combination of a nullspace basis), let M := largest index with x(M-1) != 0,
kappa l := -x(l-1)/x(M-1), sigma i := i if i < M else i+1, and build a', b' exactly by the blueprint:
  a' i j = a(sigma i)(sigma j) + [M < sigma i and 1 <= j < M] a(sigma i)(M) kappa j      (1 <= j < i)
  a' i 0 = nodes a (sigma i) - sum_{1<=j<i} a' i j
  b' j   = b(sigma j) + [1 <= j < M] b(M) kappa j
Check: (i) nodes a' i = nodes a (sigma i); (ii) wvec a' w i = wvec a w (sigma i) for |w| <= 7;
(iii) dot (s-1) b' (wvec a' w) = dot s b (wvec a w) for |w| <= 7, b random (no order conditions needed:
the identity is for every b).
"""
import random
from fractions import Fraction as Fr
from check_p2a_linalg import *

random.seed(424242)
def rnd(): return Fr(random.randint(-6, 6), random.randint(1, 4))

def random_tab(s):
    return [[rnd() if j < i else Fr(0) for j in range(s)] for i in range(s)]

def make_reducible(kind, s):
    A = random_tab(s)
    if kind == 'c2zero':                      # stage 2 (index 1): c_2 = 0
        A[1][0] = Fr(0)
    elif kind == 'zero_row':                  # some stage m with an all-zero row: (wc)_m = 0
        m = random.randint(2, s - 1); A[m] = [Fr(0)] * s
    elif kind in ('merge2', 'merge3', 'merge_last'):
        # stages l1<l2(<l3) with equal nodes gamma; stage m > all of them has row = sum kappa_l row_l,
        # sum kappa = 1, so (wc)_m = sum kappa_l (wc)_l for every word.
        k = 3 if kind == 'merge3' else 2
        m = s - 1 if kind == 'merge_last' else random.randint(k + 1, s - 1)
        ls = sorted(random.sample(range(1, m), k))
        gamma = rnd()
        for l in ls:                         # adjust a[l][0] so that c_l = gamma
            A[l][0] = gamma - sum(A[l][j] for j in range(1, l))
        kap = [rnd() for _ in ls[:-1]]; kap.append(1 - sum(kap))
        A[m] = [sum(kp * A[l][j] for kp, l in zip(kap, ls)) if j < m else Fr(0) for j in range(s)]
    elif kind == 'double':                    # two independent relations (merge2 twice)
        A = make_reducible('merge2', s)
        ls = [1, 2]; gamma = rnd()
        for l in ls:
            A[l][0] = gamma - sum(A[l][j] for j in range(1, l))
        A[3] = [(A[1][j] + A[2][j]) / 2 if j < 3 else Fr(0) for j in range(s)]
    return A

def Mspan_rows(A):
    s = len(A)
    return [wvec(A, w)[1:] for w in words(s - 1)]

def check(A, b, label):
    s = len(A)
    rows = Mspan_rows(A)
    ns = nullspace(rows, s - 1)
    assert ns, "tableau is irreducible"
    co = [rnd() for _ in ns]
    x = [sum(cv * v[i] for cv, v in zip(co, ns)) for i in range(s - 1)]
    if all(v == 0 for v in x): x = ns[0]
    # orthogonality to all words up to length 8 (more than V_{s-2})
    for w in words(8):
        assert dot(x, wvec(A, w)[1:]) == 0
    M = max(i + 1 for i in range(s - 1) if x[i] != 0)        # 0-based stage index, 1 <= M < s
    kap = {l: -x[l - 1] / x[M - 1] for l in range(1, M)}
    sig = lambda i: i if i < M else i + 1
    c = nodes(A)
    s1 = s - 1
    Ap = [[Fr(0)] * s1 for _ in range(s1)]
    for i in range(s1):
        for j in range(1, i):
            Ap[i][j] = A[sig(i)][sig(j)] + (A[sig(i)][M] * kap[j] if (M < sig(i) and 1 <= j < M) else 0)
        if i >= 1:
            Ap[i][0] = c[sig(i)] - sum(Ap[i][j] for j in range(1, i))
    bp = [b[sig(j)] + (b[M] * kap[j] if 1 <= j < M else 0) for j in range(s1)]
    cp = nodes(Ap)
    ok = all(cp[i] == c[sig(i)] for i in range(s1))
    nw = 0
    for w in words(7):
        v, vp = wvec(A, w), wvec(Ap, w)
        ok &= all(vp[i] == v[sig(i)] for i in range(s1))
        ok &= dot(bp, vp) == dot(b, v)
        nw += 1
    print(f"{label:12s} s={s} dim M={rank(rows, s-1)} deleted index M={M} words={nw} {'ok' if ok else 'FAIL'}")
    return ok

fails = 0
for kind in ['c2zero', 'zero_row', 'merge2', 'merge3', 'merge_last', 'double']:
    for trial in range(3):
        s = random.choice([5, 6, 7])
        A = make_reducible(kind, s)
        b = [rnd() for _ in range(s)]
        fails += not check(A, b, kind)
print("FAILURES:", fails)
