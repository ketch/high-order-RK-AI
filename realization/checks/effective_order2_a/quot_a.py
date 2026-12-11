"""Checker A, item 2: independent exact count of the effective-order conditions on T_m = {Gamma^j(v): |v| <= m}.
L_n(t, u) = coefficient of beta(u), |u| = n-1, in (alpha*beta)(t) - (beta*e)(t), |t| = n, with alpha(.) = e(.) = 1,
beta(.) = 0, taken from indep.py's brute-force cuts (not from the author's or checker b's code).  Count at order n:
|T_m of order n| - rank(L_n restricted to T_m), exact rational rank.  Also checks the proof's structure: the tall row
is zero, and the rows t = Gamma^J(w) (w of root degree >= 2, J maximal) have -1 at Gamma^(J-1)(w) and their other
nonzero entries at trees of canonical depth >= J."""
import sys, os
from fractions import Fraction
sys.path.insert(0, os.path.expanduser('~/rk_chk_eff_a'))
import indep


def depth_rep(t):
    J = 0
    while len(t) == 1:
        t = t[0]; J += 1
    return J, t          # t has root degree != 1


def gam(v, j):
    for _ in range(j):
        v = (v,)
    return v


def L(n, rows, cols):
    ci = {u: k for k, u in enumerate(cols)}
    M = [[0] * len(cols) for _ in rows]
    for r, t in enumerate(rows):
        for P, R in indep.cuts(t):
            if R is not None and indep.order(R) == n - 1 and P == ((),) and R in ci:
                M[r][ci[R]] += 1                 # alpha(.) beta(R)
            if R == () and len(P) == 1 and indep.order(P[0]) == n - 1 and P[0] in ci:
                M[r][ci[P[0]]] -= 1              # beta(P) e(.)
    return M


def rank(M):
    M = [[Fraction(x) for x in r] for r in M]
    rk = 0
    nc = len(M[0]) if M else 0
    for c in range(nc):
        pr = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if pr is None:
            continue
        M[rk], M[pr] = M[pr], M[rk]
        for i in range(len(M)):
            if i != rk and M[i][c] != 0:
                f = M[i][c] / M[rk][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk


for p in (7, 8, 9, 10):
    for m in (3, 4, 5, 6):
        Tm = {}
        for n in range(1, p + 1):
            Tm[n] = sorted(set(gam(v, n - k) for k in range(1, min(m, n) + 1) for v in indep.trees(k)))
            assert all(indep.order(t) == n for t in Tm[n])
        per = []
        ok = True
        for n in range(1, p + 1):
            if n <= 2:
                per.append(len(Tm[n])); continue
            M = L(n, Tm[n], Tm[n - 1])
            per.append(len(Tm[n]) - rank(M))
            if n > m:
                ci = {u: k for k, u in enumerate(Tm[n - 1])}
                for r, t in enumerate(Tm[n]):
                    J, w = depth_rep(t)
                    if w == ():
                        ok &= all(x == 0 for x in M[r])          # tall row is zero
                        continue
                    assert J >= 1
                    diag = gam(w, J - 1)
                    ok &= (M[r][ci[diag]] == -1)
                    for u, k in ci.items():
                        if u != diag and M[r][k] != 0:
                            ok &= depth_rep(u)[0] >= J and M[r][k] > 0
        print("p=%2d m=%d: |T_m| through p = %d, conditions per order %s, total %d, structure ok: %s"
              % (p, m, sum(len(Tm[n]) for n in Tm), per, sum(per), ok), flush=True)
