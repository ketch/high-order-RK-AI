"""Tests of the sorried statements that do not assume GOrd (WP1 Basic, WP3 Bridge structural
lemmas, WP7 pairing / omitted-stage lemmas, WP8 pivot lemmas), on random data mod P for all
small parameter values (N <= 9 etc.), transcribed from the Lean statements in the baseline copy.
Usage: python3 checkgen_structural.py  (log: checkgen_structural.log)"""
import random
import sys
from collections import OrderedDict
from fractions import Fraction
from math import factorial

from checkgen_engine import *

rng = random.Random(20261204)
RES = OrderedDict()


def rec(name, ok, info=""):
    r = RES.setdefault(name, [0, 0, None])
    if ok:
        r[0] += 1
    else:
        r[1] += 1
        if r[2] is None:
            r[2] = info


WS = words(4)  # words of length <= 4
NMAX = 9

# ---------- WP1 Basic ----------
for trial in range(3):
    for L in range(1, NMAX + 3):
        a = [[rng.randrange(P) for _ in range(L)] for _ in range(L)]
        c, v, v2, x, y = (rvec(L, rng) for _ in range(5))
        z = rng.randrange(P)
        for w in WS:
            rec("act_eq_actG", act(a, w, v) == actG(a, nodes(a, L), w, v), (L, w))
            rec("actG_add", actG(a, c, w, add(v, v2)) == add(actG(a, c, w, v), actG(a, c, w, v2)), (L, w))
            rec("actG_smul", actG(a, c, w, smul(z, v)) == smul(z, actG(a, c, w, v)), (L, w))
            rec("actG_sub", actG(a, c, w, sub(v, v2)) == sub(actG(a, c, w, v), actG(a, c, w, v2)), (L, w))
            fs = [rvec(L, rng) for _ in range(3)]
            tot = [sum(col) % P for col in zip(*fs)]
            rhs = [sum(col) % P for col in zip(*[actG(a, c, w, f) for f in fs])]
            rec("actG_sum", actG(a, c, w, tot) == rhs, (L, w))
            for w2 in words(2):
                rec("actG_append", actG(a, c, w + w2, v) == actG(a, c, w, actG(a, c, w2, v)), (L, w, w2))
            for N in range(0, L + 1):
                for w2 in words(2):
                    rec("lactG_append", lactG(a, c, N, w + w2, x) ==
                        lactG(a, c, N, w2, lactG(a, c, N, w, x)), (L, N, w, w2))
                rec("lactG_sub", lactG(a, c, N, w, sub(x, y)) ==
                    sub(lactG(a, c, N, w, x), lactG(a, c, N, w, y)), (L, N, w))
                rec("lactG_smul", lactG(a, c, N, w, smul(z, x)) == smul(z, lactG(a, c, N, w, x)), (L, N, w))
        for t in range(0, 6):
            rec("actG_wA", actG(a, c, wA(t), v) == iterA(a, t, v), (L, t))

        # locality
        for w in WS:
            for i in range(L):
                a2 = [[rng.randrange(P) for _ in range(L)] for _ in range(L)]
                for i1 in range(L):
                    for j1 in range(L):
                        if j1 < i1 <= i:
                            a2[i1][j1] = a[i1][j1]
                c2 = [c[j] if j <= i else rng.randrange(P) for j in range(L)]
                vv = [v[j] if j <= i else rng.randrange(P) for j in range(L)]
                rec("actG_congr", actG(a, c, w, v)[i] == actG(a2, c2, w, vv)[i], (L, w, i))

        # vanishing
        for k in range(0, L + 1):
            vk = [0 if j < k else v[j] for j in range(L)]
            for w in WS:
                out = actG(a, c, w, vk)
                bound = k + w.count('A')
                rec("actG_vanish", all(out[j] == 0 for j in range(min(bound, L))), (L, k, w))
            for t in range(0, 6):
                out = iterA(a, t, vk)
                rec("mulA_iter_vanish", all(out[j] == 0 for j in range(min(k + t, L))), (L, k, t))
                if k + t < L:
                    pr = 1
                    for uu in range(t):
                        pr = pr * a[k + uu + 1][k + uu] % P
                    rec("mulA_iter_lead", out[k + t] == pr * vk[k] % P, (L, k, t)) if k < L else None
        # diag monotonicity: make (A^t d)_t = 0 by d0 = 0 or a zero subdiagonal entry
        for t in range(0, L):
            for mode in range(2):
                aa = [row[:] for row in a]
                dd = list(v)
                if mode == 0 or t == 0:
                    dd[0] = 0
                else:
                    uu = rng.randrange(t)
                    aa[uu + 1][uu] = 0
                assert iterA(aa, t, dd)[t] == 0
                for t2 in range(t, L):
                    rec("mulA_iter_diag_eq_zero_of_le", iterA(aa, t2, dd)[t2] == 0, (L, t, t2, mode))
        # row vanishing
        for N in range(0, L + 1):
            for w in WS:
                out = lactG(a, c, N, 'A' + w, x)
                rec("lactG_A_vanish", all(out[k] == 0 for k in range(L) if N <= k + 1), (L, N, w))
            for M in range(0, L + 1):
                xm = [0 if (M < k < N) else x[k] for k in range(L)]
                for w in WS:
                    out = lactG(a, c, N, w, xm)
                    ok = all(out[k] == 0 for k in range(min(N, L)) if M < k + w.count('A'))
                    rec("lactG_vanish", ok, (L, N, M, w))
        # bPow
        b = rvec(L, rng)
        for N in range(0, L + 1):
            for l in range(0, L + 3):
                bp = bPow(a, N, b, l)
                if l >= 1:
                    rec("bPow_vanish", all(bp[j] == 0 for j in range(L) if N <= j + l), (L, N, l))
                # bPow_lead: N = M + l + 1
                M = N - l - 1
                if M >= 0 and M + l < L:
                    pr = 1
                    for uu in range(l):
                        pr = pr * a[M + uu + 1][M + uu] % P
                    rec("bPow_lead", bp[M] == b[M + l] * pr % P, (L, N, l))
            # mono: N = M + j + l + 1, bPow l (M+j) = 0 -> bPow (l+j) M = 0
            for l in range(0, N + 1):
                for j in range(0, N + 1):
                    M = N - j - l - 1
                    if M < 0:
                        continue
                    for mode in range(2):
                        aa = [row[:] for row in a]
                        bb = list(b)
                        if mode == 0 or l == 0:
                            bb[N - 1] = 0
                        else:
                            uu = rng.randrange(l)
                            aa[M + j + uu + 1][M + j + uu] = 0
                        if bPow(aa, N, bb, l)[M + j] != 0:
                            continue
                        rec("bPow_lead_eq_zero_mono", bPow(aa, N, bb, l + j)[M] == 0, (L, N, l, j, mode))

# lamG / catMom (exact rationals)
for m in range(0, 7):
    for w in words(7):
        rec("lamG_append_A", lamG_exact(m, w + 'A') == lamG_exact(m + 1, w), (m, w))
        rec("lamG_append_C", lamG_exact(m, w + 'C') == (m + 1) * lamG_exact(m + 1, w), (m, w))
        rec("lamG_ne_zero", lamG_exact(m, w) != 0, (m, w))
    for j in range(0, 8):
        rec("lamG_wC", lamG_exact(m, wC(j)) == Fraction(1, factorial(m)), (m, j))
for w in words(8):
    rec("lamG_one", lamG_exact(1, w) == lam_exact(w), w)
for n in range(0, 8):
    for k in range(0, 12):
        rec("catMom_ne_zero", catMom_exact(n, k) != 0, (n, k))

# ---------- WP3 Bridge (structural) ----------
for trial in range(3):
    for L in range(2, NMAX + 3):
        a = [[rng.randrange(P) for _ in range(L)] for _ in range(L)]
        gc = genC(a, L)                      # length L-1
        a1 = shT(1, a)                       # (L-1) x (L-1)
        for w in WS:
            lhs = actG(a1, gc, w, gc)
            rhs = wvec(a, w, L)
            rec("actG_toGen", all(lhs[i] == rhs[i + 1] for i in range(L - 1)), (L, w))
        b, v = rvec(L, rng), rvec(L, rng)
        v[0] = 0
        for s in range(0, L):
            rec("dot_succ_of_zero", dot(s + 1, b, v) == dot(s, shV(1, b), shV(1, v)), (L, s))

# ---------- WP7 Pairing (structural) ----------
for trial in range(3):
    for L in range(1, NMAX + 3):
        a = [[rng.randrange(P) for _ in range(L)] for _ in range(L)]
        c, d, x, v, b = (rvec(L, rng) for _ in range(5))
        for N in range(0, L + 1):
            for w in WS:
                rec("dot_lactG", dot(N, lactG(a, c, N, w, x), v) == dot(N, x, actG(a, c, w, v)), (L, N, w))
            # sum_eq_dot_of_vanish: random S subset of range N, x*v = 0 off S
            for _ in range(4):
                S = [k for k in range(N) if rng.random() < 0.6]
                xx, vv = list(x), list(v)
                for k in range(N):
                    if k not in S:
                        if rng.random() < 0.5:
                            xx[k] = 0
                        else:
                            vv[k] = 0
                rec("sum_eq_dot_of_vanish", sum(xx[k] * vv[k] for k in S) % P == dot(N, xx, vv), (L, N, S))
            for n in range(0, 3):
                for i in range(0, 5):
                    if N - 1 < L:
                        rec("U1q_last", U1q(a, c, N, b, i)[tsub(N, 1)] == 0, (L, N, i))
                        rec("U1r_last", U1r(a, c, N, n, b, i)[tsub(N, 1)] == 0, (L, N, n, i))
        for m in range(0, 3):
            for j in range(0, 6):
                rec("V2q_zero", V2q(a, c, d, j)[0] == 0, (L, j))
                rec("V2r_zero", V2r(a, c, m, d, j)[0] == 0, (L, m, j))
                if L >= 2:
                    cc = list(c)
                    cc[1] = 0
                    rec("V3q_one", V3q(a, cc, d, j)[1] == 0, (L, j))
                    rec("V3r_one", V3r(a, cc, m, d, j)[1] == 0, (L, m, j))

# ---------- WP8 Pivot lemmas ----------
for trial in range(3):
    for L in range(1, NMAX + 4):
        a = [[rng.randrange(P) for _ in range(L)] for _ in range(L)]
        c, d, b = (rvec(L, rng) for _ in range(3))
        for N in range(0, L + 1):
            for n in range(0, 3):
                for t in range(0, L + 2):
                    row1 = U1r(a, c, N, n, b, t)
                    row2 = U2r(a, c, N, n, b, t)
                    for k in range(L):
                        if N <= k + t + 1 and k < N:
                            rec("U1r_vanish", row1[k] == 0, (L, N, n, t, k))
                        if N <= k + t and k < N:
                            rec("U2r_vanish", row2[k] == 0, (L, N, n, t, k))
                    M = N - t - 2
                    if M >= 0:
                        rec("U1r_pivot", row1[M] == (1 - c[M + t]) * bPow(a, N, b, t + 1)[M] % P, (L, N, n, t))
                    M = N - t - 1
                    if M >= 0:
                        rec("U2r_pivot", row2[M] == (1 - c[M + t]) * bPow(a, N, b, t)[M] % P, (L, N, n, t))
        for m in range(0, 3):
            for t in range(0, L + 1):
                col1 = V1r(a, c, m, d, t)
                col2 = V2r(a, c, m, d, t)
                col3 = V3r(a, c, m, d, t)
                for k in range(L):
                    if k < t:
                        rec("V1r_vanish", col1[k] == 0, (L, m, t, k))
                    if k <= t:
                        rec("V2r_vanish", col2[k] == 0, (L, m, t, k))
                    if k < piv3(t):
                        rec("V3r_vanish", col3[k] == 0, (L, m, t, k))
                if t < L:
                    rec("V1r_pivot", col1[t] == c[0] * iterA(a, t, d)[t] % P, (L, m, t))
                if t + 1 < L:
                    rec("V2r_pivot", col2[t + 1] == c[1] * iterA(a, t + 1, d)[t + 1] % P, (L, m, t))
                if t + 2 < L:
                    rec("V3r_pivot_succ", V3r(a, c, m, d, t + 1)[t + 2] ==
                        c[0] * iterA(a, t + 2, d)[t + 2] % P, (L, m, t))
            rec("V3r_pivot_zero", V3r(a, c, m, d, 0)[0] == c[0] * (c[0] * d[0]) % P, (L, m))

w = max(len(k) for k in RES)
fails = 0
for k, (ok, bad, info) in RES.items():
    st = "PASS" if bad == 0 else "FAIL"
    fails += bad
    print(f"{k:<{w}}  {st}  pass={ok:<7} fail={bad:<5} {'' if info is None else 'first counterexample: ' + str(info)}")
print(f"{len(RES)} statements tested, {fails} failures")
