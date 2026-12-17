"""Loading of Runge-Kutta tableaux and computation of their structure, for the graphics in this folder.

All numbers are integers x that stand for x/2**BITS (fixed point, BITS = 800, about 240 digits), stored in
numpy arrays of Python integers. The coefficients themselves are known to 35 to 160 digits (see the files).

Notation (writeup/proof/short_proofs.tex). A, b, c = A1: the tableau, C = diag(c), s stages, order p.
J: integral from 0. A word w in two letters gives the column w(A,C)1 and the polynomial w(J,t)1.
F_k: columns of combinations of words of length <= k whose polynomial is zero ("defects").
     F_1 = 0, F_(k+1) = F_k + A F_k + C F_k + <A c^k - c^(k+1)/(k+1)>.
E_k = F_k + <1, c, ..., c^k>.
Fh_k: the same for the rows b w(A,C); computed as the space F_k of the reflected tableau
     At = P A^T P, Ct = P(1-C)P, starting column z = P b^T (P reverses the order of the stages).
Pivots of a space of columns: the stages at which some element has its first nonzero entry.
     Their number is the dimension of the space.
Own order of stage i: the largest j such that all elements of F_j are zero at stage i
     (the stage value has order j for all linear problems y' = M(t)y).
Combined order of stage i: the largest j such that i is not a pivot of F_j, that is, such that there is a row
     r = (r_1,...,r_i,0,...,0), r_i != 0, with r F_j = 0: a combination of stage i with earlier stages
     that has order j. This is the "order of the stage" in the notes of realization/.
Stage 1 of an explicit method has both orders infinite (written as 99 here).
"""
import json
import re
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
CACHE = HERE / "cache"
BITS = 800
ONE = 1 << BITS
INF = 99

# name: (file or None, stages, order, kind, digits of the coefficients, source)
R = "realization/"
METHODS = {
    "erk4": (None, 4, 4, "explicit", 200, "Kutta 1901"),
    "erk5": (None, 6, 5, "explicit", 200, "Lawson 1966 family, gamma = 1/4, sigma = 1/32 (Ruuth and Spiteri 2004, eq. (2.4))"),
    "erk6": (None, 7, 6, "explicit", 200, "Butcher"),
    "erk8": (None, 11, 8, "explicit", 200, "Cooper and Verner 1972"),
    "erk9": ("data/khashin13_order9_refined_S1.txt", 13, 9, "explicit", 90, "Khashin 2009, refined by Moenius"),
    "erk10": ("data/stepanov15_order10.txt", 15, 10, "explicit", 200, "Stepanov 2025"),
    "erk11": ("search/solutions/s17_p11_zhang_rkresearch.txt", 17, 11, "explicit", 35, "D. K. Zhang, RKResearch"),
    "erk12": (R + "one_more/order12_opt/methods/s19_p12_smallcoef.txt", 19, 12, "explicit", 109, "this project"),
    "erk13": (R + "one_more/order13_nonlinear/methods/s22_p13_first.txt", 22, 13, "explicit", 105, "this project"),
    "erk14": (R + "one_more/order14_nonlinear2/methods/s25_p14_small.txt", 25, 14, "explicit", 105, "this project"),
    "erk15": (R + "checks/order15_28/cert_s28_p15.txt", 28, 15, "explicit", 129, "this project"),
    "erk16": (R + "one_more/order16_31/methods/s31_p16_first.txt", 31, 16, "explicit", 115, "this project"),
    "erk17": (R + "one_more/order17c/methods/s35_p17_first.txt", 35, 17, "explicit", 110, "this project"),
    "erk18": (R + "moderate/explicit17to21/methods/s18_40_a.txt", 40, 18, "explicit", 80, "this project"),
    "erk19": (R + "moderate/explicit17to21/methods/s19_44_a.txt", 44, 19, "explicit", 80, "this project"),
    "erk20": (R + "moderate/explicit20b/methods/s20_47_a.txt", 47, 20, "explicit", 80, "this project"),
    "erk21": (R + "moderate/explicit20to22/methods/s21_52_a.txt", 52, 21, "explicit", 80, "this project"),
    "erk22": (R + "moderate/explicit20to22/methods/s22_56_a.txt", 56, 22, "explicit", 80, "this project"),
    "erk23": (R + "moderate/explicit6/methods/erk23_61_a.txt", 61, 23, "explicit", 80, "this project"),
    "erk24": (R + "moderate/explicit7/methods/erk24_65_a.txt", 65, 24, "explicit", 80, "this project"),
    "erk25": (R + "moderate/explicit8/methods/erk25_71_a.txt", 71, 25, "explicit", 80, "this project"),
    "erk26": (R + "moderate/explicit8/methods/erk26_76_a.txt", 76, 26, "explicit", 80, "this project"),
    "erk27": (R + "moderate/explicit8/methods/erk27_83_a.txt", 83, 27, "explicit", 80, "this project"),
    "erk28": (R + "moderate/explicit8/methods/erk28_89_a.txt", 89, 28, "explicit", 80, "this project"),
    "erk29": (R + "moderate/explicit6/methods/erk29_96_a.txt", 96, 29, "explicit", 80, "this project"),
    "erk30": (R + "moderate/explicit6/methods/erk30_102_a.txt", 102, 30, "explicit", 80, "this project"),
    "erk31": (R + "moderate/explicit7/methods/erk31_109_a.txt", 109, 31, "explicit", 80, "this project"),
    "dirk14": (R + "dirk/order14_nonlinear/methods/s20_p14_first.txt", 20, 14, "DIRK", 100, "this project"),
    "dirk15": (R + "dirk/order15/methods/s23_p15_first.txt", 23, 15, "DIRK", 100, "this project"),
    "dirk16": (R + "dirk/order16b/methods/s26_p16_first.txt", 26, 16, "DIRK", 100, "this project"),
    "dirk17": (R + "dirk/order17/methods/s29_p17_first.txt", 29, 17, "DIRK", 100, "this project"),
    "dirk18": (R + "dirk/order18b/methods/s32_p18_first.txt", 32, 18, "DIRK", 100, "this project"),
    "dirk19": (R + "dirk/order20/methods/s36_p19_first.txt", 36, 19, "DIRK", 100, "this project"),
    "dirk20": (R + "dirk/order20c/methods/s39_p20_first.txt", 39, 20, "DIRK", 100, "this project"),
    "dirk21": (R + "dirk/order21b/methods/s43_p21_first.txt", 43, 21, "DIRK", 100, "this project"),
}
# Lower bounds on the number of stages (README.md; orders 1 to 8 classical).
LOWER = {4: 4, 5: 6, 6: 7, 7: 9, 8: 11, 9: 13, 10: 15}
LOWER.update({p: 5 * (p // 2) - (11 if p % 2 == 0 else 8) for p in range(11, 32)})
LOWER_DIRK = {12: 15, 13: 18, 14: 20, 15: 23, 16: 25, 17: 28, 18: 30, 19: 33, 20: 35, 21: 38}


def fix(x):
    """Fixed-point integer for a Fraction, an int or a decimal string."""
    x = Fraction(x)
    return (x.numerator << BITS) // x.denominator


def mul(x, y):
    """Entrywise product of fixed-point arrays."""
    return (x * y) >> BITS


def matmul(A, X):
    return A.dot(X) >> BITS


def flt(x):
    """Fixed-point integer to float."""
    x = int(x)
    e = max(0, abs(x).bit_length() - 64)
    return float(x >> e) * 2.0 ** (e - BITS)


def zeros(*shape):
    a = np.empty(shape, dtype=object)
    a.fill(0)
    return a


def _classical(name):
    F = Fraction
    if name == "erk4":
        return [[], [F(1, 2)], [0, F(1, 2)], [0, 0, 1]], [F(1, 6), F(1, 3), F(1, 3), F(1, 6)]
    if name == "erk5":
        A = [[], [F(1, 4)], [F(1, 8), F(1, 8)], [0, F(-1, 2), 1], [F(3, 16), 0, 0, F(9, 16)],
             [F(-3, 7), F(2, 7), F(12, 7), F(-12, 7), F(8, 7)]]
        return A, [F(7, 90), 0, F(32, 90), F(12, 90), F(32, 90), F(7, 90)]
    if name == "erk6":
        A = [[], [F(1, 3)], [0, F(2, 3)], [F(1, 12), F(1, 3), F(-1, 12)], [F(-1, 16), F(9, 8), F(-3, 16), F(-3, 8)],
             [0, F(9, 8), F(-3, 8), F(-3, 4), F(1, 2)], [F(9, 44), F(-9, 11), F(63, 44), F(18, 11), 0, F(-16, 11)]]
        return A, [F(11, 120), 0, F(27, 40), F(27, 40), F(-4, 15), F(-4, 15), F(11, 120)]
    # Cooper and Verner, entries u + v sqrt(21)
    from math import isqrt
    w = Fraction(isqrt(21 << 2000), 1 << 1000)
    h = F(1, 2)
    A = [[], [h], [F(1, 4), F(1, 4)], [F(1, 7), (-7 - 3 * w) / 98, (21 + 5 * w) / 49],
         [(11 + w) / 84, 0, (18 + 4 * w) / 63, (21 - w) / 252],
         [(5 + w) / 48, 0, (9 + w) / 36, (-231 + 14 * w) / 360, (63 - 7 * w) / 80],
         [(10 - w) / 42, 0, (-432 + 92 * w) / 315, (633 - 145 * w) / 90, (-504 + 115 * w) / 70, (63 - 13 * w) / 35],
         [F(1, 14), 0, 0, 0, (14 - 3 * w) / 126, (13 - 3 * w) / 63, F(1, 9)],
         [F(1, 32), 0, 0, 0, (91 - 21 * w) / 576, F(11, 72), (-385 - 75 * w) / 1152, (63 + 13 * w) / 128],
         [F(1, 14), 0, 0, 0, F(1, 9), (-733 - 147 * w) / 2205, (515 + 111 * w) / 504, (-51 - 11 * w) / 56, (132 + 28 * w) / 245],
         [0, 0, 0, 0, (-42 + 7 * w) / 18, (-18 + 28 * w) / 45, (-273 - 53 * w) / 72, (301 + 53 * w) / 72, (28 - 28 * w) / 45, (49 - 7 * w) / 18]]
    return A, [F(1, 20), 0, 0, 0, 0, 0, 0, F(49, 180), F(16, 45), F(49, 180), F(1, 20)]


def read_file(path, s):
    """A (s x s) and b of a tableau file, fixed point."""
    A, b = zeros(s, s), zeros(s)
    lines = [l.split() for l in open(path) if l.strip() and l[0] != "#"]
    if len(lines[0]) == 9 and lines[0][0] not in ("a", "b", "c"):  # Stepanov: basis 1, r3, r7, r21, al, be, r7 al, r7 be
        from mpmath import mp, sqrt, mpf
        mp.prec = BITS + 60
        r7 = sqrt(mpf(7))
        al, be = sqrt((7 + 2 * r7) / 21), sqrt((7 - 2 * r7) / 21)
        B = [mpf(1), sqrt(mpf(3)), r7, sqrt(mpf(21)), al, be, r7 * al, r7 * be]
        v = [int(mp.nint(sum(int(x) * y for x, y in zip(t, B)) / int(t[8]) * ONE)) for t in lines]
        assert len(v) == 2 * s + s * (s - 1) // 2
        b[:] = v[s:2 * s]
        k = 2 * s
        for i in range(s):
            for j in range(i):
                A[i, j] = v[k]
                k += 1
        assert max(abs(x - y) for x, y in zip(A.sum(axis=1), v[:s])) < ONE >> 700
        return A, b
    seen = set()
    for t in lines:
        if t[0] == "a":
            i, j = int(t[1]) - 1, int(t[2]) - 1
            assert 0 <= j <= i < s and ("a", i, j) not in seen
            seen.add(("a", i, j))
            A[i, j] = fix(t[3])
        elif t[0] == "b":
            i = int(t[1]) - 1
            assert 0 <= i < s and ("b", i) not in seen
            seen.add(("b", i))
            b[i] = fix(t[2])
        else:
            assert t[0] == "c", t[0]
    return A, b


class Method:
    def __init__(self, name):
        self.name = name
        f, self.s, self.p, self.kind, self.digits, self.source = METHODS[name]
        self.file = f
        if f is None:
            A, b = _classical(name)
            self.A, self.b = zeros(self.s, self.s), zeros(self.s)
            for i, r in enumerate(A):
                for j, x in enumerate(r):
                    self.A[i, j] = fix(x)
            for i, x in enumerate(b):
                self.b[i] = fix(x)
        else:
            self.A, self.b = read_file(ROOT / f, self.s)
        self.c = self.A.sum(axis=1)
        if self.kind == "explicit":
            assert all(self.A[i, i] == 0 for i in range(self.s))
        assert abs(self.b.sum() - ONE) < fix(Fraction(1, 10 ** (self.digits // 3)))
        self.label = f"order {self.p}, {self.s} stages" + (" (DIRK)" if self.kind == "DIRK" else "")

    def reflected(self):
        A = self.A.T[::-1, ::-1].copy()
        return A, (ONE - self.c)[::-1].copy(), self.b[::-1].copy()


class RankError(Exception):
    pass


MINGAP = 1e10  # the smallest accepted pivot must be at least this many times larger than the largest rejected number


def echelon(V, tol):
    """Echelon form of the columns of V (s x N), stage by stage.

    Every column is first divided by its largest entry. At stage i the remaining column with the largest entry there
    is the pivot column if this entry exceeds tol; otherwise stage i is not a pivot.
    Returns pivots, basis (columns start at the pivots, largest entry 1), smallest accepted and largest rejected number.
    """
    cols, small, large = [], None, 0
    for k in range(V.shape[1]):
        v = V[:, k]
        m = max(abs(x) for x in v)
        if m > tol:
            cols.append((v << BITS) // m)
        else:
            large = max(large, m)
    piv, out = [], []
    for i in range(V.shape[0]):
        if not cols:
            break
        k = max(range(len(cols)), key=lambda n: abs(cols[n][i]))
        m = abs(cols[k][i])
        if m <= tol:
            large = max(large, m)
            continue
        small = m if small is None else min(small, m)
        v = cols.pop(k)
        x = v[i]
        new = []
        for u in cols:
            if u[i]:
                u = u - (v * ((u[i] << BITS) // x) >> BITS)
                u[i] = 0
            new.append(u)
        cols = new
        v = v.copy()
        v[:i] = 0
        piv.append(i)
        out.append((v << BITS) // max(abs(y) for y in v))
    for u in cols:
        large = max(large, max(abs(y) for y in u))
    B = zeros(V.shape[0], len(out))
    for k, v in enumerate(out):
        B[:, k] = v
    return piv, B, small, large


def reduce_gap(V, digits, maxrank):
    """echelon() with the threshold that gives the widest gap; RankError if no threshold gives a gap of MINGAP.

    maxrank: the largest rank that the order conditions allow. A larger one shows that rounding errors were accepted.
    Thresholds between 10**(-digits/4) and 10**(-0.4 digits) are tried, far above the error 10**(-digits) of the coefficients.
    """
    best = None
    for d in range(digits // 4, int(0.4 * digits) + 1, 4):
        piv, B, small, large = echelon(V, ONE // 10 ** d)
        if len(piv) > maxrank:
            break
        small = ONE if small is None else small
        g = small / max(large, 1)
        if best is None or g > best[0]:
            best = (g, piv, B, small, large)
        if g > 1e20:
            break
    if best is None or best[0] < MINGAP:
        raise RankError("no gap")
    return best[1], best[2], (flt(best[3]), flt(best[4]))


def defect_spaces(A, c, z, p, digits):
    """Pivots (0-based) of F_k and E_k and a basis of F_k for k = 0, 1, ..., and the gaps.

    z: starting column (1, or the reflected weights). Stops at p-1, or at the first k without a clear gap.
    The rows b, bC, ..., bC^(p-1-k) are independent and annihilate F_k, so dim F_k <= s-p+k. If the first stage has node 0 and
    a zero row of A, F_k is also zero there; the first unit row is independent of the others for 2k >= p (if b P(C) is a
    multiple of it, then the integral of t P(t)^2 is b C P(C)^2 1 = 0), and dim F_k <= s-p+k-1.
    """
    s = len(c)
    first = all(x == 0 for x in A[0]) and abs(flt(c[0])) < 10.0 ** (-digits // 2)
    B = zeros(s, 0)
    Fp, Ep, Fb, gaps = [], [], [], []
    pw = [z]
    for k in range(p):
        g = (1.0, 0.0)
        piv = []
        try:
            if k:
                pw.append(mul(c, pw[-1]))
                Ap = matmul(A, pw[k - 1])
                mu = Ap - pw[k] // k
                # the defect is scaled by the size of its terms, so that a rounding error is not scaled up to 1
                m = max(max(abs(x) for x in pw[k]), max(abs(x) for x in Ap))
                piv, B, g = reduce_gap(np.concatenate([B, matmul(A, B), mul(c[:, None], B), ((mu << BITS) // m)[:, None]], axis=1), digits, s - p + k - (first and 2 * k >= p))
            P = zeros(s, k + 1)
            for j in range(k + 1):
                P[:, j] = pw[j]
            epiv, _, ge = reduce_gap(np.concatenate([B, P], axis=1), digits, s)
        except RankError:
            break
        Fp.append(piv)
        Ep.append(epiv)
        Fb.append(B)
        gaps.append((min(g[0], ge[0]), max(g[1], ge[1])))
    return Fp, Ep, Fb, gaps


NSAMPLE = 16


def own_orders(M, words=False, seed=1):
    """Orders of the single stage values, and of the result b (last entry).

    words=False: largest q such that the stage value satisfies the conditions of all rooted trees with at most q vertices,
        that is, the stage is y(c_i h) + O(h^(q+1)) for every problem.
    words=True: the same for the trees that belong to words in A and C (linear problems y' = M(t)y).
    Method (as in realization/checks/tools/forest_random.py): F[k] holds NSAMPLE random combinations (v, kappa) of products of
    elementary weights of forests with k vertices, and T[k] = (A v, kappa/k) those of trees. The conditions are multilinear in
    the random factors, so they hold for all trees with probability one if they hold for random ones.
    Defects are divided by the largest term of their sum. Also returns the smallest defect counted as nonzero and the largest
    one counted as zero, and asserts that they are far apart.
    """
    import random
    rnd = random.Random(seed)
    s, p, N = M.s, M.p, NSAMPLE
    tol = ONE // 10 ** int(0.4 * M.digits)
    Ab = np.concatenate([M.A, M.b[None, :]], axis=0)
    end = np.append(M.c, ONE)
    small, large = ONE, 0
    order = [INF] * (s + 1)
    r = lambda: rnd.randrange(-10 ** 9, 10 ** 9) * ONE // 10 ** 9
    F0 = zeros(s + 1, 1)
    F0.fill(ONE)
    F, T = [F0], [None]
    ck = zeros(s + 1)
    ck.fill(ONE)
    mix = lambda X: sum(r() * X[:, j] for j in rnd.sample(range(X.shape[1]), min(4, X.shape[1]))) >> BITS
    for k in range(1, p + 2):
        V = F[k - 1]
        ck = mul(ck, end)
        Y = matmul(Ab, V[:s])
        T.append(np.concatenate([Y[:s], (V[s] // k)[None, :]], axis=0))
        for n in range(V.shape[1]):
            ex = mul(ck, V[s, n]) // k
            size = np.maximum(np.max(np.abs(mul(Ab, V[:s, n][None, :])), axis=1), np.abs(ex))
            for i in range(s + 1):
                if size[i] == 0 or order[i] < k - 1:
                    continue
                d = (abs(Y[i, n] - ex[i]) << BITS) // size[i]
                if d > tol:
                    small, order[i] = min(small, d), k - 1
                else:
                    large = max(large, d)
        if k == p + 1:
            break
        G = zeros(s + 1, N)
        for i in ([1, k] if words else range(1, k + 1)):
            for n in range(N):
                G[:, n] += mul(mix(T[i]), mix(F[k - i]))
        for n in range(N):
            G[:, n] = (G[:, n] << BITS) // max(abs(x) for x in G[:, n])
        F.append(G)
    assert small > 10 ** 6 * large, (M.name, "own orders: no gap", flt(small), flt(large))
    return order, (flt(small), flt(large))


def quadrature_residuals(M, kmax=None):
    """Relative residuals of C(k) and D(k) as decimal logarithms, arrays with the index (k-1, stage); -inf for exact zeros.

    C(k) at stage i: |sum_j a_ij c_j^(k-1) - c_i^k/k| / max(|a_ij c_j^(k-1)|, |c_i^k/k|)
    D(k) at stage j: |sum_i b_i c_i^(k-1) a_ij - b_j (1-c_j^k)/k| / max(|b_i c_i^(k-1) a_ij|, |b_j/k|, |b_j c_j^k/k|)
    If all terms are smaller than 10**(-digits/2), they are rounding errors of zeros, and the residual counts as an exact zero.
    """
    s, kmax = M.s, kmax or M.p
    out = [np.full((kmax, s), -np.inf) for _ in range(2)]
    floor = ONE // 10 ** (M.digits // 2)
    pw = zeros(s)
    pw.fill(ONE)
    for k in range(1, kmax + 1):
        nx = mul(pw, M.c)
        t1, e1 = mul(M.A, pw[None, :]), nx // k
        t2, e2, e3 = mul(mul(M.b, pw)[:, None], M.A), M.b // k, mul(M.b, nx) // k
        r1, r2 = t1.sum(axis=1) - e1, t2.sum(axis=0) - e2 + e3
        m1 = np.maximum(np.abs(t1).max(axis=1), np.abs(e1))
        m2 = np.maximum(np.abs(t2).max(axis=0), np.maximum(np.abs(e2), np.abs(e3)))
        for o, r, m in zip(out, (r1, r2), (m1, m2)):
            for i in range(s):
                if r[i] and m[i] > floor:
                    o[k - 1, i] = np.log10(flt((abs(r[i]) << BITS) // m[i]) or 1e-300)
        pw = nx
    return out


def combined_orders(piv, s):
    """Largest j such that the stage is not a pivot of F_j; INF if it is no pivot of any computed F_j."""
    out = []
    for i in range(s):
        bad = [j for j in range(len(piv)) if i in piv[j]]
        out.append(min(bad) - 1 if bad else INF)
    return out


def structure(name):
    """All discrete data of a method, from the cache file if it exists."""
    f = CACHE / f"{name}.json"
    if f.exists():
        return json.loads(f.read_text())
    M = Method(name)
    s, p = M.s, M.p
    one = zeros(s)
    one.fill(ONE)
    F, E, Fb, g = defect_spaces(M.A, M.c, one, p, M.digits)
    Fh, Eh, _, gh = defect_spaces(*M.reflected(), p, M.digits)
    for k in range(len(E)):  # E_k is annihilated by Fh_(p-1-k), so the two sets of stages are disjoint
        if p - 1 - k < len(Fh):
            assert not set(E[k]) & {s - 1 - i for i in Fh[p - 1 - k]}, (name, k)
    for P in (F, Fh):
        for k in range(len(P) - 1):
            assert set(P[k]) <= set(P[k + 1])
    tree, gt = own_orders(M)
    lin, gl = own_orders(M, words=True)
    assert tree[s] == p and lin[s] >= p, (name, "order", tree[s], lin[s])
    D = dict(name=name, stages=s, order=p, kind=M.kind, file=M.file, source=M.source,
             F=F, E=E, Fh=Fh, Eh=Eh, gaps_F=g, gaps_Fh=gh, own_linear=lin, gap_linear=gl,
             own_trees=tree, gap_trees=gt,
             c=[flt(x) for x in M.c], b=[flt(x) for x in M.b], zero_weights=[i for i in range(s) if abs(flt(M.b[i])) < 1e-60])  # 1e-60: order 30 has a weight 1.8e-33 that is not 0
    CACHE.mkdir(exist_ok=True)
    f.write_text(json.dumps(D))
    return D
