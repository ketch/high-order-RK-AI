"""Checker B: the count "32 of the 49 effective-order conditions through order 7 are linear in log alpha"
(lower7/NOTES.md 1.3) from scratch.

g = infinitesimal characters (functions on trees), graded by order; bracket from the convolution product of
effb.py ("chi first"): (X*Y)(t) = sum over cuts with exactly one pruned tree X(pruned) Y(trunk), [X,Y] = X*Y - Y*X.
1. Jacobi identity on random elements (sanity).
2. dim [g,g]_n (rank of the brackets of basis elements, exact over Q) and d_n = T_n - dim [g,g]_n; compare
   with the generating function 1 - 1/sum T_{n+1} x^n.
3. span of the orbit {exp(ad B)(.) - (.) : B in g_{>=2}} through degree 7 (random B mod P, rank per degree
   and of the stacked vectors): equal to [g,g]_{<=7}?  Then the linear functionals constant on the orbit are
   exactly the annihilator of [g,g], of dimension sum d_n.
4. log alpha for stored methods (60 digits) and the abelian invariants: log e = (.), (7,8) methods satisfy all
   invariants through degree 7, (6,6) through 6, Butcher's (5,5) through 5; perturbed methods do not.
"""
import os, sys, random, glob
from fractions import Fraction
import mpmath as mp
from effb import trees, cuts, order, gamma, Fp, elementary, to_vertices, sub_canon, canon

PMAX = 7
TL = [t for n in range(1, PMAX + 1) for t in trees(n)]
IDX = {t: k for k, t in enumerate(TL)}
DEG = [order(t) for t in TL]
ONE_CUTS = {t: [(f[0], tr, m) for (f, tr), m in cuts(t).items() if tr is not None and len(f) == 1] for t in TL}

def bracket(X, Y, zero):
    """X, Y: lists indexed like TL; returns [X,Y] truncated at order PMAX"""
    Z = [zero] * len(TL)
    for k, t in enumerate(TL):
        s = zero
        for pr, tr, m in ONE_CUTS[t]:
            s = s + m * (X[IDX[pr]] * Y[IDX[tr]] - Y[IDX[pr]] * X[IDX[tr]])
        Z[k] = s
    return Z

def rank_mod(rows, P):
    rows = [[x % P for x in r] for r in rows]
    rk, col, ncol = 0, 0, len(rows[0]) if rows else 0
    for col in range(ncol):
        piv = next((i for i in range(rk, len(rows)) if rows[i][col]), None)
        if piv is None: continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        inv = pow(rows[rk][col], -1, P)
        rows[rk] = [x * inv % P for x in rows[rk]]
        for i in range(len(rows)):
            if i != rk and rows[i][col]:
                f = rows[i][col]
                rows[i] = [(x - f * y) % P for x, y in zip(rows[i], rows[rk])]
        rk += 1
    return rk

def nullspace_Q(rows, ncol):
    """basis of {phi : rows phi = 0} over Q (Fractions)"""
    M = [[Fraction(x) for x in r] for r in rows]
    piv_cols, rk = [], 0
    for col in range(ncol):
        piv = next((i for i in range(rk, len(M)) if M[i][col] != 0), None)
        if piv is None: continue
        M[rk], M[piv] = M[piv], M[rk]
        inv = 1 / M[rk][col]
        M[rk] = [x * inv for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][col] != 0:
                f = M[i][col]
                M[i] = [x - f * y for x, y in zip(M[i], M[rk])]
        piv_cols.append(col); rk += 1
    free = [c for c in range(ncol) if c not in piv_cols]
    basis = []
    for fc in free:
        v = [Fraction(0)] * ncol; v[fc] = Fraction(1)
        for r, pc in enumerate(piv_cols):
            v[pc] = -M[r][fc]
        basis.append(v)
    return basis

def unit(t):
    v = [0] * len(TL); v[IDX[t]] = 1; return v

# ---------------------------------------------------------------- log of a character
def monotone_labelings(t, k):
    """labelings l: vertices -> 1..k with l(child) <= l(parent), surjective"""
    par, chl = to_vertices(t)
    n = len(par)
    order_v = list(range(n))  # parents come before children in to_vertices numbering
    lab = [0] * n
    def rec(i):
        if i == n:
            if len(set(lab)) == k: yield lab[:]
            return
        hi = k if i == 0 else lab[par[i]]
        for l in range(1, hi + 1):
            lab[i] = l
            yield from rec(i + 1)
    yield from rec(0)

_TV = {}
def components(t, verts):
    """trees of the forest induced on the vertex set verts"""
    if t not in _TV: _TV[t] = to_vertices(t)
    par, chl = _TV[t]
    vs = set(verts)
    tops = [v for v in vs if par[v] not in vs]
    def can(v):
        return canon(tuple(can(w) for w in chl[v] if w in vs))
    return [can(v) for v in tops]

_LAB = {}
def labeling_forests(t):
    """for each k: list of the multisets of trees (one forest per level) over the monotone surjective labelings"""
    if t not in _LAB:
        n = order(t)
        _LAB[t] = {k: [[u for j in range(1, k + 1) for u in components(t, [v for v in range(n) if lab[v] == j])]
                       for lab in monotone_labelings(t, k)] for k in range(1, n + 1)}
    return _LAB[t]

def log_char(alpha, one, zero):
    """log alpha = sum_k (-1)^(k+1)/k (alpha - eps)^{*k}, on the trees of TL"""
    X = []
    for t in TL:
        tot = zero
        for k, lst in labeling_forests(t).items():
            sk = zero
            for forest in lst:
                pr = one
                for u in forest:
                    pr = pr * alpha[u]
                sk = sk + pr
            tot = tot + sk * ((-1) ** (k + 1)) / k
        X.append(tot)
    return X

def main():
    P = 2147483629
    rng = random.Random(3)
    # 1. Jacobi
    Fp.P = P
    def rnd(lo=1): return [Fp(rng.randrange(P)) if DEG[k] >= lo else Fp(0) for k in range(len(TL))]
    X, Y, Z = rnd(), rnd(), rnd()
    J = [a + b + c for a, b, c in zip(bracket(X, bracket(Y, Z, Fp(0)), Fp(0)), bracket(Y, bracket(Z, X, Fp(0)), Fp(0)),
                                      bracket(Z, bracket(X, Y, Fp(0)), Fp(0)))]
    print("1. Jacobi identity holds on random elements mod P:", all(x.v == 0 for x in J))
    # 2. [g,g]
    br_rows = []
    for t1 in TL:
        for t2 in TL:
            if IDX[t1] < IDX[t2] and order(t1) + order(t2) <= PMAX:
                br_rows.append([int(x.v) if x.v < P // 2 else int(x.v) - P for x in bracket([Fp(v) for v in unit(t1)], [Fp(v) for v in unit(t2)], Fp(0))])
    T = [len(trees(n)) for n in range(1, PMAX + 2)]
    gg, d = [], []
    for n in range(1, PMAX + 1):
        cols = [k for k in range(len(TL)) if DEG[k] == n]
        rows = [[r[k] for k in cols] for r in br_rows if any(r[k] for k in cols)]
        rk = rank_mod(rows, P) if rows else 0
        gg.append(rk); d.append(T[n - 1] - rk)
    # generating function: 1 - 1/S, S = sum_{n>=0} T_{n+1} x^n
    S = [T[n] for n in range(PMAX + 1)]
    inv = [Fraction(1)]
    for n in range(1, PMAX + 1):
        inv.append(-sum(S[k] * inv[n - k] for k in range(1, n + 1)))
    gen = [-inv[n] for n in range(1, PMAX + 1)]
    print("2. T_n:", T[:PMAX], " dim [g,g]_n:", gg, " d_n = T_n - dim[g,g]_n:", d, " sum:", sum(d))
    print("   generators from 1 - 1/sum T_(n+1) x^n:", [int(x) for x in gen], " agree:", [int(x) for x in gen] == d)
    # 3. orbit span
    samples = []
    for _ in range(120):
        B = [Fp(rng.randrange(P)) if 2 <= DEG[k] <= PMAX - 1 else Fp(0) for k in range(len(TL))]
        v = [Fp(v) for v in unit(())]
        term, acc = v, [Fp(0)] * len(TL)
        for j in range(1, PMAX):
            term = [x / j for x in bracket(B, term, Fp(0))]
            acc = [a + x for a, x in zip(acc, term)]
        samples.append([x.v for x in acc])
    per = []
    for n in range(1, PMAX + 1):
        cols = [k for k in range(len(TL)) if DEG[k] == n]
        per.append(rank_mod([[s[k] for k in cols] for s in samples], P))
    full = rank_mod(samples, P)
    print("3. orbit span rank per degree:", per, " sum:", sum(per), " rank of stacked vectors:", full)
    print("   equals dim [g,g]_n per degree:", per == gg, " => functionals constant on the orbit:",
          sum(T[:PMAX]) - full, "of", sum(T[:PMAX]), "coordinates")
    # conditions: codimension of the orbit through order 7 = T_7 + 1
    print("   effective-order conditions through order 7 (T_7 + 1):", T[PMAX - 1] + 1,
          "; nonlinear in log alpha:", T[PMAX - 1] + 1 - (sum(T[:PMAX]) - full))
    # 4. abelian invariants at methods
    ann = {}
    for n in range(1, PMAX + 1):
        cols = [k for k in range(len(TL)) if DEG[k] == n]
        rows = [[r[k] for k in cols] for r in br_rows if any(r[k] for k in cols)]
        ann[n] = (cols, nullspace_Q(rows, len(cols)) if rows else [[Fraction(int(i == j)) for i in range(len(cols))] for j in range(len(cols))])
    print("   annihilator dims:", [len(ann[n][1]) for n in ann])
    # tall-tree functional is among them
    mp.mp.dps = 60
    one, zero = mp.mpf(1), mp.mpf(0)
    frac = lambda x: mp.mpf(x.numerator) / x.denominator
    def inv_defects(X, pmax):
        """max over n <= pmax of |phi(X) - phi(delta_.)| over the annihilator basis, per degree"""
        out = []
        for n in range(1, pmax + 1):
            cols, basis = ann[n]
            m = zero
            for phi in basis:
                val = sum((frac(phi[i]) * X[cols[i]] for i in range(len(cols))), zero)
                if n == 1: val -= frac(phi[0])
                m = max(m, abs(val))
            out.append(m)
        return out
    e = {t: one / gamma(t) for t in TL}
    Xe = log_char(e, one, zero)
    print("4. log e = delta_.:", max(abs(Xe[k] - (1 if TL[k] == () else 0)) for k in range(len(TL))) < mp.mpf("1e-55"))
    D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../effective_order/methods")
    from test_methods_b import load
    A5 = [[Fraction(0)] * 5 for _ in range(5)]
    A5[1][0] = Fraction(1, 5); A5[2][1] = Fraction(2, 5); A5[3][0] = Fraction(3, 16); A5[3][2] = Fraction(5, 16)
    A5[4][0] = Fraction(1, 4); A5[4][2] = Fraction(-5, 4); A5[4][3] = Fraction(2)
    b5 = [Fraction(1, 6), 0, 0, Fraction(2, 3), Fraction(1, 6)]
    meths = [("Butcher 1969 (5,5)", [[frac(Fraction(x)) for x in r] for r in A5], [frac(Fraction(x)) for x in b5])]
    for pat in ("s6_p6_eff_p6test_[1-4].txt", "s8_p7_eff_*.txt", "s7_p7_eff_cat_p7s7C_1.txt"):
        for f in sorted(glob.glob(os.path.join(D, pat))):
            meths.append((os.path.basename(f),) + load(f))
    for name, A, b in meths:
        _, alpha = elementary(A, b, TL, one, zero)
        X = log_char(alpha, one, zero)
        A2 = [r[:] for r in A]; A2[-1][1] += mp.mpf("1e-3")
        _, alpha2 = elementary(A2, b, TL, one, zero)
        X2 = log_char(alpha2, one, zero)
        print(f"   {name}: max |phi(log alpha) - phi(.)| per degree 1..7:",
              [mp.nstr(x, 2) for x in inv_defects(X, PMAX)], " perturbed:", [mp.nstr(x, 2) for x in inv_defects(X2, PMAX)], flush=True)

if __name__ == "__main__":
    main()


def br_rows_Q():
    """brackets [t1, t2] of basis trees, |t1| + |t2| <= PMAX, as integer rows"""
    rows = []
    for t1 in TL:
        for t2 in TL:
            if IDX[t1] < IDX[t2] and order(t1) + order(t2) <= PMAX:
                rows.append(bracket([Fraction(v) for v in unit(t1)], [Fraction(v) for v in unit(t2)], Fraction(0)))
    return rows
