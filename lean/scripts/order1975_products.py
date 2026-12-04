"""Checks for the proof of Theorem 4.3 of Butcher (1975) (blueprint Sec. 4, NOTES 5, 8, 9).

Part 1 (symbolic tableau, Butcher stages 2..s, free a, b, c, d, symbolic m, n):
  for each pair (U,V) built literally from the printed formulas, compare the matrix product
  sum_k U(i,k) V(k,j) (over the stages that the matrices use) with the formal product
  b^T X_i Y_j d summed over ALL stages 2..s (X_i, Y_j the operator words of row i / column j).
  Also print the staircase (pivot) structure of the last r rows / columns.
Part 2 (formal, exact rationals): evaluate b^T X_i Y_j d with the (m,n)-conditions, check the
  block form [H 0; 0 0], the formula for H, and the longest word used.
"""
import sys
import sympy as sp
from fractions import Fraction as Fr
from math import factorial
from order1975_engine import cond_value

m, n = sp.symbols('m n')


def setup(s):
    idx = list(range(2, s + 1))
    a = {(i, j): (sp.Symbol('a%d_%d' % (i, j)) if j < i else 0) for i in idx for j in idx}
    b = {i: sp.Symbol('b%d' % i) for i in idx}
    c = {i: sp.Symbol('c%d' % i) for i in idx}
    d = {i: sp.Symbol('d%d' % i) for i in idx}
    return idx, a, b, c, d


def right_vec(Ywords, idx, a, c, d):
    """sum coeff * (Y d) as a stage vector."""
    out = {i: 0 for i in idx}
    for Y, co in Ywords.items():
        v = dict(d)
        for Z in reversed(Y):
            if Z == 'A':
                v = {i: sum(a[i, j] * v[j] for j in idx) for i in idx}
            else:
                v = {i: c[i] * v[i] for i in idx}
        for i in idx:
            out[i] += co * v[i]
    return {i: sp.expand(out[i]) for i in idx}


def left_vec(Xwords, idx, a, b, c):
    """sum coeff * (b^T X) as a stage (row) vector."""
    out = {i: 0 for i in idx}
    for X, co in Xwords.items():
        u = dict(b)
        for Z in X:  # b^T Z1 Z2 ... : apply Z1 first on the left
            if Z == 'A':
                u = {j: sum(u[i] * a[i, j] for i in idx) for j in idx}
            else:
                u = {j: u[j] * c[j] for j in idx}
        for j in idx:
            out[j] += co * u[j]
    return {j: sp.expand(out[j]) for j in idx}


def W(*parts):
    w = ()
    for p_ in parts:
        w += tuple(p_)
    return w


def rows_cols(q, r):
    """Operator words for the rows/columns of the three pairs (Butcher's U1,V1,U2,V2,U3 and
    the corrected V3 of the blueprint). Rows: dict X->coeff (b^T X); cols: dict Y->coeff (Y d)."""
    U1, V1, U2, V2, U3, V3c = [], [], [], [], [], []
    for i in range(1, q + r + 1):
        if i <= q:
            U1.append({W('A', 'C' * (i - 1)): 1})
            U2.append({W('C' * (i - 1)): 1})
        else:
            ip = i - q - 1
            U1.append({W('A', 'A' * ip): 1, W('AC', 'A' * ip): -1, W('AA', 'A' * ip): -(n + 2)})
            U2.append({W('A' * ip): 1, W('C', 'A' * ip): -1, W('A', 'A' * ip): -(n + 1)})
    U3 = U2
    for j in range(1, q + r + 1):
        if j <= q:
            V1.append({W('C' * (j - 1)): 1})
            V2.append({W('C' * (j - 1), 'A'): 1})
            V3c.append({W('C' * j): 1})
        else:
            jp = j - q - 1
            V1.append({W('A' * jp, 'C'): 1, W('A' * jp, 'A'): -(m + 1)})
            V2.append({W('A' * jp, 'CA'): 1, W('A' * jp, 'AA'): -(m + 2)})
            if jp == 0:
                V3c.append({W('C', 'C'): 1, W('C', 'A'): -(m + 1)})        # C delta
            else:
                V3c.append({W('A' * (jp + 1), 'C'): 1, W('A' * (jp + 1), 'A'): -(m + 1)})  # A^{jp+1} delta
    return U1, V1, U2, V2, U3, V3c


def V3_printed(q, r, idx, a, c, d):
    """Butcher's printed V3 as a function (k, j) -> entry, k = 1..s-2 (row index), j = 1..q+r."""
    s = idx[-1]
    dd = right_vec({('A',): 1}, idx, a, c, d)        # d^(1)
    delta = {l: c[l] * d[l] - (m + 1) * dd[l] for l in idx}
    def Apow(v, e):
        for _ in range(e):
            v = {i: sum(a[i, j] * v[j] for j in idx) for i in idx}
        return v
    def entry(k, j):
        st = 2 if k == 1 else k + 2
        if j <= q:
            return c[st] ** j * d[st]
        if j == q + 1:
            return c[st] * (c[st] * d[st] - (m + 1) * dd[st])
        st2 = k + 2   # printed: a^{(j-q-1)}_{k+2,l} for every k (k = 1 -> stage 3)
        return sp.expand(Apow(delta, j - q - 1)[st2])
    return entry


def part1(s, q, r):
    print("=== Part 1: symbolic tableau, Butcher s = %d (stages 2..%d), q = %d, r = %d ===" % (s, s, q, r))
    idx, a, b, c, d = setup(s)
    U1, V1, U2, V2, U3, V3c = rows_cols(q, r)
    L = lambda X: left_vec(X, idx, a, b, c)
    R = lambda Y: right_vec(Y, idx, a, c, d)
    U1v = [L(X) for X in U1]; V1v = [R(Y) for Y in V1]
    U2v = [L(X) for X in U2]; V2v = [R(Y) for Y in V2]
    V3v = [R(Y) for Y in V3c]
    full = lambda u, v: sp.expand(sum(u[k] * v[k] for k in idx))
    # stage sets used by the matrices
    S1 = list(range(2, s))            # U1, V1: k = 1..s-2 -> stage k+1
    S2 = list(range(3, s + 1))        # U2, V2: stage k+2
    S3 = [2] + list(range(4, s + 1))  # U3, V3: k = 1 -> 2, k > 1 -> k+2
    res = lambda u, v, S, sub=None: sp.expand(sum(u[k] * v[k] for k in S))
    ok = True
    for name, Us, Vs, S in (("U1V1", U1v, V1v, S1), ("U2V2", U2v, V2v, S2)):
        bad = [(i, j) for i in range(q + r) for j in range(q + r)
               if sp.expand(res(Us[i], Vs[j], S) - full(Us[i], Vs[j])) != 0]
        print("%s: restricted matrix product == formal full product b^T X Y d for all entries: %s"
              % (name, not bad))
        ok &= not bad
    # the vanishing that justifies the restriction
    print("U1 rows vanish at stage s:", all(sp.expand(u[s]) == 0 for u in U1v))
    print("V2 columns vanish at stage 2:", all(sp.expand(v[2]) == 0 for v in V2v))
    # case (iii): c3 = 0
    sub = {c[3]: 0}
    U3v = [{k: sp.expand(u[k].subs(sub)) for k in idx} for u in U2v]
    V3cv = [{k: sp.expand(v[k].subs(sub)) for k in idx} for v in V3v]
    print("corrected V3 columns vanish at stage 3 when c3 = 0:", all(v[3] == 0 for v in V3cv))
    bad = [(i, j) for i in range(q + r) for j in range(q + r)
           if sp.expand(res(U3v[i], V3cv[j], S3) - full(U3v[i], V3cv[j])) != 0]
    print("U3 V3(corrected), c3 = 0: restricted product == formal full product: %s" % (not bad))
    ok &= not bad
    # printed V3: compare its entries with the corrected/intended ones, and the product
    ent = V3_printed(q, r, idx, a, c, d)
    diffs = []
    for i in range(q + r):
        for j in range(q + r):
            lit = sp.expand(sum(U3v[i][S3[k - 1]] * ent(k, j + 1).subs(sub) for k in range(1, s - 1)))
            # the formal full product the printed columns are meant to represent:
            jp = j + 1 - q - 1
            if j + 1 <= q + 1:
                Yd = V3cv[j]
            else:   # printed column = A^{jp} delta
                Yd = {k: sp.expand(v.subs(sub)) for k, v in
                      R({W('A' * jp, 'C'): 1, W('A' * jp, 'A'): -(m + 1)}).items()}
            dif = sp.factor(lit - full(U3v[i], Yd))
            if dif != 0:
                diffs.append(((i + 1, j + 1), dif))
    print("printed V3 (columns j > q+1 = A^{j-q-1} delta, row k=1 taken at stage 3): entries where")
    print("  the literal product U3 V3 differs from b^T X (A^{j-q-1} delta) [c3 = 0]:")
    for (ij, dif) in diffs:
        print("   ", ij, dif)
    # staircases
    print("staircases (last r rows / columns; pivot stage and value):")
    def show_rows(name, Us, S, last_first=True):
        for t in range(r):
            u = Us[q + t]
            nz = [k for k in S if sp.expand(u[k]) != 0]
            piv = max(nz)
            print("   %s row q+%d: nonzero stages %s, pivot stage %d, pivot = %s"
                  % (name, t + 1, nz, piv, sp.factor(u[piv])))
    def show_cols(name, Vs, S):
        for t in range(r):
            v = Vs[q + t]
            nz = [k for k in S if sp.expand(v[k]) != 0]
            piv = min(nz)
            print("   %s col q+%d: nonzero stages %s, pivot stage %d, pivot = %s"
                  % (name, t + 1, nz, piv, sp.factor(v[piv])))
    show_rows("U1", U1v, S1); show_cols("V1", V1v, S1)
    show_rows("U2", U2v, S2); show_cols("V2", V2v, S2)
    show_rows("U3", U3v, S3); show_cols("V3c", V3cv, S3)
    return ok


def part2(qmax=6, rmax=6):
    print("=== Part 2: formal products under the (m,n)-conditions (exact) ===")
    for q in range(1, qmax + 1):
        for r in range(1, rmax + 1):
            for mm in range(0, 4):
                for nn in range(0, 4):
                    U1, V1, U2, V2, U3, V3c = rows_cols(q, r)
                    num = lambda X: {k: Fr(int(sp.sympify(v).subs({m: mm, n: nn}))) for k, v in X.items()}
                    for name, Us, Vs, Hf in (
                        ("U1V1", U1, V1, lambda i, j: Fr(factorial(i + j + mm - 2), factorial(mm) * factorial(i + j + mm + nn))),
                        ("U2V2", U2, V2, lambda i, j: Fr(factorial(i + j + mm - 1), factorial(mm + 1) * factorial(i + j + mm + nn))),
                        ("U3V3", U3, V3c, lambda i, j: Fr(factorial(i + j + mm - 1), factorial(mm) * factorial(i + j + mm + nn)))):
                        maxlen = -1
                        for i in range(1, q + r + 1):
                            for j in range(1, q + r + 1):
                                val = Fr(0)
                                for X, cx in num(Us[i - 1]).items():
                                    for Y, cy in num(Vs[j - 1]).items():
                                        w = X + Y
                                        maxlen = max(maxlen, len(w))
                                        val += cx * cy * cond_value(mm, nn, w)
                                expect = Hf(i, j) if (i <= q and j <= q) else 0
                                assert val == expect, (name, q, r, mm, nn, i, j, val, expect)
                        assert maxlen == max(2 * q - 1, q + r, 2 * r + 1), (name, q, r, maxlen)
    print("for 1<=q,r<=%d, 0<=m,n<=3: U1V1, U2V2, U3V3(corrected) = [H 0; 0 0] with" % qmax)
    print("  H1 = (i+j+m-2)!/(m!(i+j+m+n)!), H2 = (i+j+m-1)!/((m+1)!(i+j+m+n)!),")
    print("  H3 = (i+j+m-1)!/(m!(i+j+m+n)!); longest word = max(2q-1, q+r, 2r+1) in each: OK")


if __name__ == '__main__':
    ok = True
    for (s, q, r) in ((7, 2, 2), (8, 3, 2), (9, 2, 3)):
        ok &= part1(s, q, r)
    part2()
    print("ALL PART-1 IDENTITIES:", ok)
