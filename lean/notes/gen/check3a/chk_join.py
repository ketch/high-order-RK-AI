#!/usr/bin/env python3
"""Independent exact check of the algebraic ORDINARY argument (check 3a; own code, does not use join/jlib.py).

For small systems a1 (FrontA at e) and a2 (FrontA at e'), the join of CONSTRUCT Theorem 2 is built literally:
first block (h1 a1, h1 C1), second block = reflection of (h2 a2, h2 C2) (transpose, reversed stages, c -> 1 - c),
L'(x,s) = (L1 x, y(L^ phi(x) - phi(L1 x)) + L2 s), z' = (1, 0), b'(x,s) = <phi(x)> + sum(s),
then the change of coordinates s -> s + W x with C2 W - W C1 = R_C.

  (A) at random rational (h1, h2), exactly over Q: the Sylvester equation is solved as a general linear system and T is
      inverted by Gaussian elimination (no closed forms); checked: (1) of CONSTRUCT, C = T C' T^-1 diagonal, A
      strictly lower triangular, A eta = C eta, b w(A,C) eta = <w(J,t)1> for all |w| <= e+e'+1; the number of words of
      length e+e'+2 that fail is printed.  Rows here are computed directly for the scaled systems, with random null rows.
  (B) symbolically in h1 = h and mu = 1/h2 (sympy), with the rows h^-d B_d and the null-row choice
      Bt_d = mu^d B''_d (d >= 1), Bt_0 = B''_0 + sum_s' mu^(e'+1+s') eps^(s'):  eta_sigma from W = R_C/(X - h c)
      equals the closed form (CF); P = X^(e+1) prod_v (X - h c_v) eta is a polynomial in h with
      P(0) = X^N1 Y(t^(e+1)); Y(t^(e+1)) = G_s(mu) != 0; hence eta_sigma is not identically 0.
  (C) controls: a second system with e_1 in F_2 (FrontB fails at stage 1): eta == 0 there for random choices of rows;
      coefficient rows chosen to vanish at a stage without the null-row term: eta == 0 there; a wrong variant of (CF)
      (exponent e instead of e+1) is rejected by the same comparison.

Usage: python3 chk_join.py [seed]      (laptop, well under a minute)
"""
import itertools
import random
import sys
from fractions import Fraction as Fr

import sympy as sp

# ---------------------------------------------------------------- polynomials: coefficient lists of Fractions


def padd(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]


def pscale(a, p):
    return [a * x for x in p]


def pmul(p, q):
    r = [Fr(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i + j] += x * y
    return r


def pJ(p):  # integral from 0
    return [Fr(0)] + [Fr(x) / (i + 1) for i, x in enumerate(p)]


def pT(p):  # multiplication by t
    return [Fr(0)] + list(p)


def ang(p):  # integral over [0,1]
    return sum((Fr(x) / (i + 1) for i, x in enumerate(p)), Fr(0))


def coeff(p, d):
    return p[d] if d < len(p) else 0


ONE = [Fr(1)]


def one_minus_t_pow(d):
    r = [Fr(1)]
    for _ in range(d):
        r = pmul(r, [Fr(1), Fr(-1)])
    return r


def words(L):
    out = []
    for k in range(L + 1):
        out += list(itertools.product('AC', repeat=k))
    return out


def wpoly(w, f=ONE):  # w = Z1...Zk acts as Z1(Z2(...f))
    p = list(f)
    for Z in reversed(w):
        p = pJ(p) if Z == 'A' else pT(p)
    return p

# ---------------------------------------------------------------- linear algebra over Q (Fractions)


def rref(M):
    M = [list(r) for r in M]
    piv = []
    r = 0
    ncol = len(M[0]) if M else 0
    for c in range(ncol):
        k = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if k is None:
            continue
        M[r], M[k] = M[k], M[r]
        inv = 1 / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    return M[:r], piv


def rank(M):
    return len(rref(M)[0]) if M else 0


def nullspace(M, n):
    """Basis of {x in Q^n : M x = 0}."""
    if not M:
        return [[Fr(int(i == j)) for i in range(n)] for j in range(n)]
    R, piv = rref(M)
    free = [c for c in range(n) if c not in piv]
    out = []
    for f in free:
        x = [Fr(0)] * n
        x[f] = Fr(1)
        for i, c in enumerate(piv):
            x[c] = -R[i][f]
        out.append(x)
    return out


def solve(M, rhs, n):
    """One solution x of M x = rhs (M: list of rows, n unknowns), or None."""
    aug = [list(r) + [b] for r, b in zip(M, rhs)]
    R, piv = rref(aug)
    if n in piv:
        return None
    x = [Fr(0)] * n
    for i, c in enumerate(piv):
        x[c] = R[i][n]
    return x


def matmul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), Fr(0)) for j in range(len(B[0]))] for i in range(len(A))]


def matvec(A, v):
    return [sum((A[i][k] * v[k] for k in range(len(v))), Fr(0)) for i in range(len(A))]


def inverse(A):
    n = len(A)
    aug = [list(A[i]) + [Fr(int(i == j)) for j in range(n)] for i in range(n)]
    R, piv = rref(aug)
    assert piv == list(range(n)), "singular"
    return [r[n:] for r in R]

# ---------------------------------------------------------------- systems


class System:
    """Strictly lower triangular a (N x N, Fractions); nodes c = A 1."""

    def __init__(self, a):
        self.a = [[Fr(x) for x in r] for r in a]
        self.N = len(a)
        for i in range(self.N):
            for j in range(i, self.N):
                assert self.a[i][j] == 0
        self.c = [sum(self.a[i], Fr(0)) for i in range(self.N)]

    def col(self, w):
        v = [Fr(1)] * self.N
        for Z in reversed(w):
            v = matvec(self.a, v) if Z == 'A' else [self.c[i] * v[i] for i in range(self.N)]
        return v

    def colmat(self, e):  # list of (column, polynomial) for |w| <= e
        return [(self.col(w), wpoly(w)) for w in words(e)]

    def coeff_row_eqs(self, e):
        """Equations r . col_w = target_w, as a matrix with rows indexed by words."""
        cm = self.colmat(e)
        return [col for col, _ in cm], [p for _, p in cm]

    def row_for(self, e, nu_coeffs, rnd=None):
        """A row r with r . w1 = nu(w^) for |w| <= e, nu(t^d) = nu_coeffs[d]; plus a random null row if rnd."""
        cols, polys = self.coeff_row_eqs(e)
        rhs = [sum((nu_coeffs[d] * coeff(p, d) for d in range(e + 1)), Fr(0)) for p in polys]
        r = solve(cols, rhs, self.N)
        if r is None:
            return None
        if rnd is not None:
            for z in self.null_rows(e):
                k = Fr(rnd.randint(-3, 3))
                r = [x + k * y for x, y in zip(r, z)]
        return r

    def null_rows(self, e):
        cols, _ = self.coeff_row_eqs(e)
        return nullspace(cols, self.N)

    def frontA(self, e):
        # FrontA iff r . w1 = nu(w^) (|w| <= e) is solvable for nu = lcoeff_d, d <= e (then for all nu by linearity)
        return all(self.row_for(e, [Fr(int(d == dd)) for dd in range(e + 1)]) is not None for d in range(e + 1))

    def all_rows(self, e):
        """Basis (projected to r) of {(r, nu) : r . w1 = nu(w^), |w| <= e}."""
        cols, polys = self.coeff_row_eqs(e)
        n = self.N + e + 1
        M = [list(col) + [-coeff(p, d) for d in range(e + 1)] for col, p in zip(cols, polys)]
        return [(x[:self.N], x[self.N:]) for x in nullspace(M, n)]

    def frontB_fails(self, e):
        basis = self.all_rows(e)
        return [s for s in range(self.N) if all(r[s] == 0 for r, _ in basis)]

    def unit_cols_in_F(self, e):
        """Stages s with e_s in E_e and polynomial 0: e_s = sum alpha_w w1 with sum alpha_w w^ = 0."""
        cols, polys = self.coeff_row_eqs(e)
        W = len(cols)
        out = []
        for s in range(self.N):
            eqs = [[cols[k][i] for k in range(W)] for i in range(self.N)]
            rhs = [Fr(int(i == s)) for i in range(self.N)]
            eqs += [[coeff(polys[k], d) for k in range(W)] for d in range(e + 1)]
            rhs += [Fr(0)] * (e + 1)
            if solve(eqs, rhs, W) is not None:
                out.append(s)
        return out


def rand_system(N, rnd):
    a = [[Fr(rnd.randint(-6, 6), rnd.randint(1, 5)) if j < i else Fr(0) for j in range(N)] for i in range(N)]
    return System(a)


def rand_admissible(N, e, rnd):
    """A random system with FrontA at e (redrawn until the rank test passes)."""
    while True:
        S = rand_system(N, rnd)
        if S.frontA(e):
            return S


def euler_extrap(k):
    """Stage 0, then for n = 2..k+1 the Euler stages j/n, j = 1..n-1 (Y_j = Y_0 + (1/n) sum_{i<j} f(Y_i))."""
    idx = [(0, 0)]
    for n in range(2, k + 2):
        idx += [(n, j) for j in range(1, n)]
    N = len(idx)
    a = [[Fr(0)] * N for _ in range(N)]
    for I, (n, j) in enumerate(idx):
        if n == 0:
            continue
        a[I][0] = Fr(1, n)
        for J, (n2, j2) in enumerate(idx):
            if n2 == n and 1 <= j2 < j:
                a[I][J] = Fr(1, n)
    return System(a)


def rk4():
    return System([[0, 0, 0, 0], [Fr(1, 2), 0, 0, 0], [0, Fr(1, 2), 0, 0], [0, 0, 1, 0]])


def F_unit_system():
    """e' = 2, 4 stages, c_i^2 = 2 (A c)_i at stages 2, 3 but not at 1: c^2 - 2Ac = c_1^2 e_1, so e_1 in F_2."""
    a = [[0, 0, 0, 0],
         [Fr(1, 2), 0, 0, 0],
         [Fr(2, 9), Fr(1, 9), 0, 0],
         [Fr(1, 16), Fr(5, 16), Fr(3, 8), 0]]
    return System(a)

# ---------------------------------------------------------------- the join at a rational point (part A)


def join_numeric(S1, S2, e, e2, h1, h2, rnd, B=None, Bt=None):
    """Literal construction; rows computed directly for the scaled systems (random null rows) unless given."""
    N1, N2 = S1.N, S2.N
    T1 = System([[h1 * x for x in r] for r in S1.a])
    T2 = System([[h2 * x for x in r] for r in S2.a])
    if B is None:
        B = [T1.row_for(e, [Fr(int(d == dd)) for dd in range(e + 1)], rnd) for d in range(e + 1)]
    if Bt is None:
        Bt = [T2.row_for(e2, [Fr(int(d == dd)) for dd in range(e2 + 1)], rnd) for d in range(e2 + 1)]
    assert all(x is not None for x in B + Bt)
    # first block
    A1 = T1.a
    C1 = [[T1.c[i] if i == j else Fr(0) for j in range(N1)] for i in range(N1)]
    # second block: sigma <-> stage N2-1-sigma; A2 = P a2s^T P, C2 = 1 - P C P
    A2 = [[T2.a[N2 - 1 - sp_][N2 - 1 - s] for sp_ in range(N2)] for s in range(N2)]
    X = [1 - T2.c[N2 - 1 - s] for s in range(N2)]
    C2 = [[X[i] if i == j else Fr(0) for j in range(N2)] for i in range(N2)]

    def phi(x):
        return [sum((B[d][v] * x[v] for v in range(N1)), Fr(0)) for d in range(e + 1)]

    def y(q):
        return [sum((ang(pmul(one_minus_t_pow(d), q)) * Bt[d][N2 - 1 - s] for d in range(e2 + 1)), Fr(0))
                for s in range(N2)]

    # check (1): sum_sigma (u(A2,C2) y(q))_sigma = <u(J,t) q> for |u| <= e', several q
    for q in [ONE, [Fr(0), Fr(1)], [Fr(2), Fr(-1), Fr(3)], [Fr(0)] * (e + 1) + [Fr(1)], [Fr(1)] * (e + 2)]:
        for u in words(e2):
            v = y(q)
            for Z in reversed(u):
                v = matvec(A2, v) if Z == 'A' else matvec(C2, v)
            assert sum(v, Fr(0)) == ang(wpoly(u, q)), ("(1) fails", u, q)
    ev = [[Fr(int(i == v)) for i in range(N1)] for v in range(N1)]
    RA = [[None] * N1 for _ in range(N2)]
    RC = [[None] * N1 for _ in range(N2)]
    for v in range(N1):
        pv = phi(ev[v])
        ya = y(padd(pJ(pv), pscale(-1, phi(matvec(A1, ev[v])))))
        yc = y(padd(pT(pv), pscale(-1, phi(matvec(C1, ev[v])))))
        for s in range(N2):
            RA[s][v] = ya[s]
            RC[s][v] = yc[s]
    n = N1 + N2

    def blocks(M11, M21, M22):
        return [[(M11[i][j] if j < N1 else Fr(0)) if i < N1 else
                 (M21[i - N1][j] if j < N1 else M22[i - N1][j - N1]) for j in range(n)] for i in range(n)]
    Ap = blocks(A1, RA, A2)
    Cp = blocks(C1, RC, C2)
    zp = [Fr(1)] * N1 + [Fr(0)] * N2
    bp = [ang(phi(ev[v])) for v in range(N1)] + [Fr(1)] * N2
    # Sylvester C2 W - W C1 = RC as a general linear system in the N2*N1 unknowns W[s][v]
    eqs, rhs = [], []
    for s in range(N2):
        for v in range(N1):
            row = [Fr(0)] * (N2 * N1)
            for k in range(N2):
                row[k * N1 + v] += C2[s][k]
            for k in range(N1):
                row[s * N1 + k] -= C1[k][v]
            eqs.append(row)
            rhs.append(RC[s][v])
    wsol = solve(eqs, rhs, N2 * N1)
    assert wsol is not None, "Sylvester equation not solvable (common node?)"
    W = [[wsol[s * N1 + v] for v in range(N1)] for s in range(N2)]
    T = blocks([[Fr(int(i == j)) for j in range(N1)] for i in range(N1)], W,
               [[Fr(int(i == j)) for j in range(N2)] for i in range(N2)])
    Ti = inverse(T)
    A = matmul(matmul(T, Ap), Ti)
    C = matmul(matmul(T, Cp), Ti)
    eta = matvec(T, zp)
    b = [sum((bp[k] * Ti[k][j] for k in range(n)), Fr(0)) for j in range(n)]
    cdiag = [C[i][i] for i in range(n)]
    assert all(C[i][j] == 0 for i in range(n) for j in range(n) if i != j), "C not diagonal"
    assert cdiag == T1.c + X, "unexpected nodes"
    assert all(A[i][j] == 0 for i in range(n) for j in range(i, n)), "A not strictly lower"
    assert matvec(A, eta) == [cdiag[i] * eta[i] for i in range(n)], "A eta != C eta"
    p = e + e2 + 2
    nfail_top = 0
    for w in words(p):
        v = list(eta)
        for Z in reversed(w):
            v = matvec(A, v) if Z == 'A' else [cdiag[i] * v[i] for i in range(n)]
        ok = sum((b[i] * v[i] for i in range(n)), Fr(0)) == ang(wpoly(w))
        if len(w) <= p - 1:
            assert ok, ("order condition fails", w)
        elif not ok:
            nfail_top += 1
    return dict(eta=eta, X=X, nfail_top=nfail_top, ntop=2 ** p, B=B, Bt=Bt, c1=T1.c)

# ---------------------------------------------------------------- symbolic part (B)


h, mu = sp.symbols('h mu')


def S(x):
    return sp.Rational(x.numerator, x.denominator) if isinstance(x, Fr) else sp.sympify(x)


def sym_rows(S1, S2, e, e2, rnd, null_term=True, vanish_at=None):
    """B_d (unscaled a1), B''_d (unscaled a2), eps^(s), the rows Bt_d(mu) and G_s(mu)."""
    B = [S1.row_for(e, [Fr(int(d == dd)) for dd in range(e + 1)], rnd) for d in range(e + 1)]
    if vanish_at is None:
        B2 = [S2.row_for(e2, [Fr(int(d == dd)) for dd in range(e2 + 1)], rnd) for d in range(e2 + 1)]
    else:  # adversarial admissible choice: all B''_d vanish at stage vanish_at
        B2 = []
        nulls = S2.null_rows(e2)
        for d in range(e2 + 1):
            r = S2.row_for(e2, [Fr(int(d == dd)) for dd in range(e2 + 1)])
            if r[vanish_at] != 0:
                z = next(z for z in nulls if z[vanish_at] != 0)
                r = [x - r[vanish_at] / z[vanish_at] * y for x, y in zip(r, z)]
            B2.append(r)
    N2 = S2.N
    basis = S2.all_rows(e2)
    eps = []
    for s in range(N2):
        cand = [(r, nu) for r, nu in basis if r[s] != 0]
        if not cand:
            eps.append([Fr(0)] * N2)  # FrontB fails at s
            continue
        r, nu = cand[0]
        eps.append([r[i] - sum((nu[d] * B2[d][i] for d in range(e2 + 1)), Fr(0)) for i in range(N2)])
        # eps is a null row of order e'
        assert all(sum((eps[-1][i] * col[i] for i in range(N2)), Fr(0)) == 0 for col in S2.coeff_row_eqs(e2)[0])
    Bt = []
    for d in range(e2 + 1):
        row = [mu ** d * S(B2[d][i]) for i in range(N2)]
        if d == 0 and null_term:
            row = [row[i] + sum(mu ** (e2 + 1 + s) * S(eps[s][i]) for s in range(N2)) for i in range(N2)]
        Bt.append(row)
    return B, B2, eps, Bt


def sym_check(S1, S2, e, e2, rnd, null_term=True, vanish_at=None, label=''):
    N1, N2 = S1.N, S2.N
    B, B2, eps, Bt = sym_rows(S1, S2, e, e2, rnd, null_term, vanish_at)
    c = [S(x) for x in S1.c]
    ct = [S(x) for x in S2.c]
    t = sp.Symbol('t')

    def ang_s(expr):
        return sp.integrate(sp.expand(expr), (t, 0, 1))

    def y_s(q, sig):
        s = N2 - 1 - sig
        return sum(ang_s((1 - t) ** d * q) * Bt[d][s] for d in range(e2 + 1))

    def phi_s(v):  # phi(e_v) for the rows h^-d B_d of h a1
        return sum(h ** (-d) * S(B[d][v]) * t ** d for d in range(e + 1))

    zero_at, results, etas = [], [], []
    for sig in range(N2):
        s = N2 - 1 - sig
        X = 1 - ct[s] / mu
        # literal: R_C[sig][v] = y(t phi(e_v) - phi(C1 e_v)), W = R_C/(X - h c_v), eta = W 1
        eta = sum(y_s(sp.expand(t * phi_s(v) - h * c[v] * phi_s(v)), sig) / (X - h * c[v]) for v in range(N1))
        eta = sp.cancel(sp.together(eta))
        Ytop = sp.expand(y_s(t ** (e + 1), sig))
        beta = [sum(S(B[d][v]) * c[v] ** (e + 1) / (X - h * c[v]) for v in range(N1)) for d in range(e + 1)]
        CF = (Ytop + sum(h ** (e + 1 - d) * y_s(sp.expand((t - X) * t ** d), sig) * beta[d]
                         for d in range(e + 1))) / X ** (e + 1)
        assert sp.cancel(sp.together(eta - CF)) == 0, ("closed form fails", label, sig)
        wrong = (Ytop + sum(h ** (e - d) * y_s(sp.expand((t - X) * t ** d), sig) * beta[d]
                            for d in range(e + 1))) / X ** e
        wrong_ok = sp.cancel(sp.together(eta - wrong)) == 0
        Q = sp.prod([X - h * cv for cv in c])
        P = sp.cancel(sp.together(X ** (e + 1) * Q * eta))
        num, den = sp.fraction(P)
        assert not den.has(h), ("P has h in its denominator", label, sig)
        P0 = sp.cancel(P.subs(h, 0) - X ** N1 * Ytop)
        assert P0 == 0, ("P(0) != X^N1 Y(t^(e+1))", label, sig)
        # G_s(mu) = Y(t^(e+1)) as polynomial in mu; compare with the formula of the blueprint
        kap = [ang_s(t ** (e + 1) * (1 - t) ** d) for d in range(e2 + 1)]
        G = sum(kap[d] * S(B2[d][s]) * mu ** d for d in range(e2 + 1))
        if null_term:
            G += kap[0] * sum(S(eps[s2][s]) * mu ** (e2 + 1 + s2) for s2 in range(N2))
        assert sp.expand(G - Ytop) == 0
        if eta == 0:
            zero_at.append(s)
        etas.append(eta)
        assert (eta == 0) == (Ytop == 0), ("eta == 0 iff Y(t^(e+1)) == 0 fails", label, sig)
        if eta != 0:  # where eta == 0 every variant of (CF) gives 0
            results.append(wrong_ok)
    return zero_at, results, (B, B2, eps, Bt), etas


def run_case(label, S1, S2, e, e2, rnd, null_term=True, vanish_at=None):
    fa1, fa2 = S1.frontA(e), S2.frontA(e2)
    assert fa1 and fa2, ("FrontA fails", label, fa1, fa2)
    fb = S2.frontB_fails(e2)
    uF = S2.unit_cols_in_F(e2)
    assert fb == uF, ("FrontB failures != unit columns in F", fb, uF)
    # (A) two random rational points, rows computed for the scaled systems with random null rows
    tops = []
    for _ in range(2):
        while True:
            h1 = Fr(rnd.randint(1, 40), rnd.randint(41, 90)) * rnd.choice([1, -1])
            h2 = Fr(rnd.randint(1, 40), rnd.randint(41, 90)) * rnd.choice([1, -1])
            Xs = [1 - h2 * x for x in S2.c]
            if all(x - h1 * cv != 0 for x in Xs for cv in S1.c):
                break
        res = join_numeric(S1, S2, e, e2, h1, h2, rnd)
        tops.append(res['nfail_top'])
    # (B) symbolic
    zero_at, wrong, rows, etas = sym_check(S1, S2, e, e2, rnd, null_term, vanish_at, label)
    # the wrong variant can agree at a stage with X = 1 and beta = 0 (e.g. N1 = 1); require one rejection per case
    if any(e_ != 0 for e_ in etas):
        assert not all(wrong), "control failed: the wrong closed form was accepted at every stage"
    # (A') the literal eta at a rational point equals the symbolic eta with the same rows (substituted)
    B, B2, eps, Bt = rows
    h1 = Fr(3, 7)
    m = Fr(5, 3)
    Bnum = [[h1 ** (-d) * B[d][v] for v in range(S1.N)] for d in range(e + 1)]
    def F(x):
        x = sp.Rational(x)
        return Fr(int(x.p), int(x.q))
    Btnum = [[F(sp.sympify(Bt[d][i]).subs(mu, sp.Rational(5, 3))) for i in range(S2.N)] for d in range(e2 + 1)]
    X2 = [1 - x / m for x in S2.c]
    if all(x - h1 * cv != 0 for x in X2 for cv in S1.c):
        res = join_numeric(S1, S2, e, e2, h1, 1 / m, None, B=Bnum, Bt=Btnum)
        assert res['eta'][:S1.N] == [1] * S1.N
        for sig in range(S2.N):
            assert res['eta'][S1.N + sig] == F(etas[sig].subs({h: sp.Rational(3, 7), mu: sp.Rational(5, 3)})), \
                ("literal eta != symbolic eta", label, sig)
    else:
        raise AssertionError("common node at the comparison point")
    print(f"{label}: e={e}, e'={e2}, N1={S1.N}, N2={S2.N}: order {e + e2 + 2} holds exactly at 2 points "
          f"({tops[0]}, {tops[1]} of {2 ** (e + e2 + 2)} words of length {e + e2 + 2} fail); "
          f"(CF), P polynomial in h, P(0) = X^N1 Y(t^(e+1)), G_s = Y(t^(e+1)) at all {S2.N} stages; "
          f"eta == 0 at stages {zero_at}; FrontB fails at {fb}; unit columns in F_e': {uF}")
    return zero_at, fb


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    rnd = random.Random(seed)
    print(f"seed {seed}")
    pos = [
        ("rand1+rand2", rand_admissible(1, 0, rnd), rand_admissible(2, 0, rnd), 0, 0),
        ("rand2+rand1", rand_admissible(2, 1, rnd), rand_admissible(1, 0, rnd), 1, 0),
        ("rand1+rand3", rand_admissible(1, 0, rnd), rand_admissible(3, 1, rnd), 0, 1),
        ("rand2+rand3", rand_admissible(2, 1, rnd), rand_admissible(3, 1, rnd), 1, 1),
        ("rand2+RK4", rand_admissible(2, 1, rnd), rk4(), 1, 2),
        ("Euler2+rand3", euler_extrap(2), rand_admissible(3, 1, rnd), 2, 1),
        ("rand4+rand5", rand_admissible(4, 2, rnd), rand_admissible(5, 2, rnd), 2, 2),
        ("rand8+Euler2", rand_admissible(8, 3, rnd), euler_extrap(2), 3, 2),
        ("Euler3+Euler3", euler_extrap(3), euler_extrap(3), 3, 3),
    ]
    for label, S1, S2, e, e2 in pos:
        z, fb = run_case(label, S1, S2, e, e2, rnd)
        assert z == [] and fb == [], label
    print("Control 1: second system with e_1 in F_2 (FrontB fails at stage 1).")
    for k in range(2):
        z, fb = run_case(f"rand2+Funit#{k}", rand_admissible(2, 1, rnd), F_unit_system(), 1, 2, rnd)
        assert z == [1] and fb == [1]
    print("Control 2: coefficient rows B''_d chosen to vanish at a stage s (FrontB holds there), no null-row term.")
    S2 = rand_admissible(5, 2, rnd)  # 5 > 4 distinct columns at e' = 2: a null row exists
    nulls = S2.null_rows(2)
    s0 = next(s for s in range(S2.N) if any(z[s] != 0 for z in nulls))
    z, fb = run_case(f"rand2+rand5 vanish@{s0}", rand_admissible(2, 1, rnd), S2, 1, 2, rnd, null_term=False, vanish_at=s0)
    assert z == [s0] and fb == []
    z, fb = run_case(f"same, with the null-row term", rand_admissible(2, 1, rnd), S2, 1, 2, rnd, null_term=True,
                     vanish_at=s0)
    assert z == [] and fb == []
    print("ALL ASSERTIONS PASSED")


if __name__ == '__main__':
    main()
