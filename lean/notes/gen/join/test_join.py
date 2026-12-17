#!/usr/bin/env python3
"""Exact test of the algebraic ORDINARY (part joinbp, blueprint `lean/notes/gen/join_blueprint.md`, Section 2).

For two systems a1 (admissible at e) and a2 (admissible at e'), the join of CONSTRUCT Theorem 2 is built literally
(first system scaled by h1, reflection of the second scaled by h2, L'(x,s) = (L1 x, y(L^ phi(x) - phi(L1 x)) + L2 s),
Sylvester change of coordinates s -> s + W x), and

  (1) at random rational (h1, h2), exactly: the column map y satisfies (1) of CONSTRUCT; C becomes diagonal; A stays
      strictly lower triangular; A eta = C eta; b w(A,C) eta = <w^> for all |w| <= e+e'+1 (order e+e'+2);
  (2) symbolically in h1 and mu = 1/h2 (sympy): eta_s of the second part equals the closed form of the blueprint
        X^(e+1) eta_s = y_s(t^(e+1)) + sum_{d<=e} h1^(e+1-d) y_s((t-X) t^d) sum_v B_d[v] c_v^(e+1)/(X - h1 c_v),
      X = c2_s = 1 - h2 ct_s; P_s(h1) = X^(e+1) prod_v (X - h1 c_v) eta_s is a polynomial in h1 with
      P_s(0) = X^(N1) y_s(t^(e+1)); y_s(t^(e+1)) is a nonzero polynomial in mu (with the null-row choice of the
      blueprint); hence eta_s is not identically zero;
  (3) negative controls: (i) a second system with a unit column in F_{e'} (a random stage appended): eta_s is
      identically zero at that stage, for every choice; (ii) admissible coefficient rows B_d chosen to vanish at a stage
      s with e_s not in F_{e'} and no null-row term: eta_s is identically zero there, so the clause "by adding null
      rows" of ORDINARY is needed.

Usage: python3 test_join.py [seed]      (about 1 minute on one core)
"""
import random
import sys
from fractions import Fraction as Fr

import sympy as sp

from jlib import (Cols, all_rows_basis, ang, coeff_rows, euler_extrap, frontA, lin, mono, nodes, one_minus_t_pow,
                  padd, pipeline, pJ, pmul, pscale, pX, unit_columns_in_F, words_upto, wpoly)

h1s, mus = sp.symbols('h1 mu')


def null_rows_for_frontB(a2, e2, B2, rnd):
    """For every stage s a null row eps^(s) = r^(s) - sum_d nu^(s)(t^d) B2_d, r^(s) a row of order e2 nonzero at s
    (FrontB). Returns a list (None where FrontB fails at s)."""
    cols = Cols(a2)
    basis = all_rows_basis(cols, e2)
    N = len(a2)
    out = []
    for s in range(N):
        cand = [r for r in basis if r[s] != 0]
        if not cand:
            out.append(None)
            continue
        r = lin([Fr(rnd.randint(1, 5)) for _ in cand], cand, N)
        if r[s] == 0:
            r = cand[0]
        nuv = []
        for d in range(e2 + 1):
            v, p = cols.get(('C',) * d)
            nuv.append(sum((r[i] * v[i] for i in range(N)), Fr(0)))
        eps = [r[i] - sum((nuv[d] * B2[d][i] for d in range(e2 + 1)), Fr(0)) for i in range(N)]
        out.append(eps)
    return out


class Join:
    """The join with symbolic or numeric h1, mu (h2 = 1/mu). `num` selects Fractions (numeric) or sympy."""

    def __init__(self, a1, e, a2, e2, B1, B2, E):
        self.a1, self.e, self.a2, self.e2 = a1, e, a2, e2
        self.N1, self.N2 = len(a1), len(a2)
        self.c1 = nodes(a1)
        self.ct = nodes(a2)
        self.B1, self.B2, self.E = B1, B2, E  # E: list of (exponent k, null row) for the term sum mu^k eps

    def Bt(self, d, mu):
        """Coefficient row d of the scaled second system h2*a2: mu^d B2_d (+ the null-row term for d = 0)."""
        row = [mu ** d * x for x in self.B2[d]]
        if d == 0:
            for k, eps in self.E:
                row = [row[i] + mu ** k * eps[i] for i in range(self.N2)]
        return row

    def y(self, q, mu):
        """y(q)_sigma = sum_d <(1-t)^d q> Bt_d[N2-1-sigma] (Endpoint.ycol), sigma = 0..N2-1."""
        Bts = [self.Bt(d, mu) for d in range(self.e2 + 1)]
        coef = [ang(pmul(one_minus_t_pow(d), q)) for d in range(self.e2 + 1)]
        return [sum((coef[d] * Bts[d][self.N2 - 1 - s] for d in range(self.e2 + 1)), 0) for s in range(self.N2)]

    def phi(self, x, h1):
        """phi_{h1}(x) = sum_d h1^(-d) (B1_d x) t^d, a coefficient list."""
        return [h1 ** (-d) * sum((self.B1[d][v] * x[v] for v in range(self.N1)), 0) for d in range(self.e + 1)]

    def c2(self, mu):
        return [1 - self.ct[self.N2 - 1 - s] / mu for s in range(self.N2)]

    def ylin(self, poly, mu):
        """y applied to a polynomial with symbolic coefficients: sum_k poly_k y(t^k)."""
        out = [0] * self.N2
        for k, pk in enumerate(poly):
            if pk == 0:
                continue
            yk = self.y(mono(k), mu)
            out = [out[s] + pk * yk[s] for s in range(self.N2)]
        return out

    def eta_second(self, h1, mu):
        """eta_s = sum_v R_C[s,v] / (c2_s - h1 c_v), R_C[s,v] = y_s(t phi(e_v) - phi(C1 e_v))."""
        c2 = self.c2(mu)
        eta = [0] * self.N2
        for v in range(self.N1):
            ev = [0] * self.N1
            ev[v] = 1
            ph = self.phi(ev, h1)
            pol = [0] + ph  # t phi
            pol = [pol[k] - (h1 * self.c1[v] * ph[k] if k < len(ph) else 0) for k in range(len(pol))]
            yv = self.ylin(pol, mu)
            for s in range(self.N2):
                eta[s] += yv[s] / (c2[s] - h1 * self.c1[v])
        return eta

    # ---- the literal construction at numeric (h1, mu)
    def build(self, h1, mu):
        N1, N2, N = self.N1, self.N2, self.N1 + self.N2
        h2 = 1 / mu
        c2 = self.c2(mu)
        A1 = [[h1 * self.a1[i][j] for j in range(N1)] for i in range(N1)]
        c1 = [h1 * x for x in self.c1]
        A2 = [[h2 * self.a2[N2 - 1 - j][N2 - 1 - i] if j < i else Fr(0) for j in range(N2)] for i in range(N2)]
        Ap = [[Fr(0)] * N for _ in range(N)]
        Cp = [[Fr(0)] * N for _ in range(N)]
        for v in range(N1):
            ev = [Fr(0)] * N1
            ev[v] = Fr(1)
            ph = self.phi(ev, h1)
            A1ev = [A1[i][v] for i in range(N1)]
            # A column: (A1 e_v, y(J phi(e_v) - phi(A1 e_v)))
            yA = self.ylin(padd(pJ(ph), pscale(-1, self.phi(A1ev, h1))), mu)
            yC = self.ylin(padd(pX(ph), pscale(-c1[v], ph)), mu)
            for i in range(N1):
                Ap[i][v] = A1[i][v]
                Cp[i][v] = c1[v] if i == v else Fr(0)
            for s in range(N2):
                Ap[N1 + s][v] = yA[s]
                Cp[N1 + s][v] = yC[s]
        for s in range(N2):
            for s2 in range(N2):
                Ap[N1 + s][N1 + s2] = A2[s][s2]
            Cp[N1 + s][N1 + s] = c2[s]
        # Sylvester: C2 W - W C1 = R_C, W[s][v] = R_C[s][v] / (c2_s - c1_v)
        W = [[Cp[N1 + s][v] / (c2[s] - c1[v]) for v in range(N1)] for s in range(N2)]
        T = [[Fr(int(i == j)) for j in range(N)] for i in range(N)]
        Ti = [[Fr(int(i == j)) for j in range(N)] for i in range(N)]
        for s in range(N2):
            for v in range(N1):
                T[N1 + s][v] = W[s][v]
                Ti[N1 + s][v] = -W[s][v]
        mm = lambda X, Y: [[sum((X[i][k] * Y[k][j] for k in range(N)), Fr(0)) for j in range(N)] for i in range(N)]
        An = mm(mm(T, Ap), Ti)
        Cn = mm(mm(T, Cp), Ti)
        zp = [Fr(1)] * N1 + [Fr(0)] * N2
        eta = [sum((T[i][k] * zp[k] for k in range(N)), Fr(0)) for i in range(N)]
        # b'(x, s) = <phi(x)> + sum s
        bp = []
        for v in range(N1):
            ev = [Fr(0)] * N1
            ev[v] = Fr(1)
            bp.append(ang(self.phi(ev, h1)))
        bp += [Fr(1)] * N2
        bn = [sum((bp[k] * Ti[k][j] for k in range(N)), Fr(0)) for j in range(N)]
        return dict(Ap=Ap, Cp=Cp, An=An, Cn=Cn, eta=eta, bn=bn, c=c1 + c2, A2=A2, c2=c2, N=N)


def check_numeric(J, h1, mu, order):
    """Part (1). Returns the length of the first failing word length (for information)."""
    D = J.build(h1, mu)
    N, An, Cn, eta, bn = D['N'], D['An'], D['Cn'], D['eta'], D['bn']
    N1, N2 = J.N1, J.N2
    # (1) of CONSTRUCT for the reflected scaled second system: sum_s (u(A2,C2) y(q))_s = <u(J,t) q>
    for k in range(J.e + 2):
        yq = J.y(mono(k), mu)
        for u in words_upto(J.e2):
            v = list(yq)
            for Z in reversed(u):
                if Z == 'A':
                    v = [sum((D['A2'][i][j] * v[j] for j in range(N2)), Fr(0)) for i in range(N2)]
                else:
                    v = [D['c2'][i] * v[i] for i in range(N2)]
            assert sum(v, Fr(0)) == ang(wpoly(u, mono(k))), ("(1) fails", k, u)
    for i in range(N):
        for j in range(N):
            if i != j:
                assert Cn[i][j] == 0, "C not diagonal"
            if j >= i:
                assert An[i][j] == 0, "A not strictly lower"
        assert Cn[i][i] == D['c'][i]
    Aeta = [sum((An[i][k] * eta[k] for k in range(N)), Fr(0)) for i in range(N)]
    assert Aeta == [Cn[i][i] * eta[i] for i in range(N)], "A eta != C eta"
    cache = {(): eta}

    def col(w):
        if w not in cache:
            v = col(w[1:])
            cache[w] = ([sum((An[i][k] * v[k] for k in range(N)), Fr(0)) for i in range(N)] if w[0] == 'A'
                        else [Cn[i][i] * v[i] for i in range(N)])
        return cache[w]

    for w in words_upto(order - 1):
        lhs = sum((bn[i] * col(w)[i] for i in range(N)), Fr(0))
        assert lhs == ang(wpoly(w, [Fr(1)])), ("order condition fails", w)
    fails = sum(1 for w in words_upto(order) if len(w) == order and
                sum((bn[i] * col(w)[i] for i in range(N)), Fr(0)) != ang(wpoly(w, [Fr(1)])))
    return D, fails


def check_symbolic(J, s_expected_zero=()):
    """Part (2): closed form, polynomial P_s, value at h1 = 0, nonvanishing. Returns the list of s with eta_s = 0."""
    e = J.e
    eta = J.eta_second(h1s, mus)
    c2 = J.c2(mus)
    ytop = J.y(mono(e + 1), mus)
    zeros = []
    for s in range(J.N2):
        X = c2[s]
        closed = ytop[s]
        for d in range(e + 1):
            ytd = J.y(mono(d + 1), mus)[s] - X * J.y(mono(d), mus)[s]  # y_s((t - X) t^d)
            inner = sum((J.B1[d][v] * J.c1[v] ** (e + 1) / (X - h1s * J.c1[v]) for v in range(J.N1)), 0)
            closed += h1s ** (e + 1 - d) * ytd * inner
        diff = sp.cancel(sp.together(X ** (e + 1) * eta[s] - closed))
        assert diff == 0, ("closed form fails", s)
        Q = sp.prod([X - h1s * cv for cv in J.c1])
        P = sp.cancel(sp.together(X ** (e + 1) * Q * eta[s]))
        num, den = sp.fraction(P)
        assert not den.has(h1s), ("P_s not polynomial in h1", s)
        P0 = sp.cancel(P.subs(h1s, 0) - X ** J.N1 * ytop[s])
        assert P0 == 0, ("P_s(0) != X^N1 y_s(t^(e+1))", s)
        yz = sp.cancel(sp.together(ytop[s])) == 0
        ez = sp.cancel(sp.together(eta[s])) == 0
        assert yz == ez, ("eta_s = 0 iff y_s(t^(e+1)) = 0 fails", s)
        if ez:
            zeros.append(J.N2 - 1 - s)  # original stage index of the second system
    return sorted(zeros)


def run_case(name, a1, e, a2, e2, rnd, mode2='generic'):
    assert frontA(a1, e) and frontA(a2, e2)
    B1, _ = coeff_rows(a1, e, rnd)
    B2, null2 = coeff_rows(a2, e2, rnd)
    uF = unit_columns_in_F(a2, e2)
    E = []
    if mode2 == 'generic':  # blueprint choice: Bt_0 + sum_s mu^(e2+1+s) eps^(s)
        eps = null_rows_for_frontB(a2, e2, B2, rnd)
        E = [(e2 + 1 + s, ep) for s, ep in enumerate(eps) if ep is not None]
    elif mode2 == 'adversarial':  # make all B2_d vanish at a stage s0 not in F, using a null row; no null-row term
        s0 = next(s for s in range(len(a2)) if s not in uF and any(n[s] != 0 for n in null2))
        n0 = next(n for n in null2 if n[s0] != 0)
        B2 = [[B[i] - B[s0] / n0[s0] * n0[i] for i in range(len(a2))] for B in B2]
        assert all(B[s0] == 0 for B in B2)
        uF = sorted(set(uF) | {s0})
    J = Join(a1, e, a2, e2, B1, B2, E)
    order = e + e2 + 2
    for _ in range(2):
        h1 = Fr(rnd.randint(1, 30), rnd.randint(31, 90))
        mu = Fr(rnd.randint(2, 40), rnd.randint(1, 7))
        try:
            D, fails = check_numeric(J, h1, mu, order)
        except ZeroDivisionError:
            continue
        # compare the literal eta with the formula of eta_second at this point
        etaf = J.eta_second(h1, mu)
        assert D['eta'][J.N1:] == etaf, "eta formula differs from the literal construction"
    zeros = check_symbolic(J)
    print(f"{name}: N1={J.N1} (e={e}), N2={J.N2} (e'={e2}), order {order} holds exactly "
          f"({fails} of the {2 ** order} words of length {order} fail); "
          f"closed form and P_s(0) = X^N1 y_s(t^(e+1)) hold at all {J.N2} stages; "
          f"eta_s == 0 at original stages {zeros}; unit columns in F_e' (or forced zeros): {uF}")
    return zeros, uF


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    rnd = random.Random(seed)
    cases = [(1, 1), (1, 2), (2, 1), (2, 2), (2, 3), (3, 2), (3, 3), (4, 2)]
    print("Positive cases: first system = pipeline with free stages at triangular fronts (gL_pipeline_tri),")
    print("second = pipeline with a free stage at every front (gL_linear_system), blueprint choice of null rows.")
    for e, e2 in cases:
        a1 = pipeline(e, 'tri', rnd)
        a2 = pipeline(e2, 'all', rnd)
        zeros, uF = run_case(f"pipe e={e}, e'={e2}", a1, e, a2, e2, rnd)
        assert zeros == [] and uF == []
    for e, e2 in ((2, 2), (3, 3)):
        zeros, uF = run_case(f"Euler e={e}, e'={e2}", euler_extrap(e), e, euler_extrap(e2), e2, rnd)
        assert zeros == [] and uF == []
    print("Negative control (i): second system with one random stage appended. The new unit column lies in F_e'")
    print("when the old columns w(A,C)1, |w| <= e', are dependent (more distinct words, 2^e', than stages).")
    for e, name2, base2, e2 in ((1, 'Euler', euler_extrap(3), 3), (2, 'Euler', euler_extrap(3), 3),
                                (1, 'pipe-none', pipeline(4, 'none', rnd), 4)):
        a1 = pipeline(e, 'tri', rnd)
        N = len(base2)
        newrow = [Fr(rnd.randint(-9, 9), rnd.randint(1, 5)) for _ in range(N)]
        a2 = [row + [Fr(0)] for row in base2] + [newrow + [Fr(0)]]
        zeros, uF = run_case(f"{name2}+1 e={e}, e'={e2}", a1, e, a2, e2, rnd)
        assert N in uF and zeros == uF
    print("Negative control (ii): admissible B_d all zero at a stage s not in F, without the null-row term.")
    for e, e2 in ((2, 2), (2, 3)):
        a1 = pipeline(e, 'tri', rnd)
        a2 = pipeline(e2, 'all', rnd)
        zeros, uF = run_case(f"adversarial e={e}, e'={e2}", a1, e, a2, e2, rnd, mode2='adversarial')
        assert zeros == uF and len(zeros) >= 1
    print("ALL ASSERTIONS PASSED")


if __name__ == '__main__':
    main()
