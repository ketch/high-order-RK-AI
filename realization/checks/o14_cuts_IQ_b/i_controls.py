"""Controls for the cut I.

(A) [X] Planted points over Q: choose rational nodes (G, c, Y, X), solve the five linear equations Sigma for S
    (a 2-dimensional solution space), take a random member: I(S) must vanish (I = Res(F,B)/(Res(D,E)^3 J4^15),
    with Res(D,E) J4 != 0 at the point).  Negative control: change one moment by 1; I must be nonzero.
(B) [M] A genuine one-end point of ordinary II-beta F2 modulo a prime: opening chart 3 of
    o14_a2_endcharts_b/a2lib.py (k = Y/c, x = X/c, normalized units c = 1), lambda from the F2 flag, the tail
    det[Q(f), J^2 q] = 0, G from (t-G) h in <f, tf, Jf>, S = the signed normal of Q(f) (stage-eleven functional).
    Checks: H_j = S_{j+1} - G S_j is proportional to the chart's stage-nine moments N_j; Sigma holds; the three
    forms vanish at (G, c=1); Res(F,B) = 0 mod p, and I = 0 mod p when Res(D,E) J4 != 0 mod p.
usage: python3 i_controls.py planted | python3 i_controls.py end P K
"""
import random
import sys
import os
from fractions import Fraction
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from lib import t, Ssym, G, c, Y, X, Jt, Sfun, Hfun, resultants_at, circuit_at, peval

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'o14_a2_endcharts_b'))


def sigma_forms(Gv, cv, Yv, Xv):
    e_poly = sp.expand((t - cv) * (t - Yv) * (t - Xv))
    h = sp.expand(t * (t - sp.Rational(cv) / 2) * e_poly)
    return ([Hfun(t ** (1 + i) * e_poly, Ssym, Gv) for i in range(3)]
            + [Sfun(Jt(Jt(h)), Ssym), Hfun(Jt(h), Ssym, Gv)])


def planted():
    rnd = random.Random(31)
    for trial in range(4):
        Gv, cv, Yv, Xv = [sp.Rational(rnd.randint(-20, 20), rnd.randint(1, 5)) for _ in range(4)]
        forms = sigma_forms(Gv, cv, Yv, Xv)
        M = sp.Matrix(5, 7, lambda i, j: sp.expand(forms[i]).coeff(Ssym[j]))
        ns = M.nullspace()
        assert len(ns) == 2
        coef = [rnd.randint(1, 9), rnd.randint(-9, 9)]
        Sv = [Fraction(str(coef[0] * ns[0][j] + coef[1] * ns[1][j])) for j in range(7)]
        R, Rde, j4 = resultants_at(Sv)
        C = circuit_at(Sv)
        D, E, U, V = (peval(C[k], Fraction(str(Gv))) for k in 'DEUV')
        Pc = sum(peval(C['p'][k], Fraction(str(Gv))) * Fraction(str(cv)) ** k for k in range(4))
        cf = Fraction(str(cv))
        print('planted %d: (G, c, Y, X) = (%s, %s, %s, %s); three forms at (G, c): P_G(c) = %s, D - cE = %s, '
              'U - cV = %s; Res(D,E) != 0: %s, J4 != 0: %s; Res(F,B) = %s, so I = 0 [X]'
              % (trial, Gv, cv, Yv, Xv, Pc, D - cf * E, U - cf * V, Rde != 0, j4 != 0, R))
        assert R == 0 and Rde != 0 and j4 != 0
        for j in (0, 6):
            Sb = list(Sv)
            Sb[j] += 1
            Rb, Rdeb, j4b = resultants_at(Sb)
            print('    negative: S_%d + 1: Res(F,B) != 0: %s, Res(D,E) J4 != 0: %s, hence I != 0: %s'
                  % (j + 1, Rb != 0, Rdeb * j4b != 0, Rb != 0 and Rdeb * j4b != 0))


def end(p, k0):
    import a2lib
    Fp = lambda v: int(Fraction(str(v)).numerator * pow(Fraction(str(v)).denominator, -1, p)) % p
    a, b = a2lib.a, a2lib.b
    rows, hl, ql, g = a2lib.chart(3)
    hl = [sp.Poly(sp.expand(z.subs(a, k0)), b) for z in hl]
    ql = [sp.Poly(sp.expand(sp.cancel(z).subs(a, k0)), b) for z in ql]
    assert all(z.is_polynomial(b) for z in (sp.cancel(w.as_expr()) for w in ql))
    Fm = sp.GF(p)

    def ev(polys, xv):
        return [Fp(z.eval(xv)) for z in polys]

    def J(v):           # list t^1..t^n -> t^1..t^(n+1)
        return [0] + [v[i] * pow(i + 2, -1, p) % p for i in range(len(v))]

    def tm(v):
        return [0] + list(v)

    def padn(v, n):
        return list(v) + [0] * (n - len(v))

    def mat(cols, n):
        return sp.Matrix([padn(cl, n) for cl in cols]).T

    def rank(M):
        return DomainMatrix.from_list_sympy(M.rows, M.cols, M.tolist()).convert_to(Fm).rank()

    def nullspace_left(cols, n):   # normals: vectors y with y . col = 0 for all cols
        Mt = sp.Matrix([padn(cl, n) for cl in cols])
        dm = DomainMatrix.from_list_sympy(Mt.rows, Mt.cols, Mt.tolist()).convert_to(Fm)
        ns = dm.nullspace().to_Matrix()
        return [[int(z) % p for z in ns.row(i)] for i in range(ns.rows)]

    dot = lambda u, v: sum(x * y for x, y in zip(u, v)) % p
    found = []
    for x0 in range(2, p):
        h, q = ev(hl, x0), ev(ql, x0)
        if not any(q):
            continue
        base = [h, q, tm(h), tm(q)]
        nrm = nullspace_left(base, 6)
        if len(nrm) != 2:
            continue
        Jh, Jq = J(h), J(q)
        # lambda with n.(Jh + lambda Jq) = 0 for both normals
        lamv = None
        for n_ in nrm:
            A_, B_ = dot(n_, Jh), dot(n_, Jq)
            if B_:
                lamv = (-A_ * pow(B_, -1, p)) % p
                break
        if lamv is None:
            continue
        if any(dot(n_, [(u + lamv * v) % p for u, v in zip(Jh, Jq)]) for n_ in nrm):
            continue
        f = [(u + lamv * v) % p for u, v in zip(h, q)]
        if f[0] == 0 or f[4] == 0:
            continue
        Jf = J(f)
        Qf = [f, tm(f), tm(tm(f)), Jf, tm(Jf), J(Jf)]
        if rank(mat(Qf + [J(J(q))], 7)) == 7:
            continue                      # tail fails
        if rank(mat(Qf, 7)) < 6:
            continue
        found.append((x0, lamv, f, h, q, Qf))
    print('[M] p = %d, k = %d: x values on the F2 flag with the tail, f_1 f_5 != 0 and rank six:'
          % (p, k0), [z[0] for z in found])
    for x0, lamv, f, h, q, Qf in found:
        # stage-eleven functional: S kills the six columns of Q(f) (rows t^1..t^7)
        nS = nullspace_left(Qf, 7)
        assert len(nS) == 1
        Sv = nS[0]
        # G from (t - G) h in <f, t f, J f>
        nf = nullspace_left([f, tm(f), J(f)], 6)
        th, hh = padn(tm(h), 6), padn(h, 6)
        Gv = None
        for n_ in nf:
            if dot(n_, hh):
                Gv = dot(n_, th) * pow(dot(n_, hh), -1, p) % p
                break
        ok_G = Gv is not None and all((dot(n_, th) - Gv * dot(n_, hh)) % p == 0 for n_ in nf)
        Hs = [(Sv[j + 1] - Gv * Sv[j]) % p for j in range(6)]
        # chart stage-nine moments N_j (a2lib chart_data, II-beta, exc None): u A_j + v P_j, (u,v) = (p, -e)
        F7 = {j: (k0 ** j - k0 ** 3 * (6 * k0 ** 2 - 15 * k0 + 10)) % p for j in range(1, 7)}
        Am, Pm = {1: 1}, {1: 0}
        for j in range(1, 7):
            Am[j + 1] = x0 * Am[j] % p
            Pm[j + 1] = (x0 * Pm[j] + F7[j]) % p
        q4 = sp.expand(t * (t - 1) * (t - sp.Rational(1, 2)) * (t - k0))
        J2q = sp.Poly(Jt(Jt(q4)), t)
        em = sum(Fp(J2q.coeff_monomial(t ** j)) * Am[j] for j in range(1, 8)) % p
        pm = sum(Fp(J2q.coeff_monomial(t ** j)) * Pm[j] for j in range(1, 8)) % p
        N = [(pm * Am[j] - em * Pm[j]) % p for j in range(1, 7)]
        prop = sp.Matrix([Hs, N]).applyfunc(lambda z: z % p)
        prop_ok = rank(prop) <= 1
        forms = sigma_forms(sp.Integer(Gv), sp.Integer(1), sp.Integer(k0), sp.Integer(x0))
        sig = [Fp(sp.expand(fm).subs(dict(zip(Ssym, Sv)))) for fm in forms]
        Svf = [Fraction(z) for z in Sv]
        C = circuit_at(Svf)
        D, E, U, V = (int(peval(C[k_], Fraction(Gv)) % p) if False else Fp(peval(C[k_], Fraction(Gv))) for k_ in 'DEUV')
        Pc = Fp(sum(peval(C['p'][i], Fraction(Gv)) for i in range(4)))
        R, Rde, j4 = resultants_at(Svf)
        R, Rde, j4 = Fp(R), Fp(Rde), Fp(j4)
        cq = Fp(sum(z * Gv ** i for i, z in enumerate(f)) * pow(Gv, -1, p)) if Gv else None
        print('  x = %d, lambda = %d, G = %d (unique: %s); F4(G) = f(G)/G = %s (0 would mean common quartic);'
              % (x0, lamv, Gv, ok_G, cq))
        print('    H proportional to the chart stage-nine moments N: %s; Sigma values %s;'
              ' P_G(c), D - cE, U - cV at (G, 1): %s %s %s' % (prop_ok, sig, Pc, (D - E) % p, (U - V) % p))
        print('    mod p: Res(F,B) = %d, Res(D,E) = %d, J4 = %d  => I = 0 mod p: %s'
              % (R, Rde, j4, R == 0 and Rde * j4 != 0))
        Sb = list(Sv)
        Sb[0] = (Sb[0] + 1) % p
        Rb, Rdeb, j4b = (Fp(z) for z in resultants_at([Fraction(z) for z in Sb]))
        print('    negative (S_1 + 1): Res(F,B) = %d, Res(D,E) J4 = %d => I != 0 mod p: %s'
              % (Rb, Rdeb * j4b % p, Rb != 0 and Rdeb * j4b % p != 0))


def quartic_end(p, k0):
    """[M] genuine common-quartic one-end points of ordinary II-beta F2 modulo p (normalized units c = 1):
    x with q* = t(t-1)(t-k)(t-x) in V = <h, q> (chart 3 of a2lib), then z with f = (t-z) q* satisfying the F2 flag
    (rank [h, q, th, tq, Jf] <= 4), the tail det[Q(f), J^2 q] = 0, f_1 f_5 != 0 and rank six; G = z.
    Checks: Q = det M = 0 (round3.md, a_i = f_(i+1), m_i = S_(i+3)/((i+2)(i+3))), S(J^2 q*) = 0, and the I chain."""
    import a2lib
    Fm = sp.GF(p)
    Fp = lambda v: int(Fraction(str(v)).numerator * pow(Fraction(str(v)).denominator, -1, p)) % p
    a, b = a2lib.a, a2lib.b
    rows, hl, ql, g = a2lib.chart(3)
    hl = [sp.Poly(sp.expand(z.subs(a, k0)), b) for z in hl]
    ql = [sp.Poly(sp.expand(sp.cancel(z).subs(a, k0)), b) for z in ql]
    J = lambda v: [0] + [v[i] * pow(i + 2, -1, p) % p for i in range(len(v))]
    tm = lambda v: [0] + list(v)
    padn = lambda v, n: list(v) + [0] * (n - len(v))
    def dm(cols, n):
        Mt = sp.Matrix([padn(cl, n) for cl in cols]).T
        return DomainMatrix.from_list_sympy(Mt.rows, Mt.cols, Mt.tolist()).convert_to(Fm)
    def normals(cols, n):
        Mt = sp.Matrix([padn(cl, n) for cl in cols])
        ns = DomainMatrix.from_list_sympy(Mt.rows, Mt.cols, Mt.tolist()).convert_to(Fm).nullspace().to_Matrix()
        return [[int(z) % p for z in ns.row(i)] for i in range(ns.rows)]
    def detM(av, Sv):
        mv = [Sv[i + 2] * pow((i + 2) * (i + 3), -1, p) % p for i in range(5)]
        a4 = av[4]
        bb = -sum(av[i] * mv[i + 1] for i in range(4)) % p
        dd = (-a4 * sum(av[i] * mv[i + 2] for i in range(3)) - av[3] * bb) % p
        Mq = sp.Matrix([[mv[0], mv[1], mv[2], a4 * mv[3]], [mv[1], mv[2], mv[3], a4 * mv[4]],
                        [mv[2], mv[3], mv[4], bb], [a4 * mv[3], a4 * mv[4], bb, dd]])
        return int(Mq.det()) % p
    hits = 0
    for x0 in range(2, p):
        if x0 in (k0 % p, 1):
            continue
        h, q = [Fp(z.eval(x0)) for z in hl], [Fp(z.eval(x0)) for z in ql]
        qs = sp.Poly(sp.expand(t * (t - 1) * (t - k0) * (t - x0)), t)
        qs = [int(qs.coeff_monomial(t ** i)) % p for i in range(1, 5)]
        if dm([h, q, qs], 5).rank() != 2 or dm([h, q], 5).rank() != 2:
            continue
        for z in range(1, p):
            f = [(-z * qs[0]) % p] + [(qs[i - 1] - z * (qs[i] if i < 4 else 0)) % p for i in range(1, 5)]
            if f[0] == 0 or f[4] == 0:
                continue
            Jf = J(f)
            if dm([h, q, tm(h), tm(q), Jf], 6).rank() > 4:
                continue
            Qf = [f, tm(f), tm(tm(f)), Jf, tm(Jf), J(Jf)]
            if dm(Qf + [J(J(q))], 7).rank() == 7 or dm(Qf, 7).rank() < 6:
                continue
            Sv = normals(Qf, 7)[0]
            Lv = sum(Sv[j + 2] * pow((j + 2) * (j + 3), -1, p) * qs[j] for j in range(4)) % p   # S(J^2 q*)
            Qv = detM(f, Sv)
            Sb = list(Sv); Sb[3] = (Sb[3] + 1) % p
            print('[M] p=%d k=%d x=%d z=G=%d: q* in V; S(J^2 q*) = %d; S(J^2 f) = %d; Q = det M = %d; '
                  'negative (S_4 + 1): Q = %d'
                  % (p, k0, x0, z, Lv, sum(Sv[j + 2] * pow((j + 2) * (j + 3), -1, p) * f[j] for j in range(5)) % p,
                     Qv, detM(f, Sb)))
            forms = sigma_forms(sp.Integer(z), sp.Integer(1), sp.Integer(k0), sp.Integer(x0))
            sig = [Fp(sp.expand(fm).subs(dict(zip(Ssym, Sv)))) for fm in forms]
            R, Rde, j4 = (Fp(v) for v in resultants_at([Fraction(v) for v in Sv]))
            print('    I chain on this end: Sigma values %s; Res(F,B) = %d, Res(D,E) = %d, J4 = %d mod p' % (sig, R, Rde, j4))
            hits += 1
    print('common-quartic points found:', hits)


if __name__ == '__main__':
    if sys.argv[1] == 'planted':
        planted()
    elif sys.argv[1] == 'quartic':
        quartic_end(int(sys.argv[2]), int(sys.argv[3]))
    else:
        end(int(sys.argv[2]), int(sys.argv[3]))
