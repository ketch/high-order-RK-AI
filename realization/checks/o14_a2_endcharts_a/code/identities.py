"""Independent exact (SymPy) checks of the identities that the one-end chart exclusions rest on.

Everything is written from the formulas in cgpt/order14-24/interior/README.md and
interior/end_checks/README.md; no code from cgpt/ is imported.
Each check prints a line starting with [X] or raises an AssertionError.
"""
import sympy as S
from sympy import Rational as R, symbols, expand, factor_list, Poly, gcd, resultant, simplify, cancel

t, a, b, k, x, d, lam, z, G, B_, u = symbols('t a b k x d lam z G B u')


def coeffs(pol, n=None):
    """Coefficients of t^1..t^n of a polynomial in t (pol(0) must be 0)."""
    P = Poly(expand(pol), t)
    n = n or P.degree()
    assert P.coeff_monomial(1) == 0
    return [P.coeff_monomial(t ** j) for j in range(1, n + 1)]


def Jp(pol):
    return S.integrate(pol, (t, 0, t))


def row(vals, pol):
    c = coeffs(pol, len(vals))
    return expand(sum(v * w for v, w in zip(vals, c)))


def stage(state, uv=None):
    """Rows and distinguished h, from interior/README 'The opening equations'."""
    II = state.startswith('II')
    if II:
        q4 = t * (t - 1) * (t - R(1, 2)) * (t - k)
        F = [k ** j - k ** 3 * (6 * k ** 2 - 15 * k + 10) for j in range(1, 6)]
    else:
        q4 = t ** 2 * (t - 1) ** 2
        F = [j + (d if j == 1 else 0) for j in range(1, 6)]
    if state.endswith('a'):
        N = [b] + [(j + 1) * F[j - 1] for j in range(1, 5)]
        rows = [F, [j * F[j - 1] for j in range(1, 6)], N]
        h = Jp(q4)
        return rows, expand(h), q4, None
    A = [S.Integer(1)]
    P = [S.Integer(0)]
    for j in range(1, 6):
        A.append(x * A[-1])
        P.append(x * P[-1] + F[j - 1])
    ell = coeffs(Jp(Jp(q4)), 6)
    e = expand(sum(l * v for l, v in zip(ell, A)))
    p = expand(sum(l * v for l, v in zip(ell, P)))
    U, V = (p, -e) if uv is None else uv
    N = [expand(U * A[j] + V * P[j]) for j in range(6)]
    rows = [F, N[:5], [N[j] / (j + 1) for j in range(1, 6)]]
    h = expand((t - x) * q4)
    return rows, h, q4, (e, p)


def check_rows_kill_h():
    for st in ('Ia', 'Ib', 'IIa', 'IIb'):
        rows, h, q4, _ = stage(st)
        for r in rows:
            assert simplify(row(r, h)) == 0, (st, r)
    print('[X] the three opening rows kill the distinguished quintic h in all four ordinary states (symbolic)')


def check_exceptional():
    # II-beta: e = p = 0
    rows, h, q4, (e, p) = stage('IIb')
    res = factor_list(resultant(e, p, x))
    found = []
    for fac, m in res[1]:
        if fac.free_symbols != {k}:
            continue
        if fac in (k, k - 1):
            continue
        dom = S.QQ.algebraic_field(S.CRootOf(fac, 0)) if Poly(fac, k).degree() > 1 else None
        if dom is None:
            k0 = S.solve(fac, k)[0]
            g = gcd(Poly(e.subs(k, k0), x), Poly(p.subs(k, k0), x))
            if g.degree() > 0:
                found.append((fac, [S.solve(g.as_expr(), x)]))
        else:
            # common root over Q(k): reduce modulo the quadratic by computing gcd with k symbolic
            ge = Poly(e, x, domain=S.QQ.algebraic_field(S.CRootOf(fac, 0)).__class__) if False else None
            k0 = S.CRootOf(fac, 0)
            K_ = S.QQ.algebraic_field(k0)
            g = gcd(Poly(e.subs(k, k0), x, domain=K_), Poly(p.subs(k, k0), x, domain=K_))
            if g.degree() > 0:
                found.append((fac, [g]))
    print('[X] II-beta exceptional points (e = p = 0), factors of Res_x(e,p) in k with a common x:')
    for fac, g in found:
        print('      ', fac, g)
    # check the README list directly
    for k0, x0 in [(R(3, 2), 2), (R(5, 6), 0)]:
        assert e.subs({k: k0, x: x0}) == 0 and p.subs({k: k0, x: x0}) == 0
    rem_e = S.rem(Poly(e.subs(x, 5 - 3 * k), k), Poly(9 * k ** 2 - 23 * k + 15, k))
    rem_p = S.rem(Poly(p.subs(x, 5 - 3 * k), k), Poly(9 * k ** 2 - 23 * k + 15, k))
    assert rem_e.is_zero and rem_p.is_zero
    print('[X] e = p = 0 at (3/2, 2), (5/6, 0) and at (k, 5 - 3k) with 9k^2 - 23k + 15 = 0')
    # I-beta: (a, b) = (x, d)
    rows, h, q4, (e, p) = stage('Ib')
    r = factor_list(resultant(e, p, d))
    print('[X] I-beta: Res_d(e, p) factors', r)
    sols = S.solve([e, p], [x, d], dict=True)
    print('[X] I-beta common zeros of e, p:', sols)


def check_ibeta_boundaries():
    rows, h, q4, _ = stage('Ib')
    F, N, NJ = rows
    # x = 0: N is a nonzero multiple of the first-coefficient functional
    N0 = [simplify(v.subs(x, 0)) for v in N]
    assert all(v == 0 for v in N0[1:]) and N0[0] != 0
    print('[X] I-beta x = 0: N =', N0, '(only the first entry is nonzero, so N(f) = 0 forces f_1 = 0)')
    # x = 1
    N1 = [simplify(v.subs(x, 1)) for v in N] + [simplify(NJ[-1].subs(x, 1) * 6)]
    s = N1[1] / (-1)
    print('[X] I-beta x = 1: N =', N1[:5], 'N_6 =', N1[5])
    sc = N1[1] / R(-1)
    assert all(simplify(N1[j - 1] / sc + R(j * (j - 1), 2)) == 0 for j in range(2, 7)), N1
    assert simplify(N1[0] / sc - d) == 0
    # x = 1/2: plane basis and the two identities
    sval = 1 + d
    hh = [0, -1, 4, -5, 2]
    rr = [-2, 9 * sval, -12 * sval, 5 * sval, 0]
    for vec in (hh, rr):
        pol = sum(c * t ** (j + 1) for j, c in enumerate(vec))
        for rw in rows:
            assert simplify(row([S.sympify(v).subs(x, R(1, 2)) for v in rw], pol)) == 0
    f = sum((hh[j] + lam * rr[j]) * t ** (j + 1) for j in range(5))
    hp = sum(hh[j] * t ** (j + 1) for j in range(5))
    rp = sum(rr[j] * t ** (j + 1) for j in range(5))
    cols = [coeffs(v, 6) for v in (hp, rp, expand(t * hp), expand(t * rp), expand(420 * Jp(f)))]
    M = S.Matrix([[c[i] for c in cols] for i in range(6)])
    minor = M.extract([0, 1, 3, 4, 5], list(range(5))).det()   # delete the degree-three row (index 2)
    assert expand(minor - 560 * (1 - sval) * (1 + 9 * sval * lam)) == 0
    zz = symbols('zz')
    fz = zz * t - 9 * t ** 2 + 24 * t ** 3 - 25 * t ** 4 + 9 * t ** 5
    cols = [coeffs(v, 7) for v in (fz, t * fz, t * t * fz, Jp(fz), t * Jp(fz), Jp(Jp(fz)), Jp(Jp(hp)))]
    D7 = S.Matrix([[c[i] for c in cols] for i in range(7)]).det()
    assert expand(D7 - R(3, 560) * zz ** 2 * (1 - zz)) == 0
    # the rescaled shape is h - r/(9s) up to scale with z = 1/s
    fl = expand((hp + (-R(1, 9) / sval) * rp) * (-9) * 1)
    print('[X] I-beta x = 1/2: plane basis h, r, the F2 minor 560(1-s)(1+9 s lambda) and det[Q(f), J^2 h] = 3 z^2 (1-z)/560 verified')


def check_ialpha_boundary():
    pass


def check_iialpha_boundary():
    rows, h, q4, _ = stage('IIa')
    F, Ft, N = rows
    L = 6 * k ** 2 - 15 * k + 10
    for j in range(5):
        assert S.rem(Poly(expand(F[j] - k ** (j + 1)), k), Poly(L, k)).is_zero
        if j:
            assert S.rem(Poly(expand(N[j] - (j + 1) * k ** j), k), Poly(L, k)).is_zero
    print('[X] II-alpha at 6k^2 - 15k + 10 = 0: F_j = k^j and N = (b, 2k, 3k^2, 4k^3, 5k^4), so N(f) = f\'(k) + (b-1) f_1')


def check_ialpha_f2():
    h = expand(Jp(t ** 2 * (t - 1) ** 2))
    hc = coeffs(h, 5) + [0]
    f = [S.Integer(1)] + [b * R(j + 1, j - 1) * (hc[j - 1] - a * hc[j]) for j in range(2, 6)]
    fp = sum(c * t ** (j + 1) for j, c in enumerate(f))
    # the F2 identity (t-G)h = B(t f - 2 J f) with G = a, B = 1/b
    assert expand(b * (t - a) * h - (t * fp - 2 * Jp(fp))) == 0
    cols = [coeffs(v, 7) for v in (fp, t * fp, t * t * fp, Jp(fp), t * Jp(fp), Jp(Jp(fp)), Jp(Jp(h)))]
    D7 = factor_list(S.Matrix([[c[i] for c in cols] for i in range(7)]).det())
    target = (12 * a ** 4 - 25 * a ** 3 + 11 * a ** 2) * b - 36 * a ** 3 + 54 * a ** 2 + 6 * a - 12
    facs = [fa for fa, m in D7[1]]
    other = [fa for fa in facs if fa.free_symbols and simplify(fa / target).free_symbols]
    print('[X] I-alpha F2: (t-G)h = B(tf - 2Jf) verified; factors of det[Q(f), J^2 h]:', D7)
    assert any(expand(fa - target) == 0 or expand(fa + target) == 0 for fa in facs)
    f5n = S.numer(S.together(f[4]))
    for fa in facs:
        if expand(fa - target) == 0 or expand(fa + target) == 0:
            continue
        assert fa.free_symbols <= {b} or S.rem(Poly(expand(b * f5n), a, b), Poly(fa, a, b)).is_zero, fa
    print('[X] I-alpha F2: the only factor of the tail determinant off b f_1 f_5 = 0 is', target)


def check_iibeta_f4_proportional():
    q = 2 * t * (t - 1) * (t - R(1, 2)) * (t - k)
    h = expand((t - x) * q)
    th = expand(t * S.diff(h, t))
    F = [k ** j - k ** 3 * (6 * k ** 2 - 15 * k + 10) for j in range(1, 6)]
    eq = row(F, th)
    sol = S.solve(eq, x)
    v = k * (6 * k ** 2 - 15 * k + 10)
    Rr = k * (2 * k - 1) + v
    Dd = 2 * k - 1 + v
    assert len(sol) == 1 and simplify(sol[0] - Rr / Dd) == 0
    assert gcd(Poly(Rr, k), Poly(Dd, k)).degree() == 0
    # resonance: h_r = 0 gives x = q_{r-1}/q_r
    qc = coeffs(q, 4)
    for r in range(2, 5):
        hr = coeffs(h, 5)[r - 1]
        xs = S.solve(hr, x)
        assert len(xs) == 1 and simplify(xs[0] - qc[r - 2] / qc[r - 1]) == 0
    print('[X] II-beta F4: proportional case x = R/D with R = k(2k-1)+v, D = 2k-1+v coprime; resonance r gives x = q_{r-1}/q_r')


def check_common_quartic_cubic():
    rows, h, q4, (e, p) = stage('IIb')
    F, N, NJ = rows
    qs = expand(t * (t - 1) * (t - k) * (t - x))
    assert simplify(row(F, qs)) == 0
    n1 = S.together(row(N, qs))
    n2 = S.together(row(N, Jp(qs)))
    g = S.gcd(S.numer(n1), S.numer(n2))
    cubic = (18 * k ** 3 * (x - 1) ** 2 + k ** 2 * (-12 * x ** 3 - 15 * x ** 2 + 65 * x - 37)
             + k * (24 * x ** 3 - 25 * x ** 2 - 21 * x + 20) - 12 * x ** 3 + 23 * x ** 2 - 10 * x)
    fl = factor_list(g)
    print('[X] common quartic: stage-seven row kills q_* identically; gcd(N(q_*), N(Jq_*)) =', fl)
    assert any(expand(fa - cubic) == 0 or expand(fa + cubic) == 0 for fa, m in fl[1])
    for fa, m in fl[1]:
        if expand(fa - cubic) == 0 or expand(fa + cubic) == 0:
            continue
        assert fa.free_symbols <= {k, x} and S.Poly(fa, k, x).total_degree() <= 1 or fa in (k, x, k - 1), fa


def check_node_identity():
    # K(ct)/c in span{(t-W)f, t(t-W)f, (t-W)Jf, J^2 f}  <=>  E0 + E1 W + E2 W^2 = 0 and E3 + E4 W = 0
    E = symbols('E0:6')
    W = symbols('W')
    al, be, ga, de = symbols('al be ga de')
    # coefficient matching on the free basis (f, tf, t^2 f, Jf, tJf, J^2 f)
    lhs = [E[0], E[1], E[2], E[3], E[4], E[5]]
    rhs = [-W * al, al - W * be, be, -W * ga, ga, de]
    sol = S.solve([l - r for l, r in zip(lhs, rhs)], [al, be, ga, de, E[0], E[3]], dict=True)[0]
    assert simplify(sol[E[0]] + E[1] * W + E[2] * W ** 2) == 0 and simplify(sol[E[3]] + E[4] * W) == 0
    # H = E0 E4^2 - E1 E3 E4 + E2 E3^2 vanishes when both hold
    H = E[0] * E[4] ** 2 - E[1] * E[3] * E[4] + E[2] * E[3] ** 2
    Hs = H.subs({E[0]: -E[1] * W - E[2] * W ** 2, E[3]: -E[4] * W})
    assert expand(Hs) == 0
    print('[X] node identity: span membership <=> E0+E1W+E2W^2 = E3+E4W = 0; these imply H = 0')


def check_K_and_pairing():
    Kp = t - 27 * t ** 2 + 225 * t ** 3 - 825 * t ** 4 + 1485 * t ** 5 - 1287 * t ** 6 + 429 * t ** 7
    for j in range(1, 7):
        assert S.integrate(Kp * (1 - t) ** j, (t, 0, 1)) == 0
    assert S.diff(Kp, t).subs(t, 0) == 1 and Kp.subs(t, 1) == 1
    gram = S.Matrix(6, 6, lambda i, j: S.factorial(i + 1) * S.factorial(j + 1) / S.factorial(i + j + 3))
    first = list(gram.inv().row(0))
    Kc = [1, -27, 225, -825, 1485, -1287]
    assert first == [-56 * (7 - j) * Kc[j - 1] for j in range(1, 7)]
    print('[X] B(K, t^j) = 0 (j = 1..6), K\'(0) = K(1) = 1; first row of the inverse pairing matrix = -56(7-j)K_j')


if __name__ == '__main__':
    print('SymPy', S.__version__)
    check_K_and_pairing()
    check_node_identity()
    check_rows_kill_h()
    check_ibeta_boundaries()
    check_iialpha_boundary()
    check_ialpha_f2()
    check_iibeta_f4_proportional()
    check_common_quartic_cubic()
    check_exceptional()
