"""Scale equations of the sources I-alpha, I-beta, II-alpha, derived from the definitions (check B).

Definitions (bb/README.md "Moments of the scalar identity", "I-alpha", "I-beta and II-alpha";
parent README Section 3 for the opening five-tuples):
  physical moments m_j = c^j n_j (1 <= j <= 6), theta = n_0 = m_0;
  physical nodes 1 - y = c D, 1 - z = c T (normalized double and simple node);
  u = D_z f + s f, scalar condition (D_y + 1) u = beta f.
The six moment rows j = 1..6 of the scalar condition are derived here symbolically (rows_check).
theta, Jf(1), kappa f_1 are the linear forms of moments.py.

Scale equations:
  P = theta - sum_j A_j c^j n_j              (degree 6 in c)
  Q = row j = 1 of the scalar condition / c  (degree 7 in c)
after substituting the solved unknowns and clearing denominators; we then take the primitive
part with respect to c (content in Q[a, b] removed).
"""
import sympy as sp
from moments import moment_forms, KAPPA

D, T, c, s, beta, a = sp.symbols('D T c s beta a')
n = sp.symbols('n0:7')  # n0 = theta
A, G, F = moment_forms()  # theta, Jf(1), kappa*f_1 coefficient rows over m_1..m_6


def row(j, nn):
    """Normalized recurrence row j (2 <= j <= 6), nn[0] = theta."""
    return (j * (j - 1) * D * T * nn[j - 2] + j * (D * s - (j + 1) * (D + T)) * nn[j - 1]
            + ((j + 1) * (j + 2 - s) - beta) * nn[j])


def row1(nn):
    Jf1 = sum(G[j - 1] * c**j * nn[j] for j in range(1, 7))
    kf1 = sum(F[j - 1] * c**j * nn[j] for j in range(1, 7))
    return D * (c * T * Jf1 + (s - 2) * nn[0] + (1 - c * T) * kf1) - 2 * T * nn[0] \
        - (2 * (s - 3) + beta) * nn[1]


def theta_eq(nn):
    return nn[0] - sum(A[j - 1] * c**j * nn[j] for j in range(1, 7))


def rows_check():
    """Derive the moment rows from the scalar condition with explicit polynomials.
    m_j(E) for E = (D_y + 1)(D_z f + s f) - beta f must equal c^j * row(j) (j >= 2) and
    c * row1 (j = 1) after m_j(f) = c^j n_j, with theta, Jf(1), f_1 as linear forms."""
    t, y, z = sp.symbols('t y z')
    fs = sp.symbols('f1:7')
    f = sum(fs[i - 1] * t**i for i in range(1, 7))
    ks = sp.symbols('k1:9')
    K = sum(ks[i - 1] * t**i for i in range(1, 9))
    eqs = [sp.diff(K, t).subs(t, 0) - 1, K.subs(t, 1) - 1, sp.integrate(K, (t, 0, 1)) - KAPPA]
    eqs += [sp.integrate(sp.expand(K * (1 - t)**j), (t, 0, 1)) for j in range(1, 7)]
    K = K.subs(sp.solve(eqs, ks, dict=True)[0])

    def Dop(v, x):
        return (t - x) * sp.diff(v, t) + x * sp.diff(v, t).subs(t, 0) * sp.diff(K, t)

    u = Dop(f, z) + s * f
    E = sp.expand(Dop(u, y) + u - beta * f)

    def mom(g, j):
        return sp.integrate(sp.expand(sp.integrate(g, (t, 0, t)) * (1 - t)**j), (t, 0, 1))
    mf = [mom(f, j) for j in range(7)]
    Jf1 = sp.integrate(f, (t, 0, 1))
    sub = {y: 1 - c * D, z: 1 - c * T}
    # express n_j = m_j / c^j and theta = m_0, using the f-coordinates directly
    nn = [mf[0]] + [mf[j] / c**j for j in range(1, 7)]
    for j in range(2, 7):
        lhs = sp.expand(mom(E, j).subs(sub))
        rhs = sp.expand(c**j * row(j, nn))
        assert sp.simplify(lhs - rhs) == 0, j
    lhs = sp.expand(mom(E, 1).subs(sub))
    rhs = sp.expand(c * (D * (c * T * Jf1 + (s - 2) * mf[0] + (1 - c * T) * KAPPA * fs[0])
                         - 2 * T * mf[0] - (2 * (s - 3) + beta) * mf[1] / c))
    assert sp.simplify(lhs - rhs) == 0
    return True


def primitive_in_c(expr, gens):
    """Numerator of expr as a polynomial in c over Q[gens], primitive part w.r.t. c."""
    num = sp.numer(sp.together(expr))
    p = sp.Poly(sp.expand(num), c)
    coeffs = [sp.Poly(co, *gens) for co in p.all_coeffs()]
    g = coeffs[0]
    for co in coeffs[1:]:
        g = sp.gcd(g, co)
    prim = sp.Poly(sp.expand(sp.cancel(num / g.as_expr())), c, *gens)
    return prim, sp.factor(g.as_expr())


def bideg(poly, x, y):
    px = sp.Poly(poly.as_expr(), x)
    py = sp.Poly(poly.as_expr(), y)
    return (px.degree(), py.degree())


# ---------------------------------------------------------------- I-alpha
def ialpha():
    n2 = sp.symbols('n2')
    nn = [None, None, n2, 6, 12, 20, 30]
    # rows 5, 6 -> s, beta
    sol = sp.solve([row(5, nn), row(6, nn)], [s, beta], dict=True)
    assert len(sol) == 1
    sb = {s: sp.factor(sol[0][s]), beta: sp.factor(sol[0][beta])}
    nn = [x.subs(sb) if isinstance(x, sp.Expr) else x for x in nn]
    n2v = sp.factor(sp.solve(row(4, [None, None, n2, 6, 12, 20, 30]).subs(sb), n2)[0])
    n1s = sp.symbols('n1')
    nnn = [None, n1s, n2v, 6, 12, 20, 30]
    n1v = sp.factor(sp.solve(row(3, nnn).subs(sb), n1s)[0])
    th = sp.symbols('th')
    nnn = [th, n1v, n2v, 6, 12, 20, 30]
    thv = sp.factor(sp.solve(row(2, nnn).subs(sb), th)[0])
    nfull = [thv, n1v, n2v, 6, 12, 20, 30]
    Pexpr = theta_eq(nfull)
    Qexpr = row1(nfull).subs(sb)
    return dict(sb=sb, n=nfull, P=Pexpr, Q=Qexpr, T=T)


# ---------------------------------------------------------------- I-beta, II-alpha
def high_moments(state):
    """n_2..n_6 up to common scale, from parent README Section 3."""
    if state == 'IIa':
        k = a
        aa = k**3 * (6 * k**2 - 15 * k + 10)
        return [sp.expand(j * (k**(j - 1) - aa)) for j in range(2, 7)]
    if state == 'Ib':
        # v_{j+1} = x v_j + j H, j = 2..5; v_j = P_j v_2 + W_j H; L: 2v6 - 6v5 + 5v4 = 0
        x = a
        Pj = {2: sp.Integer(1)}
        Wj = {2: sp.Integer(0)}
        for j in range(2, 6):
            Pj[j + 1] = sp.expand(x * Pj[j])
            Wj[j + 1] = sp.expand(x * Wj[j] + j)
        LP = 2 * Pj[6] - 6 * Pj[5] + 5 * Pj[4]
        LW = 2 * Wj[6] - 6 * Wj[5] + 5 * Wj[4]
        assert sp.gcd(sp.Poly(LP, x), sp.Poly(LW, x)).degree() == 0
        return [sp.expand(Pj[j] * LW - Wj[j] * LP) for j in range(2, 7)]
    raise ValueError(state)


def cofactor_source(state):
    hm = high_moments(state)
    nn = [None, None] + hm  # nn[2..6]
    rows = []
    for j in (4, 5, 6):
        coefT = j * ((j - 1) * D * nn[j - 2] - (j + 1) * nn[j - 1])
        Mj = j * D * nn[j - 1] - (j + 1) * nn[j]
        rows.append([sp.expand(coefT), sp.expand(Mj), -nn[j], sp.expand((j + 1) * (nn[j] - Mj))])
    # consistency of the coefficient rows with row(j)
    for idx, j in enumerate((4, 5, 6)):
        r = rows[idx]
        assert sp.expand(r[0] * T + r[1] * s + r[2] * beta + r[3] - row(j, [None, None] + hm)) == 0
    Mx = sp.Matrix(rows)
    cof = []
    for col in range(4):
        sub = Mx[:, [i for i in range(4) if i != col]]
        cof.append(sp.expand((-1)**col * sub.det()))
    # kernel vector check: Mx * cof = 0
    assert all(sp.expand(e) == 0 for e in Mx * sp.Matrix(cof))
    g = sp.Poly(cof[0], a, D)
    for co in cof[1:]:
        g = sp.gcd(g, sp.Poly(co, a, D))
    prim = [sp.cancel(co / g.as_expr()) for co in cof]
    tt, s0, b0, e = [sp.expand(x) for x in prim]
    Tv = tt / e
    sb = {s: s0 / e, beta: b0 / e}
    n1s, th = sp.symbols('n1 th')
    nnn = [None, n1s] + hm
    n1v = sp.factor(sp.solve(row(3, nnn).subs(sb).subs(T, Tv), n1s)[0])
    nnn = [th, n1v] + hm
    thv = sp.factor(sp.solve(row(2, nnn).subs(sb).subs(T, Tv), th)[0])
    nfull = [thv, n1v] + hm
    Pexpr = theta_eq(nfull)
    Qexpr = row1(nfull).subs(sb).subs(T, Tv)
    return dict(content=sp.factor(g.as_expr()), cof=(tt, s0, b0, e), n=nfull, P=Pexpr, Q=Qexpr,
                T=Tv, sb=sb)
