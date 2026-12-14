"""Groups D and F: blow-up systems (reference SymPy version; blowup2.py builds the same systems fast and is
the one used; only check_j_centre() of this file is called) at the centre sets of the six rows (own derivation).

A centre set is a family of exact solutions of the six rows on which the moments satisfy
    n_j = n_1 r^(j-1) L_j,   j L_(j-1) = (j - S) L_j,  L_1 = 1,  L_0 = 1 - S,
namely T = r, s = 2 + S, b = 0 (D free) or D = T = r, b = -(1+S) a (a free), with n_0 = n_1 L_0 / r.
  pure:  Delta = 0 (a curve of openings), r = X, S = 0;
  j:     X = 1/2 and 18k^3 - 39k^2 + 25k - 3 = 0, with r, S derived in check_j_centre().
Coordinates: D = r(1+z), T = r(1+w), s = 2+S+a, b = -(1+S) a + bb, c = y/r,
             n_0 := n_1 (L_0 + h)/r  and  Yeq:  sum theta_j y^j r^(6-j) n_j - n_1 r^5 (L_0 + h) = 0.
Cases (the scalings of recurrence.md, used as an ansatz; the verifier checks that the leading system is
square with a unit Jacobian, which is all the implicit function theorem needs):
  A: z unit, (w, a, bb, h) = t (W, F, B, H), moment parameter t, lambda = 1;
  B: a unit, (z, w, bb, h) = t (Z, W, B, H), lambda = 1;
  C: e = 1/a, t = e^2, z = e((S+2) w + e l), bb = e B, h = e H; w unit; (lambda, mu) unknown.
Opening: pure  k = (4X^3 - 9X^2 + 5X + t lam)/d0  (Delta = t lam);  j  k = kj + t lam, X = 1/2 + t mu.
"""
import os
import sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from model import moments, k as K, X as XS, THETA  # noqa: E402

t, e = sp.symbols('t e')
z, w, a, bb, h = sp.symbols('z w a bb h')
y, W, F, B, H, Z, l, lam, mu = sp.symbols('y W F B H Z l lam mu')
kj = sp.symbols('kj')
JCUBIC = 18 * kj**3 - 39 * kj**2 + 25 * kj - 3
d0 = 6 * XS**2 - 15 * XS + 10


def jred(expr):
    """Reduce a polynomial in kj modulo the j cubic (exact)."""
    expr = sp.expand(expr)
    if not expr.has(kj):
        return expr
    return sp.expand(sp.rem(sp.Poly(expr, kj), sp.Poly(JCUBIC, kj)).as_expr())


def check_j_centre():
    """Derive r, S at (k, X) = (kj, 1/2) from the moments and check the recurrence for j = 2..6."""
    n = moments()
    v = [None] + [sp.expand(n[j].subs({K: kj, XS: sp.Rational(1, 2)})) for j in range(1, 7)]
    # work in Q(kj) = Q[kj]/(JCUBIC); is JCUBIC irreducible?
    assert sp.Poly(JCUBIC, kj).is_irreducible
    Kf = sp.QQ.algebraic_field(sp.CRootOf(JCUBIC, 0))
    # ratios q_j = n_j/n_(j-1) = r j/(j-S): solve from j=2,3 with rS unknowns using exact linear algebra
    rr, SS = sp.symbols('rr SS')
    # n_j (j - S) = r j n_(j-1)
    eq2 = jred(v[2] * (2 - SS) - rr * 2 * v[1])
    eq3 = jred(v[3] * (3 - SS) - rr * 3 * v[2])
    sol = sp.solve([eq2, eq3], [rr, SS], dict=True)
    assert len(sol) == 1
    rsol, Ssol = sol[0][rr], sol[0][SS]
    # express in Q(kj) as polynomials: rationalize denominators modulo the cubic
    def topoly(expr):
        num, den = sp.fraction(sp.together(expr))
        num, den = sp.Poly(jred(num), kj), sp.Poly(jred(den), kj)
        s_, t_, g = sp.gcdex(den, sp.Poly(JCUBIC, kj))
        assert g.degree() == 0
        return jred((num * s_).as_expr() / g.as_expr())
    rp, Sp = topoly(rsol), topoly(Ssol)
    for j in range(2, 7):
        assert jred(v[j] * (j - Sp) - rp * j * v[j - 1]) == 0, j
    return rp, Sp


def centre_data(base):
    if base == 'pure':
        return XS, sp.Integer(0)
    return check_j_centre()


def build(base, case):
    """Return (equations list, unknowns tuple, parameter symbol, info)."""
    n = moments()
    r, S = centre_data(base)
    L = {1: sp.Integer(1)}
    for j in range(2, 7):
        L[j] = L[j - 1] * j / (j - S)
    L0 = 1 - S
    if case == 'C':
        par = e
        tt = e**2
        aa = 1 / e
        zz = e * ((S + 2) * w + e * l)
        ww = w
        bbv = e * B
        hh = e * H
    else:
        par = t
        tt = t
        if case == 'A':
            zz, ww, aa, bbv, hh = z, t * W, t * F, t * B, t * H
        else:
            zz, ww, aa, bbv, hh = t * Z, t * W, a, t * B, t * H
    lamv = lam if case == 'C' else 1
    if base == 'pure':
        kk = (4 * XS**3 - 9 * XS**2 + 5 * XS + tt * lamv) / d0
        Xv = XS
        unknown_base = [XS]
    else:
        kk = kj + tt * lamv
        Xv = sp.Rational(1, 2) + tt * mu
        unknown_base = [mu]
    nn = [None] + [n[j].subs({K: kk, XS: Xv}, simultaneous=True) for j in range(1, 7)]
    if base == 'pure':
        nn = [None] + [sp.expand(sp.cancel(x * d0**4)) for x in nn[1:]]
    else:
        nn = [None] + [sp.expand(x) for x in nn[1:]]
    D = r * (1 + zz)
    T = r * (1 + ww)
    s = 2 + S + aa
    b = -(1 + S) * aa + bbv
    # rows multiplied by r (n_0 has 1/r) and by r^6 (c = y/r)
    n0r = nn[1] * (L0 + hh)            # r * n_0
    nnr = [n0r] + [r * nn[j] for j in range(1, 7)]
    c = y / r
    rho = [None] * 7
    for j in range(1, 7):
        rho[j] = j * T * nnr[j - 1] - ((j + 2) - s) * nnr[j]
    rho[0] = sum(THETA[j] * c**j * rho[j] for j in range(1, 7))
    rows = [j * D * rho[j - 1] - (j + 1) * rho[j] - b * nnr[j] for j in range(1, 7)]
    yeq = sum(THETA[j] * y**j * r**(6 - j) * nn[j] for j in range(1, 7)) - nn[1] * r**5 * (L0 + hh)
    full = []
    for rw in rows + [yeq]:
        ex = sp.expand(rw * r**6 * par**2)     # clear 1/r and 1/e
        num, den = sp.fraction(sp.together(ex))
        assert not den.has(par)
        full.append(sp.expand(num))

    def lead(ex):
        Pp = sp.Poly(ex, par)
        for (dg,), cf in sorted(zip(Pp.monoms(), Pp.coeffs())):
            cf = jred(cf) if base == 'j' else sp.expand(cf)
            if cf != 0:
                return dg, cf
        return None
    ylead = lead(full[6])
    eqs_ = []
    for i, ex in enumerate(full[:6]):
        # if the leading term of a row is a multiple of that of Yeq, subtract the multiple (an
        # invertible change of the system) and take the next term
        for _ in range(5):
            dg, cf = lead(ex)
            q = sp.cancel(cf / ylead[1])
            qn, qd = sp.fraction(q)
            # accept a denominator that depends on the base variable X only (a unit by the guards)
            if qd.free_symbols <= {XS} and qn.free_symbols <= (cf.free_symbols | ylead[1].free_symbols):
                if dg < ylead[0]:              # multiply the row by par^(ylead-dg) (par != 0)
                    ex = sp.expand(ex * par**(ylead[0] - dg))
                    dg = ylead[0]
                ex = sp.expand(qd * ex - qn * par**(dg - ylead[0]) * full[6])
                if base == 'j':
                    ex = jred(ex)
            else:
                break
        eqs_.append(lead(ex))
    eqs_.append(ylead)
    if case == 'A':
        unk = ['z', 'y', 'W', 'F', 'B', 'H']
    elif case == 'B':
        unk = ['a', 'y', 'Z', 'W', 'B', 'H']
    else:
        unk = ['w', 'y', 'l', 'B', 'H', 'lam']
    syms = {str(sv): sv for sv in (z, w, a, y, W, F, B, H, Z, l, lam, mu, XS)}
    unknowns = [syms[u] for u in unk] + unknown_base
    return eqs_, unknowns, dict(r=r, S=S, L=L, L0=L0)


def strip_content(ex, unknowns, base):
    """Divide by the content in the base variable (pure: Q[X]); j: numeric content only."""
    from functools import reduce
    if base == 'pure':
        others = [u for u in unknowns if u != XS]
        Pg = sp.Poly(ex, *others)
        cont = reduce(sp.gcd, [sp.Poly(cf, XS).as_expr() for cf in Pg.coeffs()])
        return sp.expand(sp.cancel(ex / cont)), sp.factor(cont)
    Pg = sp.Poly(ex, *unknowns, kj)
    cont = reduce(sp.gcd, Pg.coeffs())
    return sp.expand(ex / cont), cont


if __name__ == '__main__':
    base, case = sys.argv[1], sys.argv[2]
    eqs_, unk, info = build(base, case)
    print('r', info['r'], 'S', info['S'])
    for i, (dg, ex) in enumerate(eqs_):
        ex2, cont = strip_content(ex, unk, base)
        Pp = sp.Poly(ex2, *(unk + ([kj] if base == 'j' else [])))
        print('eq', i + 1, 'order', dg, 'content', cont, 'terms', len(Pp.terms()), 'degs',
              [Pp.degree(v) for v in Pp.gens])
