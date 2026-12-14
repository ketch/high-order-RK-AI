"""Group F: first-order orders of E3, u, Delta at the recurrence places (own code).

Usage: python3 f_orders.py
For each case the verified centres of blowup_run.run are used (whole residue algebra modulo p).
Exact lower bounds come from exact identities (E3 and u vanish on the centre set, checked over Q or Q(kj));
the order is exact when the first-order coefficient along the germ is a unit in the algebra.
"""
import sympy as sp
from common import *  # noqa
import blowup_run as br
from model import k as K, X as XS, D as DS

kj = sp.Symbol('kj')
JC = 18 * kj**3 - 39 * kj**2 + 25 * kj - 3


def symb(name, gens):
    return sum(cf * sp.prod([g**e for g, e in zip(gens, m)]) for m, cf in eqs.P()[name])


E3 = symb('E3', (K, XS))
U = symb('u0', (K, XS)) + symb('u1', (K, XS)) * DS + symb('u2', (K, XS)) * DS**2
d0 = 6 * XS**2 - 15 * XS + 10
KX = (4 * XS**3 - 9 * XS**2 + 5 * XS) / d0


def jrem(e):
    num, den = sp.fraction(sp.together(sp.expand(e)))
    num = sp.rem(sp.Poly(sp.expand(num), kj), sp.Poly(JC, kj)).as_expr()
    return sp.simplify(num) if num != 0 else 0


def evalA(expr, sub, A):
    """evaluate a polynomial expression (rational coefficients) at algebra values sub {symbol: Elt}."""
    expr = sp.expand(expr)
    gens = sorted(expr.free_symbols, key=str)
    if not gens:
        r = sp.Rational(expr)
        return A.elt(int(r.p) * pow(int(r.q) % P, P - 2, P))
    Pp = sp.Poly(expr, *gens)
    acc = A.elt(0)
    for m, cf in zip(Pp.monoms(), Pp.coeffs()):
        cf = sp.Rational(cf)
        tm = A.elt(int(cf.p) % P * pow(int(cf.q) % P, P - 2, P) % P)
        for g, e in zip(gens, m):
            for _ in range(e):
                tm = tm * sub[g]
        acc = acc + tm
    return acc


def main():
    out = {}
    import blowup2 as b2
    rj, Sj = b2.j_centre()
    r_expr = sp.sympify(str(rj.as_expr()))
    # exact identities on the centre sets
    idj = {'E3(kj,1/2)': jrem(E3.subs({K: kj, XS: sp.Rational(1, 2)})),
           'u(kj,1/2,r)': jrem(U.subs({K: kj, XS: sp.Rational(1, 2), DS: r_expr}))}
    Uc = sp.together(U.subs({K: KX, DS: XS}))
    idp = {'u(K(X),X,X)': sp.simplify(sp.numer(Uc)),
           'du/dD(K(X),X,X)': sp.simplify(sp.numer(sp.together(sp.diff(U, DS).subs({K: KX, DS: XS}))))}
    SN = symb('sn', (K, XS, DS))
    idj['sn(kj,1/2,r)'] = jrem(SN.subs({K: kj, XS: sp.Rational(1, 2), DS: r_expr}))
    idj['dsn/dD(kj,1/2,r)'] = jrem(sp.diff(SN, DS).subs({K: kj, XS: sp.Rational(1, 2), DS: r_expr}))
    idp['sn(K(X),X,X)'] = sp.simplify(sp.numer(sp.together(SN.subs({K: KX, DS: XS}))))
    idp['dsn/dD(K(X),X,X)'] = sp.simplify(sp.numer(sp.together(sp.diff(SN, DS).subs({K: KX, DS: XS}))))
    out['identities_j'] = {k_: str(v) for k_, v in idj.items()}
    out['identities_pure'] = {k_: str(v) for k_, v in idp.items()}
    for base, case in (('j', 'A'), ('j', 'B'), ('j', 'C'), ('pure', 'B'), ('pure', 'C')):
        res = br.run(base, case)
        A = res['algebra']
        pt = {sp.Symbol(n_): v for n_, v in res['point'].items()}
        rec = {'places': res['places']}
        if base == 'j':
            sub = {K: pt[kj], XS: A.elt(int(pow(2, P - 2, P)))}
            lam = A.elt(1) if case != 'C' else pt[sp.Symbol('lam')]
            mu = pt[sp.Symbol('mu')]
            dE3 = evalA(sp.diff(E3, K), sub, A) * lam + evalA(sp.diff(E3, XS), sub, A) * mu
            rec['E3_first_order_unit'] = dE3.is_unit()
            rec['v(E3)'] = (1 if case != 'C' else 2) if dE3.is_unit() else 'higher'
            rec['opening_varies'] = units_ideal([lam, mu])
            if case == 'B':
                rr = evalA(r_expr, {kj: pt[kj]}, A)
                sub2 = dict(sub)
                sub2[DS] = rr
                du = (evalA(sp.diff(U, K), sub2, A) + evalA(sp.diff(U, XS), sub2, A) * mu
                      + evalA(sp.diff(U, DS), sub2, A) * rr * pt[sp.Symbol('Z')])
                rec['v(u)'] = 1 if du.is_unit() else 'higher'
        else:
            Xv = pt[XS]
            sub = {K: evalA(sp.numer(sp.together(KX)), {XS: Xv}, A) * evalA(d0, {XS: Xv}, A).inv(),
                   XS: Xv, DS: Xv}
            rec['E3_unit'] = evalA(E3, sub, A).is_unit()
            if case == 'B':
                du = evalA(sp.diff(U, K), sub, A) * evalA(d0, {XS: Xv}, A).inv()
                rec['v(u)'] = 1 if du.is_unit() else 'higher'
                rec['v(Delta)'] = 1
            else:
                rec['v(Delta)'] = 2 if pt[sp.Symbol('lam')].is_unit() else 'higher'
        out['%s_%s' % (base, case)] = rec
    return out


if __name__ == '__main__':
    import pprint
    pprint.pprint(main())
