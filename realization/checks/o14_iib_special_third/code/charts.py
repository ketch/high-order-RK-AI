"""Group B: normalized moment charts (af, onef, bXf, r0f, r1f, xxf, xxi, kif, kxf, kxi).  Own code.

Usage: python3 charts.py CENTRES_JSON TAG [TAG ...] [--perturb]

Chart substitutions (k, X) = (k(t, y), X(t, y)) with local parameter t are those of the table in
cgpt/order14-24/bb/round10/README.md (definitions, read as data).  Everything else is derived here:
the normalizing power t^m of the moments, the leading moment polynomials, the six equations in the
unknowns (y, D or I = 1/D, T, s, b, c) at t = 0, their 6x6 Jacobian, the t-derivative of the branch,
and the t-orders of X, E3, n6, u, Delta.
"""
import sys
import time
import sympy as sp
from common import *  # noqa
from model import moments, DELTA, k as K, X as XS
from transverse import interpolate  # noqa

t, y, Dv = sp.symbols('t y Dv')
ks = sp.symbols('ks')
R0 = sp.Rational

# chart: (k(t,y), X(t,y), base polynomial for k_* or None, D infinite?)
CHARTS = {
    'af': (R0(5, 6) + t, R0(3, 5) * t + t**2 * y, None, False),
    'onef': (1 + t, -t + t**2 * y, None, False),
    'bXf': (R0(3, 2) + t, 2 + t * y, None, False),
    'r0f': (ks + t, 5 - 3 * ks + t * y, 0, False),
    'r1f': (ks + t, 5 - 3 * ks + t * y, 1, False),
    'xxf': (y, 1 / t, None, False),
    'xxi': (y, 1 / t, None, True),
    'kif': (1 / t, y, None, False),
    'kxf': (1 / t, y / t, None, False),
    'kxi': (1 / t, y / t, None, True),
}
COUNTS = dict(af=54, onef=54, bXf=126, r0f=132, r1f=132, xxi=70, xxf=212, kif=185, kxi=17, kxf=35)


def kstar_roots():
    """The two roots of 9 k^2 - 23 k + 15 modulo p (r0f, r1f use one each)."""
    # solve via sympy's modular sqrt
    disc = (23 * 23 - 4 * 9 * 15) % P
    sq = sp.sqrt_mod(disc, P, all_roots=True)
    inv18 = pow(18, P - 2, P)
    return sorted(((23 + s_) * inv18) % P for s_ in sq)


KPOLY = 9 * ks**2 - 23 * ks + 15


def kred(e):
    """Reduce modulo 9 ks^2 - 23 ks + 15 (exact arithmetic in Q(k_*))."""
    e = sp.expand(e)
    if not e.has(ks):
        return e
    return sp.expand(sp.rem(sp.Poly(e, ks), sp.Poly(KPOLY, ks)).as_expr())


def tval(expr):
    """t-adic valuation and leading coefficient (as expression in y, ks, Dv) of a Laurent poly in t.
    Coefficients are reduced modulo the k_* quadratic, so the valuation is that over Q(k_*)."""
    e = sp.expand(expr)
    e = sp.expand(e * t**60)
    Pn = sp.Poly(e, t)
    best = None
    for (deg,), cf in zip(Pn.monoms(), Pn.coeffs()):
        r = kred(cf)
        if r != 0 and (best is None or deg < best[0]):
            best = (deg, r)
    return best[0] - 60, best[1]


def chart_data(tag):
    kk, XX, kroot, inf = CHARTS[tag]
    n = moments()
    subs = {K: kk, XS: XX}
    nt = [None] + [sp.expand(n[j].subs(subs)) for j in range(1, 7)]
    vals = [tval(nt[j])[0] for j in range(1, 7)]
    m = min(vals)
    if kroot is not None:
        nt = [None] + [sum(kred(cf) * t**dg for (dg,), cf in zip(sp.Poly(nt[j], t).monoms(), sp.Poly(nt[j], t).coeffs())) for j in range(1, 7)]
    N = [None] + [sp.expand(nt[j] * t**(-m)) for j in range(1, 7)]
    for j in range(1, 7):
        assert tval(N[j])[0] >= 0
    return dict(kk=kk, XX=XX, m=m, N=N, inf=inf, kroot=kroot)


def poly_terms(expr, gens):
    Pn = sp.Poly(sp.expand(expr), *gens)
    return [[list(mo), cf] for mo, cf in zip(Pn.monoms(), Pn.coeffs())]


def ev(terms, vals, one, p=P):
    acc = one * 0
    for mo, cf in terms:
        cf = sp.Rational(cf)
        cfi = (int(cf.p) % p) * pow(int(cf.q) % p, p - 2, p) % p
        tm = one * cfi
        for vv, e in zip(vals, mo):
            for _ in range(e):
                tm = tm * vv
        acc = acc + tm
    return acc


def run(tag, data, perturb=False):
    t0 = time.time()
    cd = chart_data(tag)
    m, N, inf = cd['m'], cd['N'], cd['inf']
    h = data[0]
    assert is_squarefree(h, P)
    A = Algebra(h, P)
    assert A.n == COUNTS[tag], (A.n, COUNTS[tag])
    v = [A.elt(x) for x in data[1:]]
    assert not (v[0] - A.gen())
    yy, d, tt, s, b, c = v
    if perturb:
        tt = tt + 1
    one = A.elt(1)
    Z = A.elt(0)
    KSV =[kstar_roots()[cd['kroot']]] if cd['kroot'] is not None else [None]
    ksv = KSV[0]
    gens = (t, y, ks)
    Nterms = [None] + [poly_terms(N[j], gens) for j in range(1, 7)]

    def eqs6(vv):
        # vv = (y, d, T, s, b, c, t) as ring values
        Y, d_, T_, s_, b_, c_, t_ = vv
        o = Y * 0 + 1
        KS = o * (ksv if ksv is not None else 0)
        Nv = [None] + [ev(Nterms[j], (t_, Y, KS), o) for j in range(1, 7)]
        if inf:
            return eqs.rows_chart(Nv, c_, o, T_, s_, b_, I=d_)
        return eqs.rows_chart(Nv, c_, d_, T_, s_, b_)
    pt = [yy, d, tt, s, b, c, Z]
    vals = eqs6(pt)
    if any(x for x in vals) and cd['kroot'] is not None:
        # which of the two roots of 9k^2-23k+15 is meant is not recorded: try the other one
        ksv = KSV[0] = kstar_roots()[1 - cd['kroot']]
        vals = eqs6(pt)
    if any(x for x in vals):
        raise AssertionError('%s: centre equations do not vanish' % tag)
    out_k = ksv
    J, _ = jacobian(eqs6, pt, A)
    det = det_berkowitz([row[:6] for row in J], one, Z)
    unit(det, 'Jacobian 6x6')
    for x, w in ((tt, 'T'), (c, 'c')):
        unit(x, w)
    if inf:
        assert not d
    else:
        unit(d, 'D')
    # leading normalized moments: o_p = m exactly iff they generate the unit ideal
    Nlead = [None] + [ev(Nterms[j], (Z, yy, one * (ksv or 0)), one) for j in range(1, 7)]
    assert units_ideal([Nlead[j] for j in range(1, 7)]), 'o_p > m'
    out = dict(tag=tag, places=A.n, m=m, kstar=out_k)
    # tangent: d(unknowns)/dt = -J6^{-1} J_t ; I-component (inf) via Cramer
    if inf:
        Jt = [row[6] for row in J]
        M1 = [row[:6] for row in J]
        for r in range(6):
            M1[r][1] = -Jt[r]
        dI = det_berkowitz(M1, one, Z) / det
        unit(dI, 'dI/dt')   # v(1/D) = 1
        out['vD'] = -1
    else:
        out['vD'] = 0
    # orders of functions of (k, X)
    subs = {K: cd['kk'], XS: cd['XX']}
    P_ = eqs.P()

    def from_terms(name):
        return sum(cf * K**mo[0] * XS**mo[1] for mo, cf in P_[name])
    orders = {}
    for name, expr in (('X', XS), ('E3', from_terms('E3')), ('n6', from_terms('n6')), ('Delta', DELTA)):
        e, lead = tval(expr.subs(subs))
        lv = ev(poly_terms(lead, (y, ks)), (yy, one * (ksv or 0)), one)
        if lv.is_unit():
            orders[name] = ('=', e)
        else:
            orders[name] = ('>', e)
    # u = u0 + u1 D + u2 D^2 ; with D = 1/I in the inf groups
    us = [from_terms('u%d' % i).subs(subs) for i in range(3)]
    if inf:
        ue = sp.expand(us[2] + us[1] * Dv + us[0] * Dv**2)   # Dv stands for I here, v(I)=1
        # t-order of I is 1: substitute I = t * w with w a unit (lower bound uses min over monomials)
        w = sp.Symbol('w')
        ue = sp.expand(ue.subs(Dv, t * w))
        e, lead = tval(ue)
        leadv = ev(poly_terms(lead, (y, ks, w)), (yy, one * (ksv or 0), dI), one)
        orders['u'] = (('=' if leadv.is_unit() else '>'), e - 2)
    else:
        ue = sp.expand(us[0] + us[1] * Dv + us[2] * Dv**2)
        e, lead = tval(ue)
        lv = ev(poly_terms(lead, (y, ks, Dv)), (yy, one * (ksv or 0), d), one)
        orders['u'] = ('=' if lv.is_unit() else '>', e)
    out['orders'] = orders
    ell = 6 * m + (2 if inf else 0)
    out['ell'] = ell
    out['sum_ell'] = ell * A.n
    out['seconds'] = round(time.time() - t0, 1)
    return out


if __name__ == '__main__':
    path = sys.argv[1]
    perturb = '--perturb' in sys.argv
    for tag in [a for a in sys.argv[2:] if not a.startswith('--')]:
        data = load_candidates(tag, path)
        try:
            log(run(tag, data, perturb))
        except AssertionError as e:
            log('REJECTED', tag, 'perturbed' if perturb else '', str(e))
