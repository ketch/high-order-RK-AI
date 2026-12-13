"""Checker B2: compact coordinates (k, u) for the three one-end charts ordinary I-beta F2 (chart 1),
II-alpha F2 (chart 2) and II-beta F4 (chart 3). Exact (sympy over Q). Writes specs/chart{1,2,3}.json and logs.

Derivation (NOTES.md Section 2):
  F2 (charts 1, 2; h_1 = 0): (t - G) h = t f + u J f, i.e. (j+1+u) f_j = (j+1)(h_j - G h_{j+1}), j = 1..5.
  F4 (chart 3): h = (theta + u) f, theta = t d/dt, i.e. (j+u) f_j = h_j (h depends on the beta node x).
  The opening rows R(a,b) f = 0: one row is linear in the remaining free parameter (G in charts 1, 2 after
  eliminating d (chart 1); x in chart 3); clear denominators, remove the polynomial content of f.
The chart coordinates are recovered as (a, b) = (k, phi(k,u)), phi from the remaining row.
"""
import sys, json, pickle, time
import sympy as sp
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0, '../o14_a2_endcharts_b')
import a2lib   # previous checker's opening construction (copied there from o14_branch2_b), definitions only

t = a2lib.t; A, B = a2lib.a, a2lib.b
k, u, G, x, d = sp.symbols('k u G x d')
R2 = sp.QQ[k, u]


def J(p):
    return sp.integrate(p, (t, 0, t))


def co(p, hi=7):
    P = sp.Poly(sp.expand(p), t)
    return [P.coeff_monomial(t**e) for e in range(1, hi + 1)]


def bideg(p):
    P = sp.Poly(p, k, u)
    return (P.degree(k), P.degree(u))


def primitive_int(polys):
    """common rational scaling so that all polys are integer with gcd of all coefficients 1; and poly content"""
    g = 0
    for p in polys:
        g = sp.gcd(g, p)
    q = [sp.cancel(p / g) for p in polys]
    den = sp.ilcm(*[sp.fraction(sp.Rational(cf))[1] for p in q for cf in sp.Poly(p, k, u).coeffs()])
    q = [sp.expand(p * den) for p in q]
    num = sp.igcd(*[int(cf) for p in q for cf in sp.Poly(p, k, u).coeffs()])
    q = [sp.expand(p / num) for p in q]
    return q, sp.factor(g)


def chart_rows(i):
    st = {1: 'Ib', 2: 'IIa', 3: 'IIb'}[i]
    rows, hp = a2lib.chart_data(st)
    sub = {1: {A: k, B: d}, 2: {A: k, B: B}, 3: {A: k, B: x}}[i]
    rows = [[sp.expand(sp.sympify(y).subs(sub, simultaneous=True)) for y in r] for r in rows]
    h = co(hp.subs(sub, simultaneous=True), 5)
    return rows, h


def compact(i, log):
    rows, h = chart_rows(i)
    hh = h + [0]
    assert all(sp.simplify(sum(r[j] * h[j] for j in range(5))) == 0 for r in rows), "h not in the opening plane"
    if i in (1, 2):
        assert h[0] == 0
        den = [j + 1 + u for j in range(1, 6)]
        Pd = sp.prod(den)
        fG = [sp.expand((j + 1) * (hh[j - 1] - G * hh[j]) * sp.cancel(Pd / den[j - 1])) for j in range(1, 6)]
        vals = [sp.expand(sum(r[j] * fG[j] for j in range(5))) for r in rows]
        if i == 1:
            # row 0 is F (F_1 = 1 + d): solve for d, then row 1 gives a linear equation in G
            dsol = sp.solve(vals[0], d)[0]
            eqG = sp.numer(sp.together(vals[1].subs(d, dsol)))
            other = sp.numer(sp.together(vals[2].subs(d, dsol)))
        else:
            eqG = vals[0]
            other = vals[1]
        PG = sp.Poly(sp.expand(eqG), G)
        assert PG.degree() == 1
        g1, g0 = PG.coeff_monomial(G), PG.coeff_monomial(1)
        Gs = -g0 / g1
        chk = sp.cancel(sp.together(other.subs(G, Gs)))
        log.append('chart %d: second row after substituting G: %s' % (i, 'identically zero' if chk == 0 else 'NOT zero'))
        fpre = [sp.expand((j + 1) * (hh[j - 1] * g1 + g0 * hh[j]) * sp.cancel(Pd / den[j - 1])) for j in range(1, 6)]
        log.append('chart %d: G pivot %s ; G numerator %s' % (i, sp.factor(g1), sp.factor(g0)))
    else:
        den = [j + u for j in range(1, 6)]
        Pd = sp.prod(den)
        fx = [sp.expand(h[j - 1] * sp.cancel(Pd / den[j - 1])) for j in range(1, 6)]
        vals = [sp.expand(sum(r[j] * fx[j] for j in range(5))) for r in rows]
        PX = sp.Poly(vals[0], x)
        assert PX.degree() == 1
        x1, x0 = PX.coeff_monomial(x), PX.coeff_monomial(1)
        log.append('chart 3: x pivot %s ; x numerator %s' % (sp.factor(x1), sp.factor(x0)))
        fpre = [sp.expand(sp.cancel(sp.together(y.subs(x, -x0 / x1)) * x1**5)) for y in fx]
    f, cont = primitive_int(fpre)
    log.append('chart %d: removed content of f: %s' % (i, cont))
    log.append('chart %d: f bidegrees %s' % (i, [bideg(y) for y in f]))
    # the remaining chart coordinate phi(k,u)
    if i == 1:
        phi = sp.factor(sp.together(dsol.subs(G, Gs)))
    elif i == 2:
        phi = sp.factor(sp.solve(sum(r[j] * f[j] for r in [rows[2]] for j in range(5)), B)[0])
    else:
        phi = sp.factor(-x0 / x1)
    # all opening rows kill f (with the chart coordinate phi)
    sub = {1: {d: phi}, 2: {B: phi}, 3: {x: phi}}[i]
    rowvals = [sp.numer(sp.factor(sp.together(sum(sp.sympify(r[j]).subs(sub) * f[j] for j in range(5)))))
               for r in rows]
    if i in (1, 2):
        assert all(v == 0 for v in rowvals)
        log.append('chart %d: all three opening rows kill f(k,u) with b = phi(k,u) [X]' % i)
    else:
        assert rowvals[0] == 0
        g12 = sp.gcd(rowvals[1], rowvals[2])
        fl12 = sp.factor_list(g12)[1]
        log.append('chart 3: row F kills f identically; gcd of the rows N(f), N(Jf) has factors %s'
                   % [(bideg(p), e) for p, e in fl12])
        main3 = [p for p, e in fl12 if bideg(p) == (11, 7)]
        assert len(main3) == 1
    # tail: det[Q(f), J^2 h] (q is in span(f, h) and q != multiple of f since q_5 = 0 != f_5)
    fp = sum(f[j] * t**(j + 1) for j in range(5)); Jf = J(fp)
    hp = sum(h[j] * t**(j + 1) for j in range(5))
    if i == 3:
        hp = hp.subs(x, phi)
    cols = [fp, t * fp, t**2 * fp, Jf, t * Jf, J(Jf)]
    if i == 3:
        tail = sp.together(sp.Matrix([co(y) for y in cols + [J(J(hp))]]).T.det(method='berkowitz'))
        tail = sp.numer(sp.factor(tail))
    else:
        DM = DomainMatrix([[R2.convert(cc) for cc in co(y)] for y in cols + [J(J(hp))]], (7, 7), R2).transpose()
        tail = R2.to_sympy(DM.det())
    fl = sp.factor_list(tail)
    log.append('chart %d: tail factors (bidegree, multiplicity): %s' % (i, [(bideg(p), e) for p, e in fl[1]]))
    main = [p for p, e in fl[1] if bideg(p) == (11, 7)]
    if i == 3:
        qq, rr = sp.div(sp.Poly(tail, k, u), sp.Poly(main3[0], k, u))
        log.append('chart 3: tail divisible by the (11,7) curve: %s' % rr.is_zero)
        assert rr.is_zero
        main = main3
    assert len(main) == 1
    C = sp.Poly(main[0], k, u)
    C = sp.expand(main[0] / sp.igcd(*[int(c) for c in C.coeffs()]) * sp.sign(C.LC()))
    return dict(f=f, C=C, phi=phi, rows=rows, h=h, tail_factors=fl[1])


def terms(p):
    P = sp.Poly(p, k, u)
    out = []
    for (i, j), c in zip(P.monoms(), P.coeffs()):
        c = sp.Rational(c)
        out.append([int(i), int(j), str(c.p), str(c.q)])
    return out


if __name__ == '__main__':
    log = []
    for i in (1, 2, 3):
        t0 = time.time()
        r = compact(i, log)
        pickle.dump(r, open('data/compact_chart%d.pkl' % i, 'wb'))
        json.dump(dict(name='chart%d' % i, f=[terms(y) for y in r['f']], C=terms(r['C'])),
                  open('specs/chart%d.json' % i, 'w'))
        log.append('chart %d done in %.1f s' % (i, time.time() - t0))
        print('\n'.join(log[-9:]), flush=True)
    open('logs/compact.log', 'w').write('\n'.join(log) + '\n')
