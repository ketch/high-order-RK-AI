"""Own derivation of the I-alpha, I-beta and II-alpha source equations (check A of the
'Nine B-B pairs' simplification).

Input: only the data file cgpt/order14-24/bb/systems.json (the 'single' source system and the
opening data n1..n6); no code from cgpt/ is run or imported.

For each state we eliminate the non-scale unknowns by the linear rows of the local recurrence
and return
  P, Q   : the two scale equations (rows E1 and E6), polynomials in (x, y, c) with
           (x, y) = (D, T) for I-alpha and (a, D) for I-beta, II-alpha (a = opening parameter),
  T      : (I-beta, II-alpha) T = t/u,
  mom    : the six moments n1..n6 as rational functions of (x, y),
  s, beta: rational functions of (x, y).
"""
import json, os, sys
import sympy as sp

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..', '..'))
SYS = os.path.join(ROOT, 'cgpt', 'order14-24', 'bb', 'systems.json')

a, b, c, D, T, s, beta = sp.symbols('a b c D T s beta')
LOC = {'a': a, 'b': b, 'c': c, 'D': D, 'T': T, 's': s, 'beta': beta}


def load():
    with open(SYS) as fh:
        return json.load(fh)


def parse(e, loc):
    return sp.sympify(e.replace('^', '**'), locals=loc)


def opening(state):
    js = load()
    for o in js['opening']:
        if o['state'] == state and o['chart'] == 'ordinary':
            return [parse(e, LOC) for e in o['n1_to_n6']]
    raise KeyError(state)


def single_rows(n):
    """The six local rows E1..E6 of the 'single' system with n = [n1..n6] substituted."""
    js = load()
    loc = dict(LOC)
    for j in range(6):
        loc['n%d' % (j + 1)] = n[j]
    defs = js['single']['definitions']
    order = ['f1', 'f2', 'f3', 'f4', 'f5', 'f6', 'theta', 'J1', 'y', 'z', 'n0']
    for k in order:
        loc[k] = sp.expand(parse(defs[k], loc))
    rows = [sp.expand(parse(e, loc)) for e in js['single']['zero']]
    return rows, loc


def solve_linear(rows, unknowns):
    """Solve len(unknowns) rows linear in the unknowns (with polynomial coefficients)."""
    sol = sp.solve(rows, unknowns, dict=True)
    assert len(sol) == 1, sol
    return {k: sp.factor(v) for k, v in sol[0].items()}


def primitive_in_c(expr, x, y):
    """Clear denominators of a rational expression in (x,y,c), return the numerator as a
    polynomial in c with coefficients in Q[x,y], made primitive (content over Q[x,y] removed)."""
    num, den = sp.fraction(sp.together(expr))
    P = sp.Poly(sp.expand(num), c)
    coeffs = [sp.Poly(co, x, y) for co in P.all_coeffs()]
    g = coeffs[0]
    for co in coeffs[1:]:
        g = sp.gcd(g, co)
    prim = sum(sp.Poly(co, x, y).quo(g).as_expr() * c ** k
               for k, co in zip(range(P.degree(), -1, -1), [co.as_expr() for co in coeffs]))
    prim = sp.Poly(sp.expand(prim), x, y, c)
    # make integer primitive
    _, prim = prim.primitive()
    return prim, g


def bidegree_fixed_c(P, x, y):
    """(deg_x, deg_y) of P viewed as polynomial in (x,y) for fixed c."""
    Q = sp.Poly(P.as_expr(), x, y)
    return Q.degree(x), Q.degree(y)


def derive(state):
    n = opening(state)
    if state == 'Ia':
        # opening variables (a, b) are eliminated; curve coordinates (D, T)
        rows, loc = single_rows(n)
        sol = solve_linear([rows[3], rows[4]], [s, beta])          # E4, E5: constants n3..n6
        r3 = sp.together(rows[2].subs(sol))                          # E3: gives n2 = 2a+2 -> a
        asol = sp.solve(sp.numer(r3), a)
        assert len(asol) == 1
        sol[a] = sp.factor(asol[0])
        r2 = sp.together(rows[1].subs(sol))                          # E2: gives n1 = b
        bsol = sp.solve(sp.numer(r2), b)
        assert len(bsol) == 1
        sol[b] = sp.factor(bsol[0])
        x, y = D, T
        tpair = None
    else:
        rows, loc = single_rows(n)
        # E3, E4, E5 involve only n2..n6 (functions of a) and are linear in (T, s, beta)
        for k in (2, 3, 4):
            assert b not in rows[k].free_symbols and c not in rows[k].free_symbols
        sol = solve_linear([rows[2], rows[3], rows[4]], [T, s, beta])
        r2 = sp.together(rows[1].subs(sol))
        bsol = sp.solve(sp.numer(r2), b)
        assert len(bsol) == 1
        sol[b] = sp.factor(bsol[0])
        x, y = a, D
        tn, td = sp.fraction(sp.factor(sol[T]))
        tpair = (sp.Poly(tn, a, D), sp.Poly(td, a, D))
    P = sp.together(rows[0].subs(sol))
    Q = sp.together(rows[5].subs(sol))
    Pp, gP = primitive_in_c(P, x, y)
    Qp, gQ = primitive_in_c(Q, x, y)
    mom = [sp.factor(nj.subs(sol)) for nj in n]
    return dict(state=state, x=x, y=y, sol=sol, P=Pp, Q=Qp, contP=gP, contQ=gQ,
                mom=mom, tpair=tpair, rows=rows)


if __name__ == '__main__':
    for st in sys.argv[1:] or ['Ia', 'Ib', 'IIa']:
        d = derive(st)
        print(st, 'coords', d['x'], d['y'])
        print('  deg_c P, Q =', sp.Poly(d['P'].as_expr(), c).degree(), sp.Poly(d['Q'].as_expr(), c).degree())
        print('  bidegree P, Q at fixed c =', bidegree_fixed_c(d['P'], d['x'], d['y']),
              bidegree_fixed_c(d['Q'], d['x'], d['y']))
