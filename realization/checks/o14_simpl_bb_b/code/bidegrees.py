"""Bidegrees of the scale equations, moment vectors and T pairs; arithmetic of claim 3 (check B).

Usage: python3 bidegrees.py [Ia|Ib|IIa|rows]
"""
import sys
import sympy as sp
from sources import (D, T, c, a, ialpha, cofactor_source, primitive_in_c, bideg, rows_check)


def lcm_den(exprs, gens):
    dens = [sp.denom(sp.together(e)) for e in exprs]
    L = sp.Poly(1, *gens)
    for d in dens:
        L = sp.lcm(L, sp.Poly(sp.expand(d), *gens))
    return L.as_expr()


def moment_vector(nlist, gens):
    """[n_1 : ... : n_6] cleared to a primitive polynomial vector; returns bidegree and the
    cleared vector."""
    L = lcm_den(nlist, gens)
    vec = [sp.expand(sp.cancel(x * L)) for x in nlist]
    g = sp.Poly(vec[0], *gens)
    for v in vec[1:]:
        g = sp.gcd(g, sp.Poly(v, *gens))
    vec = [sp.expand(sp.cancel(v / g.as_expr())) for v in vec]
    bd = (max(sp.Poly(v, gens[0]).degree() for v in vec),
          max(sp.Poly(v, gens[1]).degree() for v in vec))
    return bd, vec, sp.factor(L), sp.factor(g.as_expr())


def report(name, P, Q, nvec, gens, Tpair, control):
    x, y = gens
    Pp, Pcont = primitive_in_c(P, gens)
    Qp, Qcont = primitive_in_c(Q, gens)
    out = {}
    out['P'] = (sp.Poly(Pp.as_expr(), c).degree(), bideg(Pp, x, y))
    out['Q'] = (sp.Poly(Qp.as_expr(), c).degree(), bideg(Qp, x, y))
    print(f'{name}: P: c-degree {out["P"][0]}, bidegree in {gens} {out["P"][1]}, removed content {Pcont}')
    print(f'{name}: Q: c-degree {out["Q"][0]}, bidegree in {gens} {out["Q"][1]}, removed content {Qcont}')
    bd, vec, L, g = moment_vector(nvec, gens)
    print(f'{name}: moment vector [n_1..n_6]: cleared by {L}, content {g}; bidegree {bd}')
    out['mom'] = bd
    if Tpair is not None:
        num, den = Tpair
        bdT = (max(sp.Poly(num, x).degree(), sp.Poly(den, x).degree()),
               max(sp.Poly(num, y).degree(), sp.Poly(den, y).degree()))
        print(f'{name}: T = t/e with (t, e) of bidegree {bdT}; gcd(t, e) = {sp.gcd(num, den)}')
        out['T'] = bdT
    # positive control: a recorded place (p, x0, y0, c0) must be a common zero of P, Q mod p
    p, x0, y0, c0 = control
    for lab, poly in (('P', Pp), ('Q', Qp)):
        val = sp.Poly(poly.as_expr(), c, x, y).eval({c: c0, x: x0, y: y0}) % p
        print(f'{name}: control {lab}({x}={x0}, {y}={y0}, c={c0}) mod {p} = {val}')
        out['ctrl' + lab] = val
    # negative control: perturb c
    val = sp.Poly(Pp.as_expr(), c, x, y).eval({c: c0 + 1, x: x0, y: y0}) % p
    print(f'{name}: negative control P at c0+1 mod {p} = {val}')
    return out, Pp, Qp


def main(which):
    if which == 'rows':
        print('moment rows derived from the scalar condition:', rows_check())
        return
    if which == 'Ia':
        r = ialpha()
        print('I-alpha s, beta:', r['sb'])
        print('I-alpha n_2 =', r['n'][2], '; n_1 =', r['n'][1])
        out, Pp, Qp = report('Ia', r['P'], r['Q'], r['n'][1:], (D, T), None, (1009, 2, 802, 320))
        # moment bidegree after clearing D^2 T^2 only (as in the source)
        cleared = [sp.cancel(x * D**2 * T**2) for x in r['n'][1:]]
        ok = all(sp.denom(sp.together(x)) .is_number for x in cleared)
        print('Ia: D^2 T^2 n_j polynomial for all j:', ok,
              '; bidegree', (max(sp.Poly(sp.numer(sp.together(x)), D).degree() for x in cleared),
                             max(sp.Poly(sp.numer(sp.together(x)), T).degree() for x in cleared)))
    else:
        r = cofactor_source(which)
        print(which, 'cofactor content removed:', r['content'])
        tt, s0, b0, e = r['cof']
        for lab, v in zip(('t', 's0', 'b0', 'e'), r['cof']):
            print(which, lab, 'bidegree (a, D):', (sp.Poly(v, a).degree(), sp.Poly(v, D).degree()))
        ctrl = {'Ib': (1009, 3, 28, 559), 'IIa': (1009, 3, 33, 440)}[which]
        out, Pp, Qp = report(which, r['P'], r['Q'], r['n'][1:], (a, D), (tt, e), ctrl)
    import pickle
    with open(f'../logs/scale_{which}.pkl', 'wb') as fh:
        pickle.dump({'P': str(Pp.as_expr()), 'Q': str(Qp.as_expr())}, fh)


if __name__ == '__main__':
    main(sys.argv[1])
