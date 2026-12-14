"""Coordinate degrees d_a, d_b from our own scale equations (check B), modulo p = 1000003.

For a source with plane coordinates (x, y) (I-alpha: (D, T); I-beta, II-alpha: (a, D)), fix x = x0
and compute R(y) = Res_c(P, Q) at the formal c-degrees (6, 7) by evaluation and interpolation.
Roots that are common to two generic x0 lie on curves y = const (guards); the others ("moving")
are the points of the curves Res_c(P, Q) = 0 over x0 that are not of the form y = const.
If the only such curve is the source curve C, the moving count is deg_y C = deg x = d_x.
Likewise with y fixed.  Usage: python3 degab_control.py Ia|Ib|IIa
"""
import pickle
import random
import sys
import sympy as sp
from degc_control_b import det_mod, interp_mod

p = 1000003


def load(state):
    d = pickle.load(open(f'../logs/scale_{state}.pkl', 'rb'))
    if state == 'Ia':
        x, y = sp.symbols('D T')
    else:
        x, y = sp.symbols('a D')
    c = sp.symbols('c')
    out = []
    for key in ('P', 'Q'):
        poly = sp.Poly(sp.sympify(d[key]), c, x, y)
        terms = {}
        for (i, j, k), co in poly.terms():
            co = sp.Rational(co)
            terms[(i, j, k)] = int(co.p) * pow(int(co.q), -1, p) % p
        out.append(terms)
    return out


def spec_c(terms, x0, y0, degc):
    v = [0] * (degc + 1)
    for (i, j, k), co in terms.items():
        v[i] = (v[i] + co * pow(x0, j, p) * pow(y0, k, p)) % p
    return v


def sylv(f, g):
    m, n = len(f) - 1, len(g) - 1
    fd, gd = f[::-1], g[::-1]
    N = m + n
    M = []
    for i in range(n):
        M.append([0] * i + fd + [0] * (N - m - 1 - i))
    for i in range(m):
        M.append([0] * i + gd + [0] * (N - n - 1 - i))
    return M


def run(Pt, Qt, fix_first, label):
    var = 1 if fix_first else 0  # which coordinate varies
    dvar = max(max(k if fix_first else j for (_, j, k) in Pt) * 7,
               0) + max(k if fix_first else j for (_, j, k) in Qt) * 6
    npts = dvar + 6
    xs = list(range(1, npts + 1))
    random.seed(11 + fix_first)
    Rs = []
    for _ in range(2):
        z0 = random.randrange(2, p)
        ys = []
        for t in xs:
            x0, y0 = (z0, t) if fix_first else (t, z0)
            ys.append(det_mod(sylv(spec_c(Pt, x0, y0, 6), spec_c(Qt, x0, y0, 7))))
        R = sp.Poly(interp_mod(xs, ys)[::-1], sp.Symbol('v'), modulus=p)
        Rs.append(R)
    fixed = sp.gcd(Rs[0], Rs[1])
    v = sp.Symbol('v')

    def sqf(P):
        return sp.quo(P, sp.gcd(P, P.diff(v)))
    for R in Rs:
        mov = sqf(R).degree() - sqf(sp.gcd(R, fixed)).degree()
        print(f'{label}: formal bound {dvar}, deg R = {R.degree()}, moving roots {mov}; moving factor '
              f'degrees {sorted(f.degree() for f, m in sp.quo(sqf(R), sqf(sp.gcd(R, fixed))).factor_list()[1])}')


def main(state):
    Pt, Qt = load(state)
    names = ('D', 'T') if state == 'Ia' else ('a', 'D')
    run(Pt, Qt, True, f'{state}: {names[0]} fixed, count in {names[1]} (expect d_{names[0]})')
    run(Pt, Qt, False, f'{state}: {names[1]} fixed, count in {names[0]} (expect d_{names[1]})')


if __name__ == '__main__':
    main(sys.argv[1])
