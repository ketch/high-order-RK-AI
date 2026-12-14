"""Positive control for claim 2 on I-beta and II-alpha (check B), modulo p = 1000003.

At fixed scales c0, compute R(a) = Res_D(P_c0, Q_c0) at the formal D-degrees (6, 9) by evaluation
at many a and interpolation; deg R <= 13*9 + 6*18 = 225 by the bidegrees.  Roots of R that do not
depend on c0 are fixed special points; the remaining (moving) roots are counted.  Expect the moving
count to equal deg c = 72 (FINDINGS 240, exact), if the D-coordinates of the moving points are distinct.

Usage: python3 degc_control_b.py Ib|IIa
"""
import pickle
import random
import sys
import sympy as sp

p = 1000003
a, D, c = sp.symbols('a D c')


def load(state):
    d = pickle.load(open(f'../logs/scale_{state}.pkl', 'rb'))
    out = []
    for key in ('P', 'Q'):
        poly = sp.Poly(sp.sympify(d[key]), c, a, D)
        terms = {}
        for (i, j, k), co in poly.terms():
            co = sp.Rational(co)
            terms[(i, j, k)] = int(co.p) * pow(int(co.q), -1, p) % p
        out.append(terms)
    return out


def spec(terms, c0, a0, degD):
    v = [0] * (degD + 1)
    for (i, j, k), co in terms.items():
        v[k] = (v[k] + co * pow(c0, i, p) * pow(a0, j, p)) % p
    return v  # ascending in D


def det_mod(M):
    M = [r[:] for r in M]
    n = len(M)
    det = 1
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] % p), None)
        if piv is None:
            return 0
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = -det
        det = det * M[col][col] % p
        inv = pow(M[col][col], -1, p)
        for r in range(col + 1, n):
            f = M[r][col] * inv % p
            if f:
                for k in range(col, n):
                    M[r][k] = (M[r][k] - f * M[col][k]) % p
    return det % p


def sylvester(f, g):
    m, n = len(f) - 1, len(g) - 1
    fd, gd = f[::-1], g[::-1]
    N = m + n
    M = []
    for i in range(n):
        M.append([0] * i + fd + [0] * (N - m - 1 - i))
    for i in range(m):
        M.append([0] * i + gd + [0] * (N - n - 1 - i))
    return M


def interp_mod(xs, ys):
    """Newton interpolation mod p; returns ascending coefficients."""
    n = len(xs)
    coef = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) * pow(xs[i] - xs[i - j], -1, p) % p
    poly = [0] * n
    for i in range(n - 1, -1, -1):
        # poly = poly * (x - xs[i]) + coef[i]
        new = [0] * n
        for k in range(n - 1):
            new[k + 1] = (new[k + 1] + poly[k]) % p
        for k in range(n):
            new[k] = (new[k] - xs[i] * poly[k]) % p
        new[0] = (new[0] + coef[i]) % p
        poly = new
    return poly


def main(state):
    Pt, Qt = load(state)
    degD = (max(k for (_, _, k) in Pt), max(k for (_, _, k) in Qt))
    assert degD == (6, 9), degD
    random.seed(7)
    Rs = []
    npts = 240
    xs = list(range(1, npts + 1))
    for trial in range(2):
        c0 = random.randrange(2, p)
        ys = [det_mod(sylvester(spec(Pt, c0, x, 6), spec(Qt, c0, x, 9))) for x in xs]
        R = sp.Poly(interp_mod(xs, ys)[::-1], a, modulus=p)
        # recheck at extra points
        for x in (500, 777, 1234):
            assert R.eval(x) % p == det_mod(sylvester(spec(Pt, c0, x, 6), spec(Qt, c0, x, 9)))
        Rs.append(R)
        print(f'{state}: c0={c0}: deg_a Res_D(P_c0, Q_c0) = {R.degree()} (bound 225)')
    fixed = sp.gcd(Rs[0], Rs[1])

    def sqf(P):
        return sp.quo(P, sp.gcd(P, P.diff(a)))
    for i, R in enumerate(Rs):
        mov = sqf(R).degree() - sqf(sp.gcd(R, fixed)).degree()
        print(f'{state}: trial {i}: squarefree degree {sqf(R).degree()}, fixed (common to both '
              f'scales) squarefree degree {sqf(sp.gcd(R, fixed)).degree()}, moving roots {mov}')
        print(f'   moving part factor degrees: '
              f'{sorted(f.degree() for f, m in sp.quo(sqf(R), sqf(sp.gcd(R, fixed))).factor_list()[1])}')
    print(f'{state}: fixed part with multiplicity: degree {fixed.degree()}; factors '
          f'{sorted((f.degree(), m) for f, m in fixed.factor_list()[1])}')


if __name__ == '__main__':
    main(sys.argv[1])
