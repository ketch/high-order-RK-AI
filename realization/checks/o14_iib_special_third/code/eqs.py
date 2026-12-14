"""Generic (ring-agnostic) evaluation of the II-beta source equations, own code.

The polynomials nu_1..nu_6, E_0..E_3 (primitive cubic), u_0..u_2 (primitive cofactor denominator),
the cofactor numerators of T, s, b and Delta are derived symbolically in model.py from the write-up and
cached as integer coefficient dictionaries in polys.json (built by build_polys()).
"""
import json
import os
from functools import reduce

HERE = os.path.dirname(os.path.abspath(__file__))
THETA = [None, 54, -675, 3300, -7425, 7722, -3003]


def build_polys(path=os.path.join(HERE, 'polys.json')):
    import sympy as sp
    from model import moments, high_linear_system, DELTA, k, X, D, T, s, b
    n = moments()
    M = high_linear_system(n)
    out = {}

    def dct(e, gens):
        P = sp.Poly(sp.expand(e), *gens)
        return [[list(m), int(cf)] for m, cf in zip(P.monoms(), P.coeffs())]
    for j in range(1, 7):
        out['n%d' % j] = dct(n[j], (k, X))
    E = sp.expand(M.det(method='berkowitz'))
    PE = sp.Poly(E, D)
    cont = reduce(sp.gcd, PE.all_coeffs())
    cont = sp.factor(cont)
    out['E_content'] = str(cont)
    for i in range(4):
        out['E%d' % i] = dct(sp.cancel(PE.coeff_monomial(D**i) / cont), (k, X))
    # Cramer for rows j=4..6 (M rows 1..3): columns T,s,b ; constant column moved to rhs.
    A = M[1:4, 0:3]
    rhs = -M[1:4, 3]
    U = sp.expand(A.det(method='berkowitz'))
    PU = sp.Poly(U, D)
    cu = sp.factor(reduce(sp.gcd, PU.all_coeffs()))
    out['u_content'] = str(cu)
    for i in range(3):
        out['u%d' % i] = dct(sp.cancel(PU.coeff_monomial(D**i) / cu), (k, X))
    for name, col in (('Tn', 0), ('sn', 1), ('bn', 2)):
        Ai = A.copy()
        Ai[:, col] = rhs
        num = sp.expand(Ai.det(method='berkowitz'))
        q = sp.cancel(num / cu)
        assert sp.denom(q) == 1
        out[name] = dct(q, (k, X, D))   # T = Tn/u etc. with the primitive u
    out['Delta'] = dct(DELTA, (k, X))
    with open(path, 'w') as f:
        json.dump(out, f)
    return out


_P = None


def P():
    global _P
    if _P is None:
        path = os.path.join(HERE, 'polys.json')
        if not os.path.exists(path):
            build_polys(path)
        with open(path) as f:
            _P = json.load(f)
    return _P


def evalpoly(terms, vals, one):
    """Evaluate sum cf * prod vals[i]^m[i] with cached powers."""
    cache = {}

    def pw(i, e):
        key = (i, e)
        if key not in cache:
            if e == 0:
                cache[key] = one
            elif e == 1:
                cache[key] = vals[i]
            else:
                cache[key] = pw(i, e // 2) * pw(i, e - e // 2)
        return cache[key]
    acc = one * 0
    mons = {}
    for m, cf in terms:
        t = None
        for i, e in enumerate(m):
            if e:
                t = pw(i, e) if t is None else t * pw(i, e)
        acc = acc + (one * cf if t is None else t * cf)
    return acc


def nvals(kk, XX, one):
    return [None] + [evalpoly(P()['n%d' % j], (kk, XX), one) for j in range(1, 7)]


def rows_chart(n, c, D, T, s, b, I=1, J=1, n0=None):
    """Six scalar rows in homogenized charts.
    plain: I=J=1.  di chart: D:=1, I=1/D, b:=b/D.  ti chart: T:=1, J=1/T, s:=s/T, b:=b/T.
        rho_j = j T n_{j-1} - ((j+2) J - s) n_j ,  rho_0 = sum theta_j c^j rho_j,
        row_j = j D rho_{j-1} - (j+1) I rho_j - b n_j      (j = 1..6),
    i.e. the original rows multiplied by I (resp. J).  n0 = sum theta_j c^j n_j."""
    if n0 is None:
        n0 = sum((THETA[j] * (c**j) * n[j] for j in range(1, 7)), 0 * n[1])
    nn = [n0] + list(n[1:])
    rho = [None] * 7
    for j in range(1, 7):
        rho[j] = j * T * nn[j - 1] - ((j + 2) * J - s) * nn[j]
    rho[0] = sum((THETA[j] * (c**j) * rho[j] for j in range(1, 7)), 0 * n[1])
    return [j * D * rho[j - 1] - (j + 1) * I * rho[j] - b * nn[j] for j in range(1, 7)]
