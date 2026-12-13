"""Common definitions for checker B of branch 2 (order 14, 24 stages, linear problems).

Everything here is rebuilt from the README definitions; nothing is imported from cgpt/.
Polynomials in local time t are coefficient lists in ascending degree starting at t^1
(index 0 <-> t^1) unless stated otherwise.
"""
import json
from fractions import Fraction
from math import factorial
import sympy as sp

# End polynomial K = t - 27 t^2 + ... + 429 t^7 (README Section 1)
KCOEF = [1, -27, 225, -825, 1485, -1287, 429]


def Bmono(i, j):
    """Pairing B(t^i, t'^j) = int_0^1 t^i (1-t)^j dt = i! j! / (i+j+1)!"""
    return sp.Rational(factorial(i) * factorial(j), factorial(i + j + 1))


def pair(f, g):
    """B(f,g) for f,g dicts {degree: coeff} (f in local time, g in reflected time)."""
    return sp.expand(sum(a * b * Bmono(i, j) for i, a in f.items() for j, b in g.items()))


def tolist(p, t, lo=1, hi=7):
    """sympy poly expr in t -> list of coefficients of t^lo..t^hi"""
    P = sp.Poly(sp.expand(p), t)
    d = dict((m[0], c) for m, c in zip(P.monoms(), P.coeffs()))
    for e in d:
        if e < lo or e > hi:
            raise ValueError("degree %d outside %d..%d" % (e, lo, hi))
    return [d.get(e, 0) for e in range(lo, hi + 1)]


def J(p, t):
    """integral from 0 to t"""
    return sp.integrate(p, (t, 0, t))


def Q2cols(f, t):
    """the six columns f, t f, t^2 f, J f, t J f, J^2 f"""
    Jf = J(f, t)
    return [f, t * f, t**2 * f, Jf, t * Jf, J(Jf, t)]


def signed_normal(cols, t, nrows=7):
    """signed maximal minors M_j (delete coefficient row j, sign (-1)^(j-1)) of the
    nrows x len(cols) coefficient matrix (rows = powers t^1..t^nrows)."""
    A = sp.Matrix([tolist(c, t, 1, nrows) for c in cols]).T  # nrows x ncols
    M = []
    for j in range(nrows):
        sub = A[[r for r in range(nrows) if r != j], :]
        M.append(sp.expand((-1) ** j * sub.det(method='bareiss')))
    return M


class Circuit:
    """Evaluator for the JSON circuits (input / constant leaves, add, multiply, determinant)."""

    def __init__(self, nodes):
        self.nodes = nodes

    def eval(self, inputs, mod=None):
        vals = []
        for n in self.nodes:
            op = n[0]
            if op == 'constant':
                v = Fraction(n[1])
            elif op == 'input':
                v = inputs[n[1]]
            elif op == 'add':
                v = sum((vals[i] for i in n[1:]), Fraction(0))
            elif op == 'multiply':
                v = Fraction(1)
                for i in n[1:]:
                    v = v * vals[i]
            elif op == 'determinant':
                rows = [[vals[i] for i in r] for r in n[1:]]
                v = det_frac(rows)
            else:
                raise ValueError(op)
            vals.append(v)
        return vals


def det_frac(rows):
    n = len(rows)
    A = [list(map(Fraction, r)) for r in rows]
    det = Fraction(1)
    for c in range(n):
        p = None
        for r in range(c, n):
            if A[r][c] != 0:
                p = r
                break
        if p is None:
            return Fraction(0)
        if p != c:
            A[c], A[p] = A[p], A[c]
            det = -det
        det *= A[c][c]
        for r in range(c + 1, n):
            if A[r][c] != 0:
                fac = A[r][c] / A[c][c]
                for cc in range(c, n):
                    A[r][cc] -= fac * A[c][cc]
    return det
