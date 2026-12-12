"""Own polynomial helpers for the check of README Sections 6-9 (not the author's code).
Polynomials in t are dicts {exponent: coefficient} with sympy coefficients."""
import sympy as S
from math import factorial as fa

def clean(p):
    return {i: S.simplify(c) for i, c in p.items() if S.simplify(c) != 0}

def add(*ps):
    r = {}
    for p in ps:
        for i, c in p.items():
            r[i] = r.get(i, 0) + c
    return {i: c for i, c in r.items() if c != 0}

def scal(a, p):
    return {i: a*c for i, c in p.items()}

def T(p, k=1):          # multiply by t^k
    return {i+k: c for i, c in p.items()}

def J(p):               # integral from 0
    return {i+1: c/S.Integer(i+1) for i, c in p.items()}

def mul(p, q):
    r = {}
    for i, a in p.items():
        for j, b in q.items():
            r[i+j] = r.get(i+j, 0) + a*b
    return r

def lin(c):             # t - c
    return {1: S.Integer(1), 0: -c}

def B(p, q):            # pairing int_0^1 p(t) q(1-t) dt
    return sum(a*b*S.Rational(fa(i)*fa(j), fa(i+j+1)) for i, a in p.items() for j, b in q.items())

def mono(j):
    return {j: S.Integer(1)}

def deriv(p):
    return {i-1: i*c for i, c in p.items() if i > 0}

def ev(p, x):
    return sum(c*x**i for i, c in p.items())

def coeffs(p, lo, hi):
    return [p.get(i, 0) for i in range(lo, hi+1)]

K = {1: 1, 2: -27, 3: 225, 4: -825, 5: 1485, 6: -1287, 7: 429}
K = {i: S.Integer(c) for i, c in K.items()}
