"""Exact check (sympy, over Q) that with b = d(I-C) every b-condition of the linear problems of order 7 with 6 stages
equals (d-condition of w) - (d-condition of Cw), for generic A, c, d (so also after any node substitution).
This justifies the option 'dropb' of gen7.py: dropping the b-conditions does not change the ideal."""
import sympy as sp
from gen7 import words_upto, degw, Qpoly, integ

p, n = 7, 6
A = [[sp.Symbol(f'a{i+1}_{j+1}') if j < i else 0 for j in range(n)] for i in range(n)]
c = sp.symbols(f'c1:{n+1}')
d = sp.symbols(f'd1:{n+1}')


def col(w):
    v = [sp.Integer(1)] * n
    for x in reversed(w):
        v = [c[i] * v[i] for i in range(n)] if x == 'C' else [sum(A[i][j] * v[j] for j in range(i)) for i in range(n)]
    return v


def dcond(w):
    v = col(w)
    return sum(d[i] * v[i] for i in range(n)) - sp.Rational(str(integ(Qpoly(w))))


bad = 0
cnt = 0
for w in words_upto(p - 2):
    v = col(w)
    bcond = sum(d[i] * (1 - c[i]) * v[i] for i in range(n)) - sp.Rational(str(integ(Qpoly(w), True)))
    diff = sp.expand(bcond - (dcond(w) - dcond(('C',) + w)))
    cnt += 1
    bad += diff != 0
print(f'{cnt} b-conditions checked, {bad} not equal to the difference of two d-conditions')
