"""Why did exact.cpp skip a fibre? For each fraction a0, report deg_D C(a0,D) and whether it is squarefree, from the
round-5 integer table (forms[0] = C; terms 'i j num den' for a^i D^j).
usage: python3 skip_reasons.py TABLE a0 [a0 ...]
"""
import sys
from fractions import Fraction
import sympy as sp

L = open(sys.argv[1]).read().split('\n')
n = int(L[0])
terms = [tuple(int(x) for x in L[1 + k].split()) for k in range(n)]
Dv = sp.Symbol('D')
for s in sys.argv[2:]:
    a0 = Fraction(s)
    co = {}
    for i, j, nu, de in terms:
        co[j] = co.get(j, Fraction(0)) + Fraction(nu, de) * a0 ** i
    poly = sp.Poly(sum(sp.Rational(c.numerator, c.denominator) * Dv ** j for j, c in co.items()), Dv)
    g = sp.gcd(poly, poly.diff(Dv))
    print('a0 =', s, ': deg_D C(a0,D) =', poly.degree(), 'of', max(co), '; deg gcd(C, C_D) =', g.degree(), flush=True)
