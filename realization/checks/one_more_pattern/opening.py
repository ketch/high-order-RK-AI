"""Exact checks (sympy): the five-stage opening, and random tests of ivl.py against rational arithmetic.   python3 opening.py"""
import itertools, random, sympy as sp
from fractions import Fraction as Fr
from ivl import *
c, d, t = sp.symbols('c d t'); h = sp.Rational(1, 2)          # d = c_2
A = sp.zeros(5, 5); A[1, 0] = d; A[2, 1] = c**2/(8*d); A[2, 0] = c/2-A[2, 1]; A[3, 1] = -c**2/(2*d); A[3, 2] = 2*c; A[3, 0] = -c-A[3, 1]; A[4, 0] = c/6; A[4, 2] = 2*c/3; A[4, 3] = c/6
one = sp.ones(5, 1); C = sp.diag(0, d, c/2, c, c); assert sp.simplify(A*one-C*one) == sp.zeros(5, 1)
def words(A, L, only=None):
    n = 0
    for k in range(L+1):
        for w in itertools.product('XY', repeat=k):
            v, f = one, sp.Integer(1)
            for l in reversed(w): v, f = ((A*v).applyfunc(sp.expand), sp.integrate(f, t)) if l == 'X' else ((C*v).applyfunc(sp.expand), sp.expand(t*f))
            assert v[0] == f.subs(t, 0)
            if sp.simplify(v[4]-f.subs(t, c)) != 0: n += 1
    return n
print('words of length <= 4 with (w 1)_5 != w^(c):', words(A, 4), '; length <= 5 (control, must be > 0):', words(A, 5))
m = (A*C*one-C*C*one/2).applyfunc(sp.simplify); print('mu_2 1 =', list(m)); assert m[0] == m[2] == m[3] == m[4] == 0 and sp.simplify(m[1]+d**2/2) == 0
f = t*(t-c)*(t-c/2); assert sp.expand(sp.integrate(f, t)-t**2*(t-c)**2/4) == 0
random.seed(1); k = 0
for _ in range(20000):
    def ri(): a, b = sorted(random.randint(-10**6, 10**6)*(ONE >> random.randint(10, 60))+random.randint(-9, 9) for _ in range(2)); b = random.choice([a, a+random.randint(0, 1 << random.randint(1, P)), b]); return I(a, b)
    x, y = ri(), ri(); u, v = (Fr(random.choice([q.lo, q.hi, random.randint(q.lo, q.hi)]), ONE) for q in (x, y))
    for z, w in ((x+y, u+v), (x-y, u-v), (x*y, u*v))+(() if y.has0() else ((x/y, u/v),)): assert Fr(z.lo, ONE) <= w <= Fr(z.hi, ONE); k += 1
print('interval operations tested:', k)
