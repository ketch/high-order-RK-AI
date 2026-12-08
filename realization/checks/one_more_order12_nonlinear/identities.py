"""Exact identities used in CHECK.md [X], and a random test of ball.py against rational arithmetic."""
import random
from fractions import Fraction as Fr
from itertools import product
import sympy as sp
import ball
from ball import B, Q
al, be, a, s, d, x = sp.symbols('alpha beta a s d x')
g = 6*al*be-4*(al+be)+3
gen = dict(a32=be*(be-al)/(2*al*(1-2*al)), a42=(1-al)*(al+be-1-(2*be-1)**2)/(2*al*(be-al)*g), a43=(1-2*al)*(1-al)*(1-be)/(be*(be-al)*g),
           b2=(2*be-1)/(12*al*(be-al)*(1-al)), b3=(1-2*al)/(12*be*(be-al)*(1-be)), b4=g/(12*(1-al)*(1-be)), b_=be)
H = sp.Rational(1, 2)
spe = dict(a32=1/(8*al), a42=-1/(2*al), a43=sp.Integer(2), b2=sp.Integer(0), b3=sp.Rational(2, 3), b4=sp.Rational(1, 6), b_=H)
def opening(o):
    c = [0, al, o['b_'], 1, 1]
    A = sp.zeros(5, 5); A[1, 0] = al; A[2, 1] = o['a32']; A[2, 0] = c[2]-o['a32']; A[3, 1] = o['a42']; A[3, 2] = o['a43']; A[3, 0] = 1-o['a42']-o['a43']
    A[4, 1], A[4, 2], A[4, 3] = o['b2'], o['b3'], o['b4']; A[4, 0] = 1-o['b2']-o['b3']-o['b4']; C = sp.diag(*c); n = 0
    for k in range(5):
        for w in product('XY', repeat=k):
            v = sp.ones(5, 1); p = sp.Integer(1)
            for l in reversed(w):
                v = (A if l == 'X' else C)*v; p = sp.integrate(p, (s, 0, s)) if l == 'X' else sp.expand(s*p)
            assert sp.simplify(v[4]-p.subs(s, 1)) == 0, w; n += 1
    return A, C, n
for name, o in (('general', gen), ('beta = 1/2', spe)):
    A, C, n = opening(o); print('opening', name, ': stage 5 has order 4 for all', n, 'words of length <= 4')
one = sp.ones(5, 1); m = sp.simplify(A*C*one-C*C*one/2); n = sp.simplify(A*m); print('left opening (a = 1): m =', list(m), ' A m =', list(n)); q4 = sp.simplify((A*C**4*one-C**5*one/5)[4]); print('  (A c^4 - c^5/5)_5 =', q4)
assert list(m[2:, 0]) == [0, 0, 0] and sp.simplify(n[3]+4*n[2]) == 0 and n[4] == 0 and q4 == sp.Rational(1, 120)
q = s*(s-d); Dq = sp.diff(q, s); I = lambda f: sp.integrate(sp.expand(f), (s, 0, s))
assert sp.expand(s**2*q*Dq-(2*s*q**2+d*s*q*Dq-d*q**2)) == 0
assert sp.expand(2*I((s-x)*q*Dq)-(s-x)*q**2+I(q**2)) == 0 and sp.expand(2*I(q*Dq)-q**2) == 0
nu = lambda f: sp.diff(f, s).subs(s, d)+(d-x)/x*sp.diff(f, s).subs(s, 0)
assert sp.simplify(nu(q**2)) == 0 == sp.simplify(nu(sp.expand((s-x)*q*Dq)))
P6 = sp.expand(sp.legendre(6, 2*s-1)); L = sp.Poly(sp.diff(P6, s), s).all_coeffs()[::-1]
import halves
assert [Q(int(v)).m for v in L] == [v.m for v in halves.LEG] and all(sp.integrate(sp.expand(s**k*s*sp.diff(P6, s)), (s, 0, 1)) == 1 for k in range(6))
print('identities for q, nu_6 and int u t L = u(1) (deg u <= 5): verified')
random.seed(1); P0 = ball.P; ball.P = 40; ball.ONE = 1 << 40; cnt = 0
for _ in range(60000):
    m1, r1, m2, r2 = random.randint(-2**44, 2**44), random.choice([0, 1, random.randint(0, 2**30)]), random.randint(-2**44, 2**44) >> random.randint(0, 20), random.choice([0, 1, random.randint(0, 2**22)])
    for e1 in (-1, 0, 1):
        for e2 in (-1, 1):
            u, v = Fr(m1+e1*r1, 2**40), Fr(m2+e2*r2, 2**40)
            for op in '+-*/':
                if op == '/' and abs(m2) <= r2: continue
                f = {'+': lambda p, q: p+q, '-': lambda p, q: p-q, '*': lambda p, q: p*q, '/': lambda p, q: p/q}[op]
                z = f(B(m1, r1), B(m2, r2)); assert abs(f(u, v)*2**40-z.m) <= z.r, (op, m1, r1, m2, r2); cnt += 1
print('ball arithmetic (40 bits):', cnt, 'random operations at the ends of the balls contain the exact result')
ball.P = P0; ball.ONE = 1 << P0
for M in ([[Q(1), Q(2)], [Q(2), Q(4)]], [[Q(1), Q(2)], [Q(2), B(4 << P0, 5)]]):      # controls: singular matrix, and a matrix ball that contains one
    try: ball.solve(M, [[Q(1)], [Q(1)]]); raise SystemExit('ERROR: singular system accepted')
    except ZeroDivisionError: pass
print('control: singular 2 x 2 systems are rejected')
