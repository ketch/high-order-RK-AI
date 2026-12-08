"""Exact identities used in CHECK.md [X] (sympy), a test of the formulas in halves.py against them, and tests of ball.py."""
import random
from fractions import Fraction as Fr
from itertools import product
import sympy as sp
import ball, halves
from ball import B, Q
al, be, a, s, C, x, y, ka, v, h6, h9 = sp.symbols('alpha beta a s C x y kappa v h6 h9'); R_ = sp.Rational
g = 6*al*be-4*(al+be)+3
gen = dict(a32=be*(be-al)/(2*al*(1-2*al)), a42=(1-al)*(al+be-1-(2*be-1)**2)/(2*al*(be-al)*g), a43=(1-2*al)*(1-al)*(1-be)/(be*(be-al)*g),
           b2=(2*be-1)/(12*al*(be-al)*(1-al)), b3=(1-2*al)/(12*be*(be-al)*(1-be)), b4=g/(12*(1-al)*(1-be)), be=be)
spe = dict(a32=1/(8*al), a42=-1/(2*al), a43=sp.Integer(2), b2=sp.Integer(0), b3=R_(2, 3), b4=R_(1, 6), be=R_(1, 2))
random.seed(13)
def opening(o, generic):
    c = [0, al, o['be'], 1, 1]; A = sp.zeros(5, 5); A[1, 0] = al; A[2, 1] = o['a32']; A[2, 0] = c[2]-o['a32']; A[3, 1] = o['a42']; A[3, 2] = o['a43']; A[3, 0] = 1-o['a42']-o['a43']
    A[4, 1], A[4, 2], A[4, 3] = o['b2'], o['b3'], o['b4']; A[4, 0] = 1-o['b2']-o['b3']-o['b4']; Cm = sp.diag(*c); n = 0
    for k in range(5):
        for w in product('XY', repeat=k):
            u = sp.ones(5, 1); p = sp.Integer(1)
            for l in reversed(w): u = (A if l == 'X' else Cm)*u; p = sp.integrate(p, (s, 0, s)) if l == 'X' else sp.expand(s*p)
            assert sp.simplify(u[4]-p.subs(s, 1)) == 0, w; n += 1
    for _ in range(20):                                                     # the class Half uses the same numbers
        p, q, d = (Fr(random.randint(-300, 300)*2+1, 997) for _ in range(3)); q = q if generic else Fr(1, 2); H = halves.Half(Q(p*d), Q(q*d), Q(d), generic)
        for i in range(5):
            for j in range(i): e = sp.Rational(A[i, j].subs({al: R_(p.numerator, p.denominator), be: R_(q.numerator, q.denominator)})); e = Fr(int(e.p), int(e.q))*d; assert (H.A[i][j]-Q(e)).has0()
    return A, Cm, n
for name, o, G in (('general', gen, True), ('beta = 1/2', spe, False)): A, Cm, n = opening(o, G); print('opening', name, ': stage 5 has order 4 for all', n, 'words of length <= 4; class Half agrees')
one = sp.ones(5, 1); m = sp.simplify(A*Cm*one-Cm*Cm*one/2); n = sp.simplify(A*m); q4 = sp.simplify((A*Cm**4*one-Cm**5*one/5)[4])
print('left opening (a = 1): m =', list(m), ' A m =', list(n), ' (A c^4 - c^5/5)_5 =', q4); assert list(m[2:, 0]) == [0, 0, 0] and sp.simplify(n[3]+4*n[2]) == 0 and n[2] != 0 and n[4] == 0 and q4 == R_(1, 120)
I = lambda f: sp.integrate(sp.expand(f), (s, 0, s)); D = lambda f, p, k=1: sp.diff(f, s, k).subs(s, p); zero = lambda e: sp.simplify(sp.expand(e)) == 0
q = s*(s-C); Dq = sp.diff(q, s); n6 = lambda f: D(f, C)+(C-x)/x*D(f, 0)
assert zero(2*I((s-x)*q*Dq)-(s-x)*q**2+I(q**2)) and zero(2*I(q*Dq)-q**2) and zero(n6(q**2)) and zero(n6(sp.expand((s-x)*q*Dq)))
print('q = s(s-C): 2J((s-x)qq\') = (s-x)q^2 - Jq^2, 2J(qq\') = q^2, nu_6 kills q^2 and (s-x)qq\'')
part = lambda h: C*(C-h)/(C-(1+ka)*h); h7, h8 = part(h6), part(h9); f = sum(sp.Symbol('f%d' % k)*s**k for k in range(6))
n7 = lambda f: D(f, C)+ka*D(f, 0); n8 = lambda f: (C-h9)*D(f, C, 2)-h9*(ka*D(f, 0, 2)+v*D(f, 0)); n9 = lambda f: D(f, C, 2)+ka*D(f, 0, 2)+v*D(f, 0)
assert all(zero(n7(e)) for e in (I(q**2), (s-h7)*q**2, I((s-h6)*q*Dq), (s-h7)*(s-h6)*q*Dq)) and zero(n7((s-h6)*q*Dq)-C**2*(C-(1+ka)*h6))
assert zero(n8(I(q**2))) and zero(n8((s-h8)*q**2)) and zero(n8(q**2)-2*C**2*(C-(1+ka)*h9)) and zero(n7(q**2))
assert zero(n9(I(f))-n7(f)-v*f.subs(s, 0)) and zero(n9((s-h9)*f)-2*n7(f)-n8(f)-v*f.subs(s, 0))
print('right half: conditions for nu_7, nu_8 (nodes h_7, h_8), nu_9 J = nu_7 + v delta_0, nu_9 (s-h_9) = 2 nu_7 + nu_8 + v delta_0')
P0 = ball.P; ball.P = 40; ball.ONE = 1 << 40; cnt = 0
for _ in range(20000):
    m1, r1, m2, r2 = random.randint(-2**44, 2**44), random.choice([0, 1, random.randint(0, 2**30)]), random.randint(-2**44, 2**44) >> random.randint(0, 20), random.choice([0, 1, random.randint(0, 2**22)])
    for e1 in (-1, 0, 1):
        for e2 in (-1, 1):
            u, w = Fr(m1+e1*r1, 2**40), Fr(m2+e2*r2, 2**40)
            for op in (lambda p, q: p+q, lambda p, q: p-q, lambda p, q: p*q, lambda p, q: p/q):
                try: z = op(B(m1, r1), B(m2, r2))
                except ZeroDivisionError: assert abs(m2) <= r2; continue
                assert abs(op(u, w)*2**40-z.m) <= z.r; cnt += 1
ball.P = P0; ball.ONE = 1 << P0; print('ball arithmetic (40 bits):', cnt, 'random operations contain the exact result')
for M in ([[Q(1), Q(2)], [Q(2), Q(4)]], [[Q(1), Q(2)], [Q(2), B(4 << P0, 5)]]):
    try: ball.solve(M, [[Q(1)], [Q(1)]]); raise SystemExit('ERROR: singular system accepted')
    except ZeroDivisionError: pass
print('control: singular 2 x 2 systems are rejected')
