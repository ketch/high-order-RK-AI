"""Tests of ball.py and of identities used in CHECK.md."""
import random
from fractions import Fraction as Fr
from math import factorial
from ball import *
from ball import solve
random.seed(5); n = 0
def ball(scale=40):
    m = random.randrange(-1 << P+scale, 1 << P+scale) >> random.randrange(0, P); r = random.randrange(0, 1 << random.randrange(1, P)); f = Fr(random.randrange(-1000, 1001), 1000)
    return B(m, r), (Fr(m)+f*r)/ONE                                          # ball and a rational point in it
inside = lambda b, x: abs(x*ONE-b.m) <= b.r
for _ in range(60000):
    (a, x), (b, y) = ball(), ball(); assert inside(a+b, x+y) and inside(a-b, x-y) and inside(a*b, x*y); n += 3
    if not b.has0(): assert inside(a/b, x/y); n += 1
print(n, 'random ball operations contain the rational result')
X = variables([Q(Fr(3, 7)), Q(Fr(-5, 3))]); f = (X[0]*X[1]+2)/(X[1]-X[0]*X[0]); x, y = Fr(3, 7), Fr(-5, 3); q = y-x*x
assert inside(f.v, (x*y+2)/q) and inside(f.g[0], y/q+2*x*(x*y+2)/q**2) and inside(f.g[1], x/q-(x*y+2)/q**2); print('gradient of a rational function: correct')
for M in ([[1, 2], [2, 4]], [[Fr(1, 3), Fr(2, 3)], [1, 2]]):
    try: solve([[Q(v) for v in r] for r in M], [[Q(1)], [Q(1)]]); raise SystemExit('singular matrix accepted')
    except ZeroDivisionError: print('singular matrix rejected')
p = [Fr((-1)**(7+k)*factorial(7+k), factorial(k)**2*factorial(7-k)) for k in range(8)]; K = [k*a for k, a in enumerate(p)]
print('<K t^j>, j = 0..7:', *[sum(a/(k+j+1) for k, a in enumerate(K)) for j in range(8)], ' K(1) =', sum(K))
from sympy import symbols, integrate, expand, solve as so, factor
t, a, x, s, k, c1, c2 = symbols('t a x s k c1 c2'); I = lambda g: expand(integrate(expand(g), t)); out = []
for g in (t**3, t**4):
    f = c1*t+c2*t**2+g; w = so([f.subs(t, a), I(f).subs(t, a)], [c1, c2], dict=True)[0]; f = f.subs(w); out.append(I(I(f)).subs(t, x)-s*I(I(f)).subs(t, a)-k*I(f).subs(t, x))
r = so(out, [s, k], dict=True)[0]; print('left stages 6, 7: k6 =', factor(r[k]), ' s7 =', factor(r[s]))
