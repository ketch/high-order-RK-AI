"""Random test of the ball operations against rational arithmetic, with few bits so that the radii matter."""
import random, fixball as f
from fractions import Fraction as F
f.P = 30; f.ONE = f.R(1); rnd = random.Random(1); u = F(1, 2**30); bad = 0; n = 0
def rb(): m = rnd.randrange(-2**34, 2**34) >> rnd.randrange(20); r = rnd.randrange(2**rnd.randrange(1, 20)); return f.Ball(m, r), [F(m)*u+e*r*u for e in (-1, 0, 1)]+[F(m)*u+F(rnd.randrange(-999, 1000), 1000)*r*u]
def inside(b, x): return abs(x/u-b.m) <= b.r
for _ in range(60000):
    (a, A), (b, B) = rb(), rb()
    for x in A:
        for y in B:
            n += 3; bad += not inside(a+b, x+y); bad += not inside(a-b, x-y); bad += not inside(a*b, x*y)
            if not b.has0(): n += 1; bad += not inside(a/b, x/y); n += 1; bad += not inside(b.inv(), 1/y)
    if a.m > a.r:
        s = a.sqrt()
        for x in A: n += 1; lo, hi = max(0, s.m-s.r), s.m+s.r; bad += not (F(lo)**2 <= x/u/u <= F(hi)**2)
# gradients: quotient and product against exact derivatives
x, y = f.D(f.R(3), {0: f.R(1)}), f.D(f.R(2), {1: f.R(1)}); z = (x*x*y-5)/(x+y*y); ex = (F(13, 7), F(6*2*7-13, 49), F(9*7-13*4, 49)); assert inside(z.v, ex[0]) and inside(z.g[0], ex[1]) and inside(z.g[1], ex[2])
print('operations tested', n, 'wrong enclosures', bad); assert bad == 0
