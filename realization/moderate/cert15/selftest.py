"""Tests of arith.py against exact fractions, and of the derivatives of equations.py. python3 -B selftest.py"""
import random
from arith import *
from equations import equations
from build import J, pmul
Q = Fraction; rn = random.Random(5); one = 1 << P; lo = lambda x: Q(x.lo, one); hi = lambda x: Q(x.hi, one); n = 0
def rnd(): a = Q(rn.randint(-10 ** 9, 10 ** 9), rn.randint(1, 10 ** rn.randint(0, 12))); r = Q(rn.randint(0, 99), 10 ** rn.randint(1, 250)); return a, r
for _ in range(20000):
    (a, r), (b, s) = rnd(), rnd(); X = I(I.of(a - r).lo, I.of(a + r).hi); Y = I(I.of(b - s).lo, I.of(b + s).hi); x = a + r * rn.choice([-1, 1, Q(1, 3)]); y = b + s * rn.choice([-1, 1, Q(-1, 7)])
    for Z, z in ((X + Y, x + y), (X - Y, x - y), (X * Y, x * y), (X * a, x * a), (a - X, a - x)) + (((X / Y, x / y), (b / Y, b / y)) if not Y.has0() else ()):
        assert lo(Z) <= z <= hi(Z); n += 1
    assert hi(X + Y) - lo(X + Y) <= 2 * r + 2 * s + Q(8, one)
print('interval operations that contain the exact result:', n)
v = [Q(rn.randint(-99, 99), 37) for _ in range(20)]; E = equations([D(x, [Q(int(i == j)) for j in range(20)]) for i, x in enumerate(v)])[0]; h = Q(1, 10 ** 40); worst = 0
for j in range(20):
    p = list(v); p[j] += h; m = list(v); m[j] -= h; a, b = equations(p)[0], equations(m)[0]; worst = max([worst] + [abs((x - y) / (2 * h) - e.g[j]) for x, y, e in zip(a, b, E)])
print('derivatives of the 20 equations: largest difference from difference quotients with step 1e-40: %.1e' % float(worst)); assert worst < Q(1, 10 ** 60)
q = pmul([0, 1, -1], pmul([-1, 2], [1, -7, 7])); assert sum(q) == 0 and all(sum(Q(c, k + i + 1) for k, c in enumerate(q)) == 0 for i in range(3)); print('q of Section 3: q(1) = 0, orthogonal to 1, t, t^2')
