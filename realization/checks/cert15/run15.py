"""Certificate: zero of the equations, construction with balls, comparison with the decimal file of cert15"""
import sys
from fractions import Fraction as Q
from collections import Counter
from numbers15 import Ball, sqrt_ball, ONE, P
from zero15 import zero
from construct15 import build, PAR, Rec
from treetest import read

z = zero()
rows, b, rec, (S, L, rho, eps) = build(Ball, sqrt_ball(21), z, PAR)
print("stages", len(rows))
print("numbers proved to be nonzero:", len(rec.nonzero), "; smallest:")
for v, l in sorted(rec.nonzero)[:8]:
    print(f"   {v:.3e}  {l}")
print("identities that hold by the proof:", len(rec.zeros), "; all balls contain 0; largest |m|+r:", max(v for v, l in rec.zeros))
f = lambda xs: " ".join(f"{float(x):.5g}" for x in xs)
print("nodes, first part:", f(S.c)); print("valuations:", S.v)
print("nodes 1-s, second part:", f([1 - x for x in reversed(L.c)]))
print("rho reversed:", f([rho[i] for i in range(12, -1, -1)]))
print("null row reversed:", f([eps[i] for i in range(12, -1, -1)]))
print("largest radius of a coefficient:", max(float(Q(x.r, ONE)) for r in rows + [b] for x in r.values()))
A, bb = read("../../moderate/cert15/erk15_30_cert.txt")  # erk15_30_cert.txt removed 2026-12-12; see realization/cleanup/METHODS.md
big = 0
for R, D in zip(rows + [b], A + [bb]):
    for j in range(30):
        x = R.get(j, Ball(0))
        dist = (abs(Q(x.m, ONE) - D[j]) + Q(x.r, ONE))
        big = max(big, dist)
print("every coefficient is within", float(big), "of erk15_30_cert.txt")
print("max |a|", max(x.up() for r in rows for x in r.values()), " max |b|", max(x.up() for x in b.values()))
# order 16: some conditions with balls
of = Ball.of
app = lambda v: [sum((x * v[j] for j, x in r.items()), of(0)) for r in rows]
dot = lambda v: sum((x * v[j] for j, x in b.items()), of(0))
one = [of(1)] * 30
c = app(one)
v = one
for k in range(15):
    v = [x * y for x, y in zip(v, c)]
t = dot(v) * 16 - 1
print("quadrature condition of order 16: 16 b c^15 - 1 =", float(t), "proved nonzero:", not t.has0())
v, g = one, 1
for k in range(1, 16):
    v = app(v); g *= k + 1
    t = dot(v) * g - 1
    if k + 1 >= 14:
        print(f"tall tree of order {k+1}: {float(t):.3e}, contains 0: {t.has0()}")
