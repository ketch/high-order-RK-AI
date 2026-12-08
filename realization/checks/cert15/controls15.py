"""Negative controls for construct15.py / run15.py"""
import random
from fractions import Fraction as Q
from numbers15 import Ball, sqrt_ball
from zero15 import zero, equations
import construct15 as C
import treetest

z = zero()
s21 = sqrt_ball(21)


def attempt(label, z=z, s21=s21, par=C.PAR):
    try:
        C.build(Ball, s21, z, par)
        print(label, "-> PASSES")
    except ArithmeticError as e:
        print(label, "-> stops:", e)


attempt("unchanged")
for i, n in enumerate("d w m1 m2 m3 X2 X3 X4".split()):
    y = list(z); y[i] = y[i] + Q(1, 10 ** 30)
    attempt(f"{n} + 1e-30", z=y)
attempt("sqrt 21 -> sqrt 21 + 1e-30", s21=s21 + Q(1, 10 ** 30))
attempt("-sqrt 21 (the conjugate method is also allowed)", s21=-s21)
attempt("s1 = 1 (a node in use)", par=dict(C.PAR, s1=Q(1)))
attempt("another free parameter X1 = 1/5", par=dict(C.PAR, X1=Q(1, 5)))
# equations on their own: every unknown matters
c = lambda n, d: Ball.of(Q(n, d))
assert all(Ball.of(e).has0() for e in equations(z, c))
for i in range(20):
    y = list(z); y[i] = y[i] + Q(1, 10 ** 30)
    assert any(not Ball.of(e).has0() for e in equations(y, c))
print("equations: all 20 balls contain 0 at the zero; after a change of any unknown by 1e-30 at least one does not")

# null row of order 5 only: exact, over F_131
p = 131
from prime15 import F, unknowns
x = unknowns([91, 78, 120, 27, 4, 53, 18, 110])
root = next(r for r in range(p) if r * r % p == 21)
orig = C.second_part


def weaker(N, rec, z, seed, X1, sg1):
    L, rho, eps, Bt, pi = orig(N, rec, z, seed, X1, sg1)
    # rho has order 5 (even 6) and the functional psi; subtract the row of order 5 with the same functional
    mom = [sum((pi[i] * Q(1, (i + k + 1) * C.comb(i + k, k)) for i in range(1, 5)), N.of(0)) for k in range(6)]
    e5 = C.lin([(N.of(1), rho)] + [(-a, r) for a, r in zip(mom, Bt)], N)
    return L, rho, {i: y / rec.nz(e5[12], "last entry") for i, y in e5.items()}, Bt, pi


rnd = random.Random(7)
C.second_part = weaker
while True:
    par = dict(roles=rnd.sample(range(3), 3), s1=rnd.randrange(p), nu=[rnd.randrange(p) for _ in range(4)], X1=rnd.randrange(p), sigma1=rnd.randrange(p),
               seed=(Q(rnd.randrange(2, p)), Q(rnd.randrange(2, p))))
    try:
        rows, b, rec, _ = C.build(F, F(root), x, par)
        break
    except (ArithmeticError, ValueError):
        pass
res = treetest.modp([[r[j].v if j in r else 0 for j in range(30)] for r in rows], [b[j].v if j in b else 0 for j in range(30)], 15, p)
print("null row of order 5 only, over F_131: failing conditions by order", [r[1] for r in res.values()])
