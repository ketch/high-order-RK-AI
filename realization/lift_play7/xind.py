"""[X] check that, once p solves C(p) = 0, the condition C vanishes for every node x11 of stage 11 (C computed over Q(x11)),
and print z as a function of x11 (is it an involution?).  usage: python3 xind.py seed   (same opening as exact_build.py seed)"""
import sys, random
from flint import fmpq, fmpq_poly
from gengine import QField, RFField, RF, embed
from construct import opening, middle, PAT7

seed = int(sys.argv[1])
rnd = random.Random(seed)
Q, R = QField(), RFField()
while True:
    try:
        S8, y, c1, c2 = opening(7, Q, rnd, PAT7); break
    except AssertionError:
        pass
x11 = fmpq(rnd.choice([-1, 1]) * rnd.randint(61, 300), rnd.randint(1, 7))
S8r = embed(S8, R, R.from_q)
h = [R.from_q(a) + R.p * R.from_q(b) for a, b in zip(c1, c2)]
_, _, _, C, _ = middle(S8r, R.from_q(y), h, R.from_q(x11))
_, fac = C.n.factor()
for g, e in fac:
    if e != 1 or g.degree() != 1:
        continue
    p = -g[0] / g[1]
    hp = [R.from_q(a + p * b) for a, b in zip(c1, c2)]
    X = R.p                                         # now the variable is x11
    S11, z, f, Cx, _ = middle(S8r, R.from_q(y), hp, X)
    print('p =', p)
    print('C as a function of x11 is identically zero:', R.iszero(Cx))
    print('z(x11) =', z)
    zz = z.n
    # compose z(z(x)): evaluate numerator/denominator polynomials (degree <= 1 expected)
    a1, a0 = (z.n[1] if z.n.degree() >= 1 else 0), z.n[0]
    b1, b0 = (z.d[1] if z.d.degree() >= 1 else 0), z.d[0]
    print('degrees of z numerator/denominator:', z.n.degree(), z.d.degree(), ' involution (trace a1 + b0 = 0):', a1 + b0 == 0)
