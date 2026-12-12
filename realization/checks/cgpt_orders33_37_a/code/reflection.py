"""Check A: numerical test of the reflection claim used for the 56-stage adjoint (cgpt/order33/README.md,
"Reflected adjoint and full order"; proof quoted from cgpt/order27/README.md).

Seed: realization/checks/order14_nonlinear/cert_s25_p14_small.txt (25 stages, order 14; its b has only 34 digits,
so agreement is expected to about 1e-30).  Reflected system: A* = P A^T P, C* = I - P C P, z* = P b.
Claims tested:
  (i)  A* z* = C* z*                       (from b A = b (I - C))
  (ii) 1^T C*^j w(A*,C*) z* = int_0^1 t^j w(J,t)1 dt  for all words w in {A, C} with |w| + j <= 13,
       and the same identity fails for some word with |w| + j = 14 (control).
Own code. Run: python3 -I reflection.py PATH_TO_CERT  (laptop, a few seconds).
"""
import sys
from fractions import Fraction as F

S = 400
ONE = 1 << S


def fx(v):
    return round(F(v) * ONE)


def main(path):
    s = 25
    A = [[F(0)] * s for _ in range(s)]
    b = [F(0)] * s
    for line in open(path):
        w = line.split()
        if not w or w[0].startswith('#'):
            continue
        if w[0] == 'a':
            A[int(w[1]) - 1][int(w[2]) - 1] = F(w[3])
        else:
            b[int(w[1]) - 1] = F(w[2])
    c = [sum(r) for r in A]
    print('c_25 =', float(c[-1]), ' |c_25 - 1| =', float(abs(c[-1] - 1)))
    P = lambda i: s - 1 - i
    As = [[fx(A[P(j)][P(i)]) for j in range(s)] for i in range(s)]       # (P A^T P)_{ij} = A_{P j, P i}
    Cs = [fx(1 - c[P(i)]) for i in range(s)]
    zs = [fx(b[P(i)]) for i in range(s)]
    Az = [sum(a * z for a, z in zip(row, zs)) >> S for row in As]
    Cz = [x * z >> S for x, z in zip(Cs, zs)]
    print('(i)  max |A* z* - C* z*| =', float(F(max(abs(x - y) for x, y in zip(Az, Cz)), ONE)))
    # words: column phi and polynomial (list of Fraction coefficients)
    def J(p): return [F(0)] + [a / (k + 1) for k, a in enumerate(p)]
    def T(p): return [F(0)] + p
    def mom(p, j): return sum(a / (k + j + 1) for k, a in enumerate(p))
    level = [(zs, [F(1)])]
    worst, control = F(0), F(0)
    count = 0
    for L in range(0, 15):
        for phi, poly in level:
            for j in range(0, 15 - L):
                row = [pow(x, j) for x in Cs] if j else None
                val = sum((x * y for x, y in zip(phi, row)), 0) >> (S * j) if j else sum(phi)
                val = F(val, ONE)
                d = abs(val - mom(poly, j))
                if L + j <= 13:
                    worst = max(worst, d)
                    count += 1
                else:
                    control = max(control, d)
        if L == 14:
            break
        nxt = []
        for phi, poly in level:
            nxt.append(([sum(a * p for a, p in zip(r, phi)) >> S for r in As], J(poly)))
            nxt.append(([x * p >> S for x, p in zip(Cs, phi)], T(poly)))
        level = nxt
    print(f'(ii) {count} pairs (word, j) with |w| + j <= 13: max defect {float(worst):.2e}')
    print(f'     control |w| + j = 14: max defect {float(control):.2e} (should be far from 0)')
    assert worst < F(1, 10**25) and control > F(1, 10**10)


if __name__ == '__main__':
    main(sys.argv[1])
