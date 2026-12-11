#!/usr/bin/env python3
"""Controls for the exact order checker of build_check.py.
1. Classical RK4: order 4 holds, order 5 fails.
2. GBS(2,4,6) (even steps, built with the same chain code but even n): known order 6; check 6 holds, 7 fails.
3. Negative controls: odd-step p = 9 with one b entry or one A entry perturbed must fail some condition of order <= 9.
"""
from fractions import Fraction as F
import build_check as bc


def gbs_even(ns):
    w = bc.extrap_weights(ns)
    A, b, s = {}, {}, 1
    for n, wn in zip(ns, w):
        H = F(1, n)
        ym1, y = {}, {1: H}
        for k in range(1, n):
            s += 1
            for j, v in y.items():
                if v != 0:
                    A[(s, j)] = v
            ynew = dict(ym1)
            ynew[s] = ynew.get(s, 0) + 2 * H
            ym1, y = y, ynew
        for j, v in y.items():
            b[j] = b.get(j, 0) + wn * v
    bl = [F(0)] * (s + 1)
    for j, v in b.items():
        bl[j] = F(v)
    return s, A, bl


def report(name, s, A, b, p):
    counts, fails = bc.check_order(s, A, b, p, extra_all=True)
    print(name, 'counts', counts, 'fails', fails)


# 1. RK4
A = {(2, 1): F(1, 2), (3, 2): F(1, 2), (4, 3): F(1)}
b = [F(0), F(1, 6), F(1, 3), F(1, 3), F(1, 6)]
report('RK4 (expect 0 fails up to 4, some at 5):', 4, A, b, 4)

# 2. GBS(2,4,6)
s, A, b = gbs_even([2, 4, 6])
print('GBS(2,4,6) stages', s)
report('GBS(2,4,6) (expect 0 fails up to 6, some at 7):', s, A, b, 6)

# 3. perturbations
s, A, b, chains, ns, w = bc.build(9)
b2 = list(b)
b2[5] += F(1, 10 ** 12)
b2[1] -= F(1, 10 ** 12)  # keep sum b = 1
report('odd-step p=9, b perturbed (expect failures at order >= 2):', s, A, b2, 9)
A2 = dict(A)
k = sorted(A)[17]
A2[k] = A2[k] + F(1, 10 ** 12)
print('perturbed A entry', k)
report('odd-step p=9, one A entry perturbed (expect failures):', s, A2, b, 9)
