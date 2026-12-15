"""Check B, order 100: Taylor test of the factored form on the scalar Riccati problem y' = 1 + (1+t) y + y^2,
y(0) = 0 (the problem of cgpt/order100/factor_series.py, written here independently), as the autonomous system
(t, y).  Uses taylor100.FactoredMethod (own factored action) on the archive or on own factor rows.

Usage: python3 riccati100.py FACTORS(zip or folder) DEG BITS
"""
import sys
import time

from flint import arb, arb_mat, fmpq as Q, ctx

import taylor100 as T

path, DEG, bits = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
ctx.prec = bits
M = T.load_fac(path)
n = 769
# exact Taylor coefficients of y
y = [Q(0)]
for d in range(DEG):
    f = Q(int(d == 0)) + y[d] + (y[d - 1] if d else 0) + sum((y[i] * y[d - i] for i in range(d + 1)), Q(0))
    y.append(f / (d + 1))
Ts, Ys = [[arb(0)] * n], [[arb(0)] * n]          # [h^i] of the stage values of t and y
K = arb_mat(n, 2)
for j in range(n):
    K[j, 0] = 1                                    # [h^1] k_t = 1
    K[j, 1] = 1                                    # [h^1] k_y = f(0, 0) = 1
worst, first = arb(0), None
prof = []
for m in range(1, DEG + 1):
    AK, bK = M.action(K)
    err = abs(bK[0, 1] - arb(y[m])) / max(arb(1), abs(arb(y[m])))
    prof.append(err)
    if m <= DEG - 1 and err.upper() > worst.upper():
        worst = err
    if first is None and err.lower() > arb('1e-30'):
        first = m
    Ts.append([AK[j, 0] for j in range(n)])
    Ys.append([AK[j, 1] for j in range(n)])
    # [h^{m+1}] k_y = [h^m] (1 + (1+t) y + y^2) at the stages
    Knew = arb_mat(n, 2)
    for j in range(n):
        s = Ys[m][j]
        for i in range(m + 1):
            s += Ts[i][j] * Ys[m - i][j] + Ys[i][j] * Ys[m - i][j]
        Knew[j, 1] = s.mid()
    K = Knew
print('  scaled error by m:', ' '.join(f'{m}:{e.mid().str(2, radius=False)}' for m, e in enumerate(prof, 1)))
print(f'[{time.time() - T.T0:6.1f}s] Riccati: max scaled error for m <= {DEG - 1}: {worst.str(5)}; first m with error > 1e-30: {first}',
      flush=True)
