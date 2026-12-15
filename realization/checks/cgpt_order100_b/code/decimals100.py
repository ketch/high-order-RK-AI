"""Check B, order 100: what the printed decimals of search/solutions/s769_p100_rational_1.txt do and do not
preserve.  The decimals are read as exact numbers (balls of radius ~2^-BITS), and order-condition residuals are
evaluated in ball arithmetic: the quadrature (bush) conditions (k+1) b.c^k - 1 for k <= 100, and the conditions of
the trees of orders 3 and 4 with at least one A, with c = row sums of the decimals.

Usage: python3 decimals100.py DECIMALS [BITS]
"""
import sys
import time

from flint import arb, ctx

ctx.prec = int(sys.argv[2]) if len(sys.argv) > 2 else 8192
T0 = time.time()
n = 769
A = [[arb(0)] * i for i in range(n)]
b = [arb(0)] * n
digits = []
with open(sys.argv[1]) as fh:
    for line in fh:
        if line.startswith('#') or not line.strip():
            continue
        t = line.split()
        if t[0] == 'a':
            A[int(t[1]) - 1][int(t[2]) - 1] = arb(t[3])
        else:
            b[int(t[1]) - 1] = arb(t[2])
c = [sum(r, arb(0)) for r in A]
mag = lambda v: abs(v.mid()) + v.rad()
print('[%5.1fs] read; max |a| = %s, max |b| = %s' % (time.time() - T0, max(mag(t) for r in A for t in r).str(6),
                                                   max(mag(t) for t in b).str(6)), flush=True)
w = b[:]
worst = arb(0)
for k in range(101):
    d = (k + 1) * sum(w, arb(0)) - 1
    if k < 100 and mag(d) > worst:
        worst = mag(d)
    w = [x * y for x, y in zip(w, c)]
print('quadrature: max_{k<100} |(k+1) b.c^k - 1| <=', worst.str(5), '; 101 b.c^100 - 1 =', d.str(10))
Ac = [sum((A[i][j] * c[j] for j in range(i)), arb(0)) for i in range(n)]
Ac2 = [sum((A[i][j] * c[j] ** 2 for j in range(i)), arb(0)) for i in range(n)]
AAc = [sum((A[i][j] * Ac[j] for j in range(i)), arb(0)) for i in range(n)]
dot = lambda u, v: sum((x * y for x, y in zip(u, v)), arb(0))
for name, val in (('6 b.Ac - 1', 6 * dot(b, Ac) - 1), ('8 b.(c Ac) - 1', 8 * dot(b, [x * y for x, y in zip(c, Ac)]) - 1),
                  ('12 b.Ac^2 - 1', 12 * dot(b, Ac2) - 1), ('24 b.AAc - 1', 24 * dot(b, AAc) - 1)):
    print(f'{name} = {val.str(6)}')
print('max_i |b_i (Ac)_i| =', max(mag(x * y) for x, y in zip(b, Ac)).str(5))
print('[%5.1fs] done' % (time.time() - T0))
