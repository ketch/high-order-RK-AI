"""Checker B: the row v = b(CA - A/2 - AC/2) of PREFIX_LEMMA.md (last section, [H] item): support in I_(p-2),
v w 1 = 0 for |w| <= p-3, and |v| (zero iff D(1), D(2)-type cancellation). Usage: python3 extra_row_test.py p FILE..."""
import sys, itertools
from mpmath import mp, mpf
mp.dps = 80
p = int(sys.argv[1])
for f in sys.argv[2:]:
    A = {}; b = {}; n = 0
    for l in open(f):
        w = l.split()
        if w and w[0] == 'a': A[(int(w[1]) - 1, int(w[2]) - 1)] = mpf(w[3]); n = max(n, int(w[1]))
        elif w and w[0] == 'b': b[int(w[1]) - 1] = mpf(w[2]); n = max(n, int(w[1]))
    Am = [[A.get((i, j), mpf(0)) for j in range(n)] for i in range(n)]; bb = [b.get(i, mpf(0)) for i in range(n)]
    c = [mp.fsum(r) for r in Am]
    lev = [0] * n
    for i in range(n): lev[i] = max([lev[j] + 1 for j in range(i) if Am[i][j] != 0], default=0)
    rA = lambda r: [mp.fsum(r[i] * Am[i][j] for i in range(n)) for j in range(n)]
    rC = lambda r: [r[j] * c[j] for j in range(n)]
    bA = rA(bb); v = [x - y / 2 - z / 2 for x, y, z in zip(rA(rC(bb)), bA, rC(bA))]
    outside = max([abs(v[j]) for j in range(n) if lev[j] > p - 2], default=mpf(0))
    worst = mpf(0)
    for r in range(p - 2):
        for w in itertools.product('AC', repeat=r):
            x = [mpf(1)] * n
            for L in reversed(w): x = [mp.fsum(Am[i][j] * x[j] for j in range(n)) for i in range(n)] if L == 'A' else [c[i] * x[i] for i in range(n)]
            worst = max(worst, abs(mp.fsum(v[i] * x[i] for i in range(n))))
    print(f"{f.split('/')[-1]}: max|v| = {mp.nstr(max(abs(x) for x in v), 3)}, max|v_j| at level p-1: {mp.nstr(outside, 3)}, max |v w 1| (|w| <= p-3): {mp.nstr(worst, 3)}")
