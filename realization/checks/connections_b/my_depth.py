"""Independent depth computation for stored explicit RK tableaux (checker b).
Level of stage i = 0 if row i of A is zero, else 1 + max level of j with a_ij != 0.
Depth = 1 + max level (number of sequential f-evaluations). Also: widths per level,
and the least number of processors over all schedules of length = depth (computed exactly
for the given DAG by a small ILP-free bound: max over windows, see below), reported only as level widths here.
Entries count as nonzero if |a_ij| > tol (tol given), and we also report exact-zero counts."""
import sys
from mpmath import mp, mpf
mp.dps = 150
def read(fn):
    A = {}; b = {}; s = 0
    for line in open(fn):
        t = line.split()
        if not t or t[0].startswith('#'): continue
        if t[0] == 'a':
            i, j = int(t[1]), int(t[2]); A[(i, j)] = mpf(t[3]); s = max(s, i)
        elif t[0] == 'b':
            b[int(t[1])] = mpf(t[2]); s = max(s, int(t[1]))
    return s, A, b
def levels(s, A, tol):
    lev = {}
    for i in range(1, s + 1):
        preds = [j for j in range(1, i) if abs(A.get((i, j), 0)) > tol]
        lev[i] = 0 if not preds else 1 + max(lev[j] for j in preds)
    return lev
for fn in sys.argv[1:]:
    s, A, b = read(fn)
    out = []
    for tol in (0, mpf('1e-60'), mpf('1e-20')):
        lev = levels(s, A, tol)
        d = 1 + max(lev.values())
        w = [sum(1 for v in lev.values() if v == L) for L in range(d)]
        out.append((str(tol) if tol else '0', d, max(w), w))
    nzA = sum(1 for v in A.values() if v != 0)
    zb = [i for i in range(1, s+1) if abs(b.get(i, 0)) <= mpf('1e-60')]
    print(fn.split('/')[-1], 's=', s, 'nonzero a:', nzA, 'of', s*(s-1)//2, 'b~0 at', zb)
    for tol, d, W, w in out:
        print('   tol', tol, 'depth', d, 'max width', W, 'widths', w)
