"""Structure and conditioning of the tableau files (own code; reuses only the tree/reader helpers of own_check.py).
For each file:
 - entries of A listed vs the full profile mask {(i,j): level(j) < level(i)} (levels from the exact nonzero test);
   tiny listed entries (|a_ij| < 1e-60);
 - reducibility: unused stages (b_i = 0 and no used stage depends on i, iterated), identical rows of A;
 - zero weights b_i (|b_i| < 1e-60);
 - D(1) residual max |b A - b (I - C)|, stage-order residuals A c - c^2/2 per stage;
 - Jacobian of the residuals gamma(t) b.Phi(t) - 1 (all trees of order <= p) with respect to all entries of the
   profile mask and all of b, by central differences in mpmath (100 digits, h = 1e-30), then singular values in
   mpmath (40 digits; the differences are accurate to about 1e-50), smallest nine printed; float64 for comparison.
Usage: python3 structure.py FILE [FILE ...]"""
import sys
from fractions import Fraction
import numpy as np
from mpmath import mp, mpf
from own_check import trees_upto, gamma, read, levels
mp.dps = 100
T = trees_upto(9)

def residuals(s, p, A, b):
    memo = {}
    def Phi(t):
        if t in memo: return memo[t]
        v = [mpf(1)] * s
        for u in t:
            g = Phi(u)
            Ag = [sum(A[i][j] * g[j] for j in range(i)) for i in range(s)]
            v = [v[i] * Ag[i] for i in range(s)]
        memo[t] = v
        return v
    return [gamma(t) * sum(b[i] * x for i, x in enumerate(Phi(t))) - 1 for n in range(1, p + 1) for t in T[n]]

for f in sys.argv[1:]:
    s, p, Astr, bstr = read(f)
    A = [[mpf(0)] * s for _ in range(s)]
    for (i, j), v in Astr.items(): A[i - 1][j - 1] = mpf(v)
    b = [mpf(bstr[i]) for i in range(1, s + 1)]
    dep = {i: set() for i in range(1, s + 1)}
    for (i, j), v in Astr.items():
        if Fraction(v) != 0: dep[i].add(j)
    lev = levels(s, dep)
    mask = [(i, j) for i in range(s) for j in range(i) if lev[j] < lev[i]]
    listed = set((i - 1, j - 1) for (i, j) in Astr)
    tiny = [(i, j, mp.nstr(A[i - 1][j - 1], 3)) for (i, j) in Astr if abs(A[i - 1][j - 1]) < mpf(10) ** -60]
    eps = mpf(10) ** -60
    used = set(range(s))
    changed = True
    while changed:
        changed = False
        for i in sorted(used):
            if abs(b[i]) < eps and not any(abs(A[k][i]) > eps for k in used if k != i):
                used.discard(i); changed = True
    same_rows = [(i + 1, j + 1) for i in range(s) for j in range(i) if all(abs(A[i][k] - A[j][k]) < eps for k in range(s))]
    c = [sum(r) for r in A]
    d1 = max(abs(sum(b[i] * A[i][j] for i in range(s)) - b[j] * (1 - c[j])) for j in range(s))
    so = [mp.nstr(abs(sum(A[i][j] * c[j] for j in range(s)) - c[i] ** 2 / 2), 2) for i in range(s)]
    zb = [i + 1 for i in range(s) if abs(b[i]) < eps]
    # Jacobian
    h = mpf(10) ** -30
    cols = []
    for (i, j) in mask:
        x = A[i][j]
        A[i][j] = x + h; rp = residuals(s, p, A, b)
        A[i][j] = x - h; rm = residuals(s, p, A, b)
        A[i][j] = x
        cols.append([(u - v) / (2 * h) for u, v in zip(rp, rm)])
    for i in range(s):
        x = b[i]
        b[i] = x + h; rp = residuals(s, p, A, b)
        b[i] = x - h; rm = residuals(s, p, A, b)
        b[i] = x
        cols.append([(u - v) / (2 * h) for u, v in zip(rp, rm)])
    J = np.array([[float(x) for x in col] for col in cols]).T
    sv = np.linalg.svd(J, compute_uv=False)
    mp.dps = 40
    Jm = mp.matrix([[col[k] for col in cols] for k in range(len(cols[0]))])
    if Jm.rows < Jm.cols: Jm = Jm.T
    svm = sorted([abs(x) for x in mp.svd_r(Jm, compute_uv=False)], reverse=True)
    mp.dps = 100
    nzero = sum(1 for x in svm if x < mpf(10) ** -30); nzs = [x for x in svm if x >= mpf(10) ** -30]
    tail = ', '.join(mp.nstr(x, 2) for x in svm[-9:]) + f'; {nzero} sv < 1e-30 (rank {len(svm) - nzero} of {J.shape[1]} unknowns), smallest sv above 1e-30: {mp.nstr(nzs[-1], 3)}'
    print(f"== {f.split('/')[-1]}: s={s} p={p} levels={lev}")
    print(f"   mask entries {len(mask)}, listed {len(listed)}, listed outside mask {len(listed - set(mask))}, "
          f"mask entries not listed {len(set(mask) - listed)}; listed entries < 1e-60: {tiny}")
    print(f"   unused stages: {[i + 1 for i in range(s) if i not in used]}; identical rows of A: {same_rows}; "
          f"b_i = 0 (|b_i| < 1e-60) at stages {zb}")
    print(f"   max |bA - b(I-C)| = {mp.nstr(d1, 3)}; |Ac - c^2/2| per stage: {so}")
    print(f"   Jacobian {J.shape[0]} conditions x {J.shape[1]} unknowns (null space dim >= {max(0, J.shape[1]-J.shape[0])} by count): "
          f"max sv {mp.nstr(svm[0], 3)}; smallest 9 sv (mpmath, 40 digits): {tail}; float64 smallest 4: {', '.join('%.1g' % x for x in sv[-4:])}")
    sys.stdout.flush()
