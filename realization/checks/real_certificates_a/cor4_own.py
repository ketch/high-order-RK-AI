"""cor4_own.py FILE P K   Checker A's own recomputation (independent of ../../real_certificates/defects.py).

For a tableau (lines `a i j v`, `b i v`; c = A1):
  * F_k = span{ w1/gamma_w - c^|w| : 1 <= |w| <= k }, where w1 has the polynomial gamma_w t^|w| (A -> divide by the new
    degree, C -> keep); this is exactly the set of combinations of word columns |w| <= k with polynomial 0.
  * d_k = rank (singular values of the stacked vectors, relative threshold 1e-40), support, F_k at stage 1.
  * Corollary 4 counts at this k: for each Q >= 0 on [0,1] with deg Q <= m = P-1-2k from a list, S_Q = {b_i Q(c_i) != 0},
    r = rank of F_k on S_Q, n+, n-, and the slacks n+ - (k+1+r), n- - r.
  * sign bound of Corollary 3: g_m by brute force over the positions of <= m jumps when feasible, else by a DP.
  * Gordan test (Corollary 5) at this k: rows R_m = span{b w : |w| <= m}; scipy LP for a row positive on T = supp F_k,
    then the row recomputed in mpmath from the LP coefficients and its minimum on T reported.
"""
import sys, itertools
from mpmath import mp, mpf
mp.dps = 120

fn, P, K = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
a = {}; bb = {}
for l in open(fn):
    t = l.split()
    if not t or t[0].startswith('#'): continue
    if t[0] == 'a': a[int(t[1]) - 1, int(t[2]) - 1] = mpf(t[3])
    if t[0] == 'b': bb[int(t[1]) - 1] = mpf(t[2])
n = max(bb) + 1
A = [[a.get((i, j), mpf(0)) for j in range(n)] for i in range(n)]
b = [bb.get(i, mpf(0)) for i in range(n)]
c = [mp.fsum(r) for r in A]
assert all(A[i][j] == 0 for i in range(n) for j in range(i + 1, n)), 'not lower triangular'


def Amul(v): return [mp.fsum(A[i][j] * v[j] for j in range(i + 1)) for i in range(n)]


# word columns by length, with polynomial coefficient
layers = [[([mpf(1)] * n, mpf(1))]]
for L in range(1, K + 1):
    new = []
    for v, g in layers[-1]:
        new.append((Amul(v), g / L))
        new.append(([c[i] * v[i] for i in range(n)], g))
    layers.append(new)
cpow = [[c[i] ** j for i in range(n)] for j in range(K + 1)]
# each generator is scaled by the size of its two terms, not by its own size: differences that vanish exactly in
# exact arithmetic (e.g. CA1 - c^2) are rounding noise and must stay at noise level (first run of this script: they
# were normalized to size 1 and gave spurious rank; see CHECK.md, Section 6)
Fgen = []
for L in range(1, K + 1):
    for v, g in layers[L]:
        dv = [v[i] / g - cpow[L][i] for i in range(n)]
        scale = max(max(abs(v[i] / g) for i in range(n)), max(abs(x) for x in cpow[L]))
        Fgen.append([x / scale for x in dv])


def rank(vecs, idx):
    if not vecs or not idx: return 0
    M = mp.matrix([[v[i] for i in idx] for v in vecs])
    # Gram matrix on the coordinates (small: |idx| x |idx|)
    G = M.T * M
    ev = mp.eigsy(G, eigvals_only=True)
    ev = sorted([abs(e) for e in ev], reverse=True)
    if ev[0] == 0: return 0
    return sum(1 for e in ev if e > ev[0] * mpf(10) ** -60)  # singular values ratio 1e-30


allidx = list(range(n))
d = rank(Fgen, allidx)
supp = [i for i in range(n) if max(abs(v[i]) for v in Fgen) > mpf(10) ** -40 * max(max(abs(x) for x in v) for v in Fgen)]
print('# %s  n=%d  P=%d  k=%d  m=%d' % (fn, n, P, K, P - 1 - 2 * K))
print('d_k =', d, ' support of F_k:', len(supp), 'stages; stage 1 in support:', 0 in supp, '; c_1 =', mp.nstr(c[0], 5), 'row 1 of A zero:', all(x == 0 for x in A[0]))
print('signs of b (stage order):', ''.join('+' if x > 0 else '-' if x < 0 else '0' for x in b))
order = sorted(range(n), key=lambda i: c[i])
print('signs of b (node order):  ', ''.join('+' if b[i] > 0 else '-' if b[i] < 0 else '0' for i in order))
print('#b>0 = %d, #b<0 = %d, #b=0 = %d; on stages 2..n: #b>0 = %d, #b<0 = %d' % (
    sum(x > 0 for x in b), sum(x < 0 for x in b), sum(x == 0 for x in b), sum(x > 0 for x in b[1:]), sum(x < 0 for x in b[1:])))
print('nodes outside [0,1]:', [(i + 1, mp.nstr(c[i], 4)) for i in range(n) if c[i] < 0 or c[i] > 1])
gaps = sorted(abs(c[order[i + 1]] - c[order[i]]) for i in range(n - 1))
print('smallest node gap: %s' % mp.nstr(gaps[0], 3))

m = P - 1 - 2 * K
Qs = [('1', lambda t: mpf(1))]
if m >= 1:
    Qs += [('t', lambda t: t), ('1-t', lambda t: 1 - t)]
    Qs += [('t-(%s)' % mp.nstr(x, 4), (lambda x: lambda t: t - x)(x)) for x in sorted(set(c)) if x < 0]
    Qs += [('(%s)-t' % mp.nstr(x, 4), (lambda x: lambda t: x - t)(x)) for x in sorted(set(c)) if x > 1]
if m >= 2:
    Qs += [('t(1-t)', lambda t: t * (1 - t))] + [('(t-c%d)^2' % (i + 1), (lambda x: lambda t: (t - x) ** 2)(c[i])) for i in range(n)]
worst = None
for name, Q in Qs:
    beta = [b[i] * Q(c[i]) for i in range(n)]
    SQ = [i for i in range(n) if beta[i] != 0]
    r = rank(Fgen, SQ)
    npos = sum(1 for i in SQ if beta[i] > 0); nneg = len(SQ) - npos
    s = (npos - (K + 1 + r), nneg - r)
    if name in ('1', 't', '1-t') or (worst is None or min(s) < min(worst[1])):
        print('  Q=%-12s n+=%2d n-=%2d r=%2d  slack (n+ - (k+1+r), n- - r) = %s' % (name, npos, nneg, r, s))
    if worst is None or min(s) < min(worst[1]): worst = (name, s)
print('Corollary 4, worst Q:', worst, 'VIOLATED' if min(worst[1]) < 0 else 'holds')

# Corollary 3 sign bound on the live support of F_k (distinct nodes assumed; checked above via the smallest gap)
live = [i for i in supp if b[i] != 0]
live.sort(key=lambda i: c[i])
sg = [1 if b[i] > 0 else -1 for i in live]
def gm_dp(sg, m):
    best = {}
    best[(0, 1)] = 0 if sg[0] == 1 else 1
    best[(0, -1)] = 0 if sg[0] == -1 else 1
    for s in sg[1:]:
        nb = {}
        for (j, tau), cost in best.items():
            for tau2 in (1, -1):
                j2 = j + (tau2 != tau)
                if j2 > m: continue
                c2 = cost + (s != tau2)
                if nb.get((j2, tau2), 10 ** 9) > c2: nb[(j2, tau2)] = c2
        best = nb
    return min(best.values())
r_live = rank(Fgen, live)
V = sum(1 for x, y in zip(sg, sg[1:]) if x != y)
print('Corollary 3: |live supp| = %d, sign changes on it = %d, r_k = %d, g_m = %d -> %s' % (
    len(live), V, r_live, gm_dp(sg, m), 'holds' if r_live <= gm_dp(sg, m) else 'VIOLATED'))

# Gordan test (Corollary 5)
import numpy as np
from scipy.optimize import linprog
rows = [b]; frontier = [b]
for L in range(m):
    nf = []
    for r_ in frontier:
        nf.append([mp.fsum(r_[i] * A[i][j] for i in range(j, n)) for j in range(n)])
        nf.append([r_[i] * c[i] for i in range(n)])
    rows += nf; frontier = nf
# reduce to an independent set (float QR on scaled rows is only used to pick rows; the final row is recomputed in mpmath)
# orthonormal basis of the row space in mpmath (modified Gram-Schmidt, twice; a row is new if its remainder exceeds
# 1e-50 of its size), so that the LP is well conditioned
basis = []
for r_ in rows:
    s0 = max(abs(x) for x in r_)
    if s0 == 0: continue
    v = [x / s0 for x in r_]
    for _ in range(2):
        for w in basis:
            dd = mp.fdot(v, w); v = [x - dd * y for x, y in zip(v, w)]
    nr = mp.sqrt(mp.fdot(v, v))
    if nr > mpf(10) ** -50: basis.append([x / nr for x in v])
print('row space R_m: %d generators, dimension %d' % (len(rows), len(basis)))
rows = basis
sc = [max(abs(x) for x in r_) for r_ in rows]
R = np.array([[float(r_[i] / s_) for i in range(n)] for r_, s_ in zip(rows, sc)])
T = supp
RT = R[:, T]
Lr = RT.shape[0]
res = linprog(np.r_[np.zeros(Lr), -1.0], A_ub=np.hstack([-RT.T, np.ones((len(T), 1))]), b_ub=np.zeros(len(T)),
              bounds=[(-1, 1)] * Lr + [(None, 1)], method='highs')
if res.status == 0:
    al = res.x[:Lr]
    rho = [mp.fsum(mpf(float(al[l])) * rows[l][i] / sc[l] for l in range(Lr)) for i in range(n)]
    rT = [rho[i] for i in T]
    print('Gordan: rows generated %d, LP margin %.3g; mpmath row: min on T = %s, max |rho| on T = %s, max |rho| overall = %s -> %s' % (
        Lr, -res.fun, mp.nstr(min(rT), 4), mp.nstr(max(abs(x) for x in rT), 4), mp.nstr(max(abs(x) for x in rho), 4),
        'row positive on T (no method of order P)' if min(rT) > mpf(10) ** -12 * max(abs(x) for x in rT) else 'no positive row found'))
else:
    print('Gordan LP status', res.status)
