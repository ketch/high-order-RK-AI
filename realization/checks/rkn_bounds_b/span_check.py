"""Do the columns w 1 and the rows d w, b w of a stored RKN tableau span (the only use of minimality in Lemma G)?
Usage: python3 span_check.py methodfile   (layout of ../../rkn/methods_known: lines 'c i v', 'a i j v', 'b i v', 'd i v')."""
import sys
import numpy as np
from mpmath import mp, mpf
mp.dps = 40
L = {'a': {}, 'b': {}, 'c': {}, 'd': {}}
for line in open(sys.argv[1]):
    f = line.split()
    if not f or f[0].startswith('#') or f[0] not in L:
        continue
    if f[0] == 'a':
        L['a'][(int(f[1]), int(f[2]))] = f[3]
    else:
        L[f[0]][int(f[1])] = f[2]
def val(s):
    if '/' in s:
        a, b = s.split('/'); return float(mpf(int(a)) / int(b))
    return float(mpf(s))
n = max(max(L['c']), max(i for i, j in L['a']) if L['a'] else 1, max(L['d']))
A = np.zeros((n, n)); c = np.zeros(n); b = np.zeros(n); d = np.zeros(n)
for (i, j), v in L['a'].items(): A[i - 1, j - 1] = val(v)
for i, v in L['c'].items(): c[i - 1] = val(v)
for i, v in L['b'].items(): b[i - 1] = val(v)
for i, v in L['d'].items(): d[i - 1] = val(v)
C = np.diag(c)
cols, frontier = [np.ones(n)], [np.ones(n)]
rows, rfront = [d, b], [d, b]
for _ in range(n + 1):
    frontier = [M @ x for x in frontier for M in (A, C)]
    rfront = [x @ M for x in rfront for M in (A, C)]
    cols += frontier; rows += rfront
    if len(frontier) > 4000:
        # keep a basis only
        Q = np.array(cols).T; u, s, vt = np.linalg.svd(Q, full_matrices=False); cols = list((u[:, s > 1e-12 * s[0]] * s[s > 1e-12 * s[0]]).T)
        frontier = cols[:]
        Q = np.array(rows); u, s, vt = np.linalg.svd(Q, full_matrices=False); rows = list(vt[s > 1e-12 * s[0]] * s[s > 1e-12 * s[0], None])
        rfront = rows[:]
sc = np.linalg.svd(np.array(cols), compute_uv=False); sr = np.linalg.svd(np.array(rows), compute_uv=False)
print('n =', n, 'c =', np.round(c, 4))
print('column singular values (scaled):', sc / sc[0])
print('row singular values (scaled):', sr / sr[0])
