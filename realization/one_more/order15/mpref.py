"""Refinement of zeros in multiprecision (chosen columns are moved, the others are kept) and output of a tableau."""
import numpy as np, scipy.linalg as sl
from mpmath import mp, mpf, matrix, lu_solve, fdot
import core, tab29
def refine(F, z, jacf, it=12, verbose=True, cols=None):
    """F: list of mpf -> list of mpf; jacf: float Jacobian at z (to choose columns)"""
    if cols is None: M = np.array(jacf, float); M = M/np.abs(M).max(1)[:, None]; cols = sorted(sl.qr(M, pivoting=True)[2][:M.shape[0]])
    z = [mpf(a) for a in z]; m = len(cols); h = mpf(10)**(-mp.dps//3); last = None
    for _ in range(it):
        f = F(z); n = max(abs(a) for a in f)
        if verbose: print('  residual', mp.nstr(n, 3), flush=True)
        if last is not None and n > last*mpf('1e-2') and n < mpf(10)**(-mp.dps//2): break
        last = n; M = matrix(m, m)
        for k, j in enumerate(cols):
            y = list(z); y[j] += h; g = F(y); y[j] -= 2*h; g2 = F(y)
            for i in range(m): M[i, k] = (g[i]-g2[i])/(2*h)
        d = lu_solve(M, -matrix(f))
        for k, j in enumerate(cols): z[j] += d[k]
    return z, n
def write(fn, A, b, head, digits):
    n = len(b)
    with open(fn, 'x') as F:
        for h in head: F.write('# '+h+'\n')
        for i in range(n):
            for j in range(i): F.write('a %d %d %s\n' % (i+1, j+1, mp.nstr(A[i][j], digits)))
        for i in range(n): F.write('b %d %s\n' % (i+1, mp.nstr(b[i], digits)))
def report(L, R, T):
    A, b, c = tab29.scaled(T); n = len(b); s = lambda v: ' '.join(mp.nstr(a, 4) for a in v)
    print('consistency', mp.nstr(max(core.CONS), 3), 'equal nodes (stage, earlier stage, entry)', [(a, e, mp.nstr(q, 2)) for a, e, q in L.bad], [(a, e, mp.nstr(q, 2)) for a, e, q in R.bad])
    print('c', s(c)); print('b', s(b)); print('max a', mp.nstr(max(abs(a) for r in A for a in r), 4), 'row sums', mp.nstr(max(abs(sum(A[i])-c[i]) for i in range(n)), 3), 'zeta n^2', mp.nstr(L.zn2, 5), 'S', s(T['S'])); return A, b, c
def words(A, b, c, top):
    n = len(b); lev = [([mpf(1)]*n, [mpf(1)])]; out = []
    for l in range(top+1):
        out.append(mp.nstr(max(abs(fdot(b, v)-sum(p[k]/(k+1) for k in range(len(p)))) for v, p in lev), 2))
        if l < top: lev = [x for v, p in lev for x in (([fdot(A[i][:i], v[:i]) if i else mpf(0) for i in range(n)], core.J(p)), ([c[i]*v[i] for i in range(n)], [mpf(0)]+p))]
    return out
