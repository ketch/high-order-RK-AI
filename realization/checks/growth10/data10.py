"""data10.py FILE...   Own program [N]: d_k = dim F_k at both ends of stored explicit methods, k up to q+1, q = floor(p/2), p from the file name (the theorem covers k+2 <= q+1).
F_k = F_(k-1) + A F_(k-1) + C F_(k-1) + <A C^(k-1) z - C^k z/k>, F_0 = 0.  Left end: (A, C, 1). Right end: transposed, reversed, C -> 1-C, z = b.
Rank: only products of the directions that are new in degree k-1 are formed; projection onto the complement of F_(k-1), then Gram-Schmidt with pivoting;
the cut is at the largest gap between consecutive remaining norms. A degree is decided only if the gap is >= 1e10, all accepted norms are >= 1e-30, and F_k grows.
Two diagonal scalings (they do not change the dimensions). Where they differ, or only one is decided, the smaller dimension is used (rounding errors add directions),
only if its gap is >= 1e20; from there on only this scaling is used, with the same condition. Otherwise the end is reported as UNDECIDED from this degree on.
Printed: d_5.., the smallest gap (accepted / rejected norm), and whether d_(k+2) >= d_k+5 for all decided k >= 9 with k+2 <= q+1."""
import sys, re, time
import numpy as np
from mpmath import mp, mpf
mp.dps = 130
def num(s): return mpf(s.split('/')[0])/mpf(s.split('/')[1]) if '/' in s else mpf(s)
def read(fn):
    a, b = {}, {}
    for l in open(fn):
        w = l.split()
        if len(w) == 4 and w[0] == 'a': a[int(w[1]) - 1, int(w[2]) - 1] = num(w[3])
        elif len(w) == 3 and w[0] == 'b': b[int(w[1]) - 1] = num(w[2])
    n = 1 + max(max(b), max(i for i, _ in a)); assert all(i > j for i, j in a)
    A = np.full((n, n), mpf(0), dtype=object); B = np.full(n, mpf(0), dtype=object)
    for (i, j), v in a.items(): A[i, j] = v
    for i, v in b.items(): B[i] = v
    return n, A, B
nrm = lambda V: np.array([mp.sqrt(x) for x in (V*V).sum(axis=1)], dtype=object)
MINGAP = mpf(10)**10; FLOOR = mpf(10)**-60; RAW = [mpf(1), mpf(0)]
def extend(F, V):
    """orthonormal basis of span(V) modulo span(F); returns (new vectors, smallest accepted, largest rejected norm); the cut is at the largest gap"""
    r = nrm(V); keep = [i for i in range(len(V)) if r[i] > mpf(10)**-30]       # products that are 0 up to the accuracy of the data
    RAW[0] = min([RAW[0]] + [r[i] for i in keep]); RAW[1] = max([RAW[1]] + [r[i] for i in range(len(V)) if i not in keep]); V = V[keep]
    if not len(V): return V, None, FLOOR
    V = V/nrm(V)[:, None]
    for _ in range(2):
        if len(F): V = V - V.dot(F.T).dot(F)
    out, norms = [], []
    while len(V):
        r = nrm(V); j = max(range(len(V)), key=lambda i: r[i]); norms.append(r[j])
        if r[j] < mpf(10)**-110: break
        q = V[j]/r[j]
        for _ in range(2):                                              # orthogonalize again
            if len(F): q = q - F.T.dot(F.dot(q))
            for u in out: q = q - u*u.dot(q)
        q = q/mp.sqrt(q.dot(q)); out.append(q); V = np.delete(V, j, 0)
        if len(V): V = V - np.outer(V.dot(q), q)
    N = [mpf(1)] + norms + [FLOOR]                                         # norms below FLOOR are noise of the data
    N = [max(x, FLOOR) for x in N]; cut = max(range(len(N) - 1), key=lambda i: N[i]/N[i + 1])      # norms[:cut] accepted
    return np.array(out[:cut], dtype=object).reshape(cut, len(F[0]) if len(F) else V.shape[1]), (N[cut] if cut else None), N[cut + 1]
def dims(A, c, z, K):
    n = len(c); F = np.zeros((0, n), dtype=object); new = F; d = []; P = z; gaps = []
    for k in range(1, K + 1):
        Pn = c*P; e = (A.dot(P) - Pn/k)[None, :]; e = e/max(max(abs(x) for x in Pn), mpf(1)); P = Pn
        S = np.vstack([new.dot(A.T), new*c[None, :], e]) if len(new) else e
        new, lo, hi = extend(F, S); F = np.vstack([F, new]); d.append(len(F)); gaps.append((lo, hi))
        if (lo if lo is not None else mpf(1))/hi < MINGAP or (lo is not None and lo < mpf(10)**-30) or (k >= 3 and not len(new)): return d[:-1], gaps     # undecided from here on
    return d, gaps
if __name__ == '__main__':
    for fn in sys.argv[1:]:
        t0 = time.time(); p = int((re.search(r'p(\d+)', fn.split('/')[-1]) or re.search(r'(?:erk|s)(\d+)_', fn.split('/')[-1])).group(1)); n, A, b = read(fn); c = A.sum(axis=1); q = p//2
        one = np.full(n, mpf(1), dtype=object); h = max(abs(x) for x in (b.dot(A) - b*(one - c)))/max(abs(x) for x in b)
        print('%s: %d stages, order %d, residual of D(1) (relative) %s' % ('/'.join(fn.split('/')[-3:]), n, p, mp.nstr(h, 2)))
        dd = {}
        for name, (AA, cc, zz) in (('left', (A, c, one)), ('right', (A.T[::-1, ::-1], (one - c)[::-1], b[::-1]/max(abs(x) for x in b)))):
            # two diagonal changes of basis (they do not change the dimensions): none, and stage i divided by the size of row i of A
            res = []
            for s in (one, np.array([max([abs(x) for x in AA[i]] + [mpf(1)]) for i in range(n)], dtype=object)):
                dk, g = dims(AA*s[None, :]/s[:, None], cc, zz/s, q + 1); res.append((dk, [((lo if lo is not None else mpf(1))/hi, lo if lo is not None else mpf(1), hi) for lo, hi in g]))
            d, gap, use, note = [], [], [0, 1], ''
            for k in range(q + 1):
                have = [i for i in use if len(res[i][0]) > k]
                if not have: break
                i = min(have, key=lambda i: (res[i][0][k], -res[i][1][k][0]))
                if len(have) < 2 or res[have[0]][0][k] != res[have[1]][0][k]:
                    if use == [0, 1]: note = '; only one scaling from degree %d on (%s)' % (k + 1, ' / '.join(str(r[0][k:]) for r in res)); use = [i]
                    if res[i][1][k][0] < mpf(10)**20: break
                d.append(res[i][0][k]); gap.append((res[i][1][k][0], k + 1) + res[i][1][k][1:])
            dd[name] = d; w = min(gap); df = [d[k + 1] - d[k - 1] for k in range(9, len(d) - 1)]; bad = [k + 9 for k, x in enumerate(df) if x < 5]
            print('  %-5s d_5..d_%d = %s  smallest gap 1e%d, degree %d (%s / %s)%s;  d_(k+2)-d_k, k = 9..: %s  %s%s' % (name, len(d), d[4:], int(mp.log10(w[0])), w[1], mp.nstr(w[2], 2), mp.nstr(w[3], 2), note, df, 'VIOLATION at k = %s' % bad if bad else 'OK' if df else 'no pair', '' if len(d) == q + 1 else '  UNDECIDED from degree %d on' % (len(d) + 1)), flush=True)
        m = q - (p % 2 == 0)
        if len(dd['left']) >= q and len(dd['right']) >= m: v = q + 1 + dd['left'][q - 1] + dd['right'][m - 1]; print('  (q+1) + d_q + dh_%d = %d <= %d stages: %s' % (m, v, n, v <= n))
        print('  norms of products before normalization: smallest kept %s, largest taken as 0: %s;  %.0f s' % (mp.nstr(RAW[0], 2), mp.nstr(RAW[1], 2), time.time() - t0), flush=True); RAW[:] = [mpf(1), mpf(0)]
