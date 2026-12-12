"""summary1.py DIR: table of diagnostic 1 from the bounds_big.py outputs DIR/*_S80_K2500.json (orders p = 20..5000)."""
import sys, json, glob
import numpy as np
D = sys.argv[1]
order = ['thm1only', 'stored12', 'none', 'stored', 'thm11', 'H1', 'capk', 'cap0', 'capkF', 'cap0F', 'blkhalf']
R = {}
for sc in order:
    f = glob.glob('%s/%s_S80_K2500.json' % (D, sc))
    if f: R[sc] = {int(p): v for p, v in json.load(open(f[0]))['R'].items()}
def fit(P, Y, cols):
    M = np.column_stack([c(P) for c in cols]); return np.linalg.lstsq(M, Y, rcond=None)[0]
C3 = [lambda x: x**1.5, lambda x: x, lambda x: np.ones_like(x)]
C4 = [lambda x: x**1.5, lambda x: x, lambda x: x**0.5, lambda x: np.ones_like(x)]
PS = (100, 200, 300, 500, 1000, 2000, 5000)
print('| scenario | ' + ' | '.join('p=%d' % p for p in PS) + ' | a [500,2000] | a [1000,5000] | a [2000,5000] | a with p^(1/2), [1000,5000] | b [1000,5000] |')
print('|' + '---|'*(len(PS) + 6))
for sc, r in R.items():
    P = np.array(sorted(r), float); Y = np.array([r[int(p)] for p in P], float)
    fs = []
    for lo, hi, cols in ((500, 2000, C3), (1000, 5000, C3), (2000, 5000, C3), (1000, 5000, C4)):
        m = (P >= lo) & (P <= hi); fs.append(fit(P[m], Y[m], cols))
    print('| %s | ' % sc + ' | '.join(str(r[p]) for p in PS) + ' | %.4f | %.4f | %.4f | %.4f | %.3f |' % (fs[0][0], fs[1][0], fs[2][0], fs[3][0], fs[1][1]))
if 'stored12' in R and 'stored' in R:
    a, b = R['stored12'], R['stored']
    diff = [p for p in sorted(a) if b[p] != a[p]]
    print('stored (table g+h <= 80) vs stored12 (table g+h <= 12, as in bounds13): first order with a larger bound:', diff[0] if diff else None,
          '; orders 101..5000 improved:', sum(1 for p in diff if p > 100), '; gains at 150, 200, 300, 500, 1000:', [b[p] - a[p] for p in (150, 200, 300, 500, 1000)])
    print('stored, orders 101-130:', [b[p] for p in range(101, 131)])
    print('stored12, orders 101-130:', [a[p] for p in range(101, 131)])
print('1/(3 sqrt 2) =', 1/(3*2**0.5))
