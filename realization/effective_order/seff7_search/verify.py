"""150-digit check of a stored method file (lines a i j v / b i v / beta tree v), using checker B's eob.py (trees,
admissible cuts, product) independently of the Julia search code:
  - max over |t| <= p of gamma(t) |(alpha*beta)(t) - (beta*e)(t)| with the stored beta (beta = 0 on order p);
  - classical order: largest q with max_{|t| <= q} |alpha(t) - 1/gamma(t)| < 1e-40;
  - nodes c, smallest node gap, max |A, b|, D(1) defect max_j |(b^T (A + C - I))_j|, b^T A^(s-1) 1 * s!.
Usage: python3 verify.py file p"""
import sys, os
import mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eob
mp.mp.dps = 150
fn, p = sys.argv[1], int(sys.argv[2])
s, Ad, bd, betad = eob.read_method(fn)
A = [[mp.mpf(Ad.get((i + 1, j + 1), '0')) for j in range(s)] for i in range(s)]
bb = [mp.mpf(bd[i + 1]) for i in range(s)]
trees = eob.trees_upto(p)
al = {}; Phi = {}
for l in trees:
    for t in l:
        P = [mp.mpf(1)] * s
        for c in t:
            AP = [mp.fsum(A[i][j] * Phi[c][j] for j in range(s)) for i in range(s)]
            P = [P[i] * AP[i] for i in range(s)]
        Phi[t] = P; al[t] = mp.fsum(bb[i] * P[i] for i in range(s))
be = {t: mp.mpf(betad.get(t, '0')) for l in trees for t in l}
be[()] = mp.mpf(0)
for t in trees[-1]:
    be[t] = mp.mpf(0)
ee = {t: mp.mpf(1) / eob.gamma(t) for l in trees for t in l}
r = max(abs(eob.gamma(t) * (eob.product_exact(al, be, t) - eob.product_exact(be, ee, t))) for l in trees for t in l)
cls = 0
for q, l in enumerate(trees, start=1):
    if max(abs(al[t] - ee[t]) for t in l) < mp.mpf('1e-40'):
        cls = q
    else:
        break
c = [mp.fsum(row) for row in A]
gap = min(abs(c[i] - c[j]) for i in range(s) for j in range(i))
d1 = max(abs(mp.fsum(bb[i] * A[i][j] for i in range(s)) + bb[j] * c[j] - bb[j]) for j in range(s))
v = [mp.mpf(1)] * s
for _ in range(s - 1):
    v = [mp.fsum(A[i][j] * v[j] for j in range(s)) for i in range(s)]
tall = mp.fsum(bb[i] * v[i] for i in range(s)) * mp.factorial(s)
print(os.path.basename(fn), 's', s, 'p', p, 'residual %s' % mp.nstr(r, 3), 'classical order', cls,
      'gap %s' % mp.nstr(gap, 4), 'max|A,b| %s' % mp.nstr(max(max(abs(x) for x in row) for row in A + [bb]), 4),
      'D(1) defect %s' % mp.nstr(d1, 3), 's! b A^(s-1) 1 = %s' % mp.nstr(tall, 6), 'beta entries', len(betad))
print('  c =', ' '.join(mp.nstr(x, 6) for x in c))
