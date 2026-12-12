"""Independent 150-digit check of a stored method file (a/b/beta layout): max gamma*|residual| over |t| <= p,
with the stored beta. Usage: python3 check_method.py file p"""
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
c = [mp.fsum(row) for row in A]
print(fn.split('/')[-1], 's', s, 'p', p, 'residual %s' % mp.nstr(r, 3), 'beta entries', len(betad),
      'c =', [mp.nstr(x, 6) for x in c], 'max|A,b| %s' % mp.nstr(max(max(abs(x) for x in row) for row in A + [bb]), 4))
