"""Numerical check [N] of the two rational-cubic scale-zero groups (X = 1-k, D = T = 1/2, s = 7, 9): follow the
branch through each of the 3 + 3 centers at c = 1e-6, 1e-7, 1e-8 (times a phase) with the original equations."""
import sys
import mpmath as mp
from follow import model, branch
M = model(sys.argv[1] + '/iib_eqs.json')
ph = mp.expj(0.3)
zs = [ph * mp.mpf(10) ** -6, ph * mp.mpf(10) ** -7, ph * mp.mpf(10) ** -8]
for poly, s0 in [([10, -7, 7, -1], 7), ([6, -9, -3, 1], 9)]:
    for k0 in mp.polyroots(poly, maxsteps=200, extraprec=200):
        res, out = branch(M, lambda z: [k0, 1 - k0, mp.mpf(1) / 2], lambda z: z, (k0, 1 - k0), zs, 's=%d' % s0)
        st = out[0][3]
        print(res['label'], 'k*', mp.nstr(k0, 12), 'tau order', [round(v, 5) for v in res['tau']],
              'k-k* order', [round(v, 5) for v in res['k-k*']], 's', mp.nstr(res['last']['s'], 8),
              'beta', mp.nstr(res['last']['beta'], 8), 'membership', '%.1e' % res['membership'])
