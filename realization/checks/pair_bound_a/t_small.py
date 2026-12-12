import sys, time
from own_blocks import System
t=time.time()
S = System(sys.argv[1])
print('built', time.time()-t, 'n', S.n, 'K', S.K, 'd', S.d)
for k in range(1, S.K-1):
    ev, bl = S.level(k)
    print(k, [(B['q'], B['kappa'], B.get('e'), B.get('rank'), B.get('delta')) for B in bl if B['q']>0])
print('total', time.time()-t)
