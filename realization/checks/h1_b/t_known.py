import time
from lemi import *
cases = [(3, [(3,2,0)]), (6, [(3,2,0),(7,2,0)]), (8, [(3,2,1),(7,2,1)]), (8, [(3,2,0),(7,2,1)])]
for k, ch in cases:
    W = chain_space(k, ch); inv = invariants_q(W)
    for p in (31, 37, 43):
        t0 = time.time(); ms = good_prime(W, inv, p)
        if ms is None: print(k, ch, p, 'bad prime'); continue
        ok, tot, rk, lv = ms.lemmaI()
        cl = ms.closure()
        print(k, ch, inv, 'p', p, 'LemI', ok, 'sumN', tot, 'rankR', rk, 'nodes', {c: (L.shape[1], N.shape[1]) for c, (L, N) in lv.items()}, 'closure', cl, '%.2fs' % (time.time()-t0))
