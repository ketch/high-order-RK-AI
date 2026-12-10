import glob, re, sys, time
from effv import *
mp.dps = 100
M = '../../effective_order/methods/'
rows = []
for fn in sorted(glob.glob(M + '*.txt')):
    name = fn.split('/')[-1]
    s, p = map(int, re.match(r's(\d+)_p(\d+)_', name).groups())
    lin = '_cat' in name or 'd1cat' in name or name.startswith('s7_p7') or name.startswith('s9_p8')
    A, b = load(fn)
    for mode in (['cat', 'full'] if lin else ['full']):
        t0 = time.time()
        al, d1, res = effective_order(A, b, p+1, is_cat if mode == 'cat' else None)
        good = max([res[n] for n in range(2, p+1)] + [d1])
        print("%-34s s=%2d p=%d %-4s  max resid orders<=p: %s  order p+1: %s  first order with resid>1e-30: %s  (%.0fs)" % (
            name, s, p, mode, mp.nstr(good, 2), mp.nstr(res[p+1], 2),
            next((n for n in sorted(res) if res[n] > mpf(10)**-30), None), time.time()-t0), flush=True)
