"""fit_own.py B_*.json ...: least-squares fits S_lb(p) = a p^(3/2) + b p + c (and with an extra p^(1/2) term) over all orders p in
several ranges, from the results of own_bounds.py; compares a with 1/(3 sqrt 2).  Also prints S_lb at selected p and compares two
results files (e.g. table g+h <= 60 against <= 80) if given with --cmp A B."""
import sys, json
import numpy as np
a0 = 1/(3*2**0.5)
args = sys.argv[1:]
if args and args[0] == '--cmp':
    A = json.load(open(args[1]))['R']; B = json.load(open(args[2]))['R']
    diff = [p for p in A if A[p] != B.get(p)]
    print('compare', args[1], args[2], 'orders', len(A), 'differences', len(diff), diff[:10]); sys.exit(0)
print('1/(3 sqrt 2) = %.5f' % a0)
for fn in args:
    D = json.load(open(fn)); R = {int(p): v for p, v in D['R'].items()}
    line = '%-22s' % fn.split('/')[-1].replace('.json', '')
    line += ' S_lb(500,1000,2000,5000) = %s' % [R.get(p) for p in (500, 1000, 2000, 5000)]
    for lo, hi in ((500, 2000), (1000, 2000), (1000, 5000), (2000, 5000)):
        if hi not in R: continue
        P = np.array([p for p in range(lo, hi + 1)], float); Y = np.array([R[int(p)] for p in P], float)
        c3 = np.linalg.lstsq(np.column_stack([P**1.5, P, np.ones_like(P)]), Y, rcond=None)[0]
        c4 = np.linalg.lstsq(np.column_stack([P**1.5, P, P**0.5, np.ones_like(P)]), Y, rcond=None)[0]
        line += ' | [%d,%d] a=%.4f b=%.3f (with p^1/2: a=%.4f)' % (lo, hi, c3[0], c3[1], c4[0])
    print(line)
