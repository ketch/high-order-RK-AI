"""moves.py RES.json ...: structure of beam systems: move types after the 15-stage opening, layer lengths, stages per order
(number of stages of order exactly j, from the 'orders' list; the first stage has order k), compared with the pipeline
(r_j stages of order j for j <= k, r_j = least r with r(r+1)/2 >= j, Theorem 1 of ../quadratic/construct/NOTES.md)."""
import sys, json
from collections import Counter
T = lambda m: m*(m + 1)//2
def r_(i):
    x = 0
    while T(x) < i: x += 1
    return x
for fn in sys.argv[1:]:
    R = json.load(open(fn)); k = R['k']; log = R['log'][2:]
    kinds = Counter(); lay = Counter(); stages_by = Counter()
    for m in log:
        if m[0] == 'chain':
            kinds['single/chain ' + m[-1] + (' (m=%d)' % m[2] if m[2] > 1 else '') + (' Lc' if m[4] else '')] += m[2]
        elif m[0] in ('layer', 'jchain'):
            kinds[m[0] + ' ' + m[-1]] += m[2]; lay[(m[0], m[2])] += 1
        else: kinds[str(m[0])] += 1
    orders = R['orders'][1:]
    cnt = Counter(orders)
    print('== %s: k = %d, %d stages, d_k = %d' % (fn.split('/')[-1], k, R['stages'], R['d'][k]))
    print('  stages by move kind (after the opening):', dict(kinds))
    print('  layers (kind, length): count:', dict(sorted(lay.items())))
    print('  stages of order j, j = 1..k:', [cnt[j] for j in range(1, k + 1)])
    print('  pipeline r_j            :', [r_(j) for j in range(1, k + 1)])
    d = R['d']; print('  d increments j = 10..k:', [d[j + 1] - d[j] for j in range(10, k)])
    # per-order rate: c_j = d_(j+1) - d_j = number of stages of order exactly j; least squares c_j = al sqrt(j) + be on the middle range
    import numpy as np
    for lo, hi in ((12, k - 3), (16, k - 3), (max(12, k//2), k - 3)):
        J = np.arange(lo, hi + 1); c = np.array([d[j + 1] - d[j] for j in J], float)
        if len(J) < 5: continue
        al, be = np.linalg.lstsq(np.column_stack([np.sqrt(J), np.ones_like(J, dtype=float)]), c, rcond=None)[0]
        rp = np.array([r_(j) for j in J], float); alp, bep = np.linalg.lstsq(np.column_stack([np.sqrt(J), np.ones_like(J, dtype=float)]), rp, rcond=None)[0]
        print('  c_j ~ %.3f sqrt(j) + %.2f on j = %d..%d (implied a = 2 al/3 = %.3f); pipeline r_j on the same j: %.3f sqrt(j) + %.2f (a = %.3f); sum c_j = %d, sum r_j = %d'
              % (al, be, lo, hi, 2*al/3, alp, bep, 2*alp/3, c.sum(), rp.sum()))
