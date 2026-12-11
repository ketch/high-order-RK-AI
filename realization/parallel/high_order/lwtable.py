"""Tables for NOTES 3.6 from scan/lw_c*.jsonl: least depth per order (fewest-layer builds) and its configuration,
and W(D) examples. [M]"""
import json, glob, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from pareto import gbs, lb
R = []
for f in sorted(glob.glob(os.path.join(HERE, 'scan', 'lw_c*.jsonl'))):
    for l in open(f):
        r = json.loads(l)
        if 'error' not in r and r['series_order'] == [r['p'], r['p']]:
            R.append(r)
GBS_STAGES = {p: (p // 2) ** 2 + 1 if p % 2 == 0 else ((p + 1) // 2) * ((p - 1) // 2) + 1 for p in range(4, 101)}
print('| p | least depth | effective stages | layer width W | n | generations | W at that depth (GBS family) | stages of GBS/oddGBS at depth p |')
print('|---|---|---|---|---|---|---|---|')
best = {}
for r in R:
    k = (r['depth'], r['s_eff'])
    if r['p'] not in best or k < (best[r['p']]['depth'], best[r['p']]['s_eff']):
        best[r['p']] = r
for p in sorted(best):
    r = best[p]
    d = r['depth']
    print('| %d | %d | %d | %d | %d | %s | %s (%d) | %d |' % (p, d, r['s_eff'], r['LW'], r['n'], ' '.join('(%d,%d)' % tuple(g) for g in r['gens']),
                                                         r['W'][str(d)][0], gbs(p, d)[0], GBS_STAGES[p]))
if len(sys.argv) > 1:
    print()
    for p in map(int, sys.argv[1:]):
        rs = [r for r in R if r['p'] == p]
        Ds = sorted(set(int(k) for r in rs for k in r['W']))[:14]
        cells = []
        for D in Ds:
            ws = [min(v[0] for k, v in r['W'].items() if int(k) <= D) for r in rs if any(int(k) <= D for k in r['W'])]
            if ws:
                cells.append('D=%d: %d (%d)' % (D, min(ws), gbs(p, D)[0]))
        print('- p = %d: ' % p + ', '.join(cells) + '; counting bound %d at D = p.' % lb(p, p))
