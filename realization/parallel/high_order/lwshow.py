"""Summary of the layer-width scans (scan/lw_c*.jsonl): order, layer width, effective stages, depth, order test, and
W(D) with the GBS family's width (G) and the counting bound (L)."""
import json, glob, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from pareto import gbs, lb
rows = []
for f in sorted(glob.glob(os.path.join(HERE, 'scan', 'lw_c*.jsonl'))):
    for l in open(f):
        r = json.loads(l)
        if 'error' in r:
            print('ERR', r['p'], r['LW'], r['error'][:80])
            continue
        p = r['p']
        W = {int(k): v[0] for k, v in r['W'].items()}
        rows.append((p, r['LW'], r['s_eff'], r['depth'], r['series_order'], r['n'],
                     ' '.join('%d:%d(G%d,L%d)' % (D, W[D], gbs(p, D)[0], lb(p, D)) for D in sorted(W)[:int(sys.argv[1]) if len(sys.argv) > 1 else 7])))
for x in sorted(rows):
    print(*x)
