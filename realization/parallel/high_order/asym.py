"""Asymptotic table of the plain pipeline construction (no fewest-layer sequences) (scan*.jsonl, dp*.jsonl): least depth over the configurations built
for each p, the stage count of that configuration, and the least width at D = p + c sqrt(p) (over all configurations;
W(D) <= W(D') for D' <= D), with the counting lower bound and GBS for comparison. [M] (builds modulo P)."""
import json, glob, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from pareto import lb, gbs, SLB, load_scan
R = [r for r in load_scan(sorted(glob.glob(os.path.join(HERE, 'scan', '*.jsonl')))) if not r.get('LW')]   # plain pipelines only
ps = sorted(set(r['p'] for r in R))
cs = (2, 3, 4, 5)
print('| p | least depth d (d - p, (d-p)/sqrt p) | s_eff there | ' + ' | '.join('W at D = p + %d sqrt p (D; GBS; LB)' % c for c in cs) + ' | sqrt p |')
print('|---|---|---|' + '---|' * len(cs) + '---|')
for p in ps:
    rs = [r for r in R if r['p'] == p]
    b = min(rs, key=lambda r: (r['depth'], r['s_eff']))
    cells = []
    for c in cs:
        D = p + int(round(c * math.sqrt(p)))
        ws = []
        for r in rs:
            v = [x[0] for k, x in r['W'].items() if int(k) <= D and x[0] is not None]
            if v:
                ws.append(min(v))
        w = min(ws) if ws else None
        cells.append('%s (%d; %d; %d)' % (w if w is not None else '-', D, gbs(p, D)[0], lb(p, D) if p in SLB else -1))
    d = b['depth']
    print('| %d | %d (%d, %.2f) | %d | ' % (p, d, d - p, (d - p) / math.sqrt(p), b['s_eff']) + ' | '.join(cells) + ' | %.1f |' % math.sqrt(p))
