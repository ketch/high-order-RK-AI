"""Compare the author's [M] builds (scan/*.jsonl of realization/parallel/high_order; plain pipelines only, modes
double/even/top/dp) with the layer-schedule count of bounds.py for the same generation list and split n.
Reports depth_observed - D_count, and whether W(D) <= ceil(sqrt p)+2 at the spread length D_spread."""
import json, glob, math, sys, os, collections
import bounds
SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'parallel', 'high_order', 'scan')
diffs = collections.Counter()
rows = []
bad = []
wtest = collections.Counter()
for f in sorted(glob.glob(os.path.join(SRC, '*.jsonl'))):
    if os.path.basename(f).startswith('lw_'):
        continue
    for l in open(f):
        r = json.loads(l)
        if 'error' in r:
            continue
        assert r['mode'] in ('double', 'even', 'top', 'dp'), r['mode']
        if r['series_order'] != [r['p'], r['p']]:
            bad.append(('order', r['p'], r['series_order']))
            continue
        p, n = r['p'], r['n']
        gens = [tuple(g) for g in r['gens']]
        W = math.ceil(math.sqrt(p)) + 2
        o = bounds.schedule(p, gens, n, W)
        d = r['depth']
        diffs[d - o['D']] += 1
        if d > o['D']:
            bad.append(('depth above count', p, n, gens, d, o['D']))
        # width at D_spread: W(D) is nonincreasing; use the largest computed D' <= D_spread
        Ds = sorted(int(k) for k in r['W'] if int(k) <= o['D_spread'])
        if Ds:
            Wv = r['W'][str(Ds[-1])][0]
            wtest['W(D\'<=D_spread) <= ceil(sqrt p)+2' if Wv <= W else 'larger (inconclusive: D\' < D_spread)' if Ds[-1] < o['D_spread'] else 'larger at D_spread itself'] += 1
        else:
            wtest['no computed D <= D_spread'] += 1
        rows.append((p, n, r['mode'], d, o['D'], o['D_spread']))
print('builds:', len(rows), ' p range', min(x[0] for x in rows), max(x[0] for x in rows))
print('depth_observed - D_count histogram:', sorted(diffs.items()))
print('width test:', dict(wtest))
print('violations:', bad[:10], len(bad))
