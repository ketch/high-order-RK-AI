"""summ_sweep.py LOG: summary of a sweep_t1.py log"""
import sys, json, collections
C = collections.Counter(); keys = set(); bad = []
for l in open(sys.argv[1]):
    r = json.loads(l)
    if 'error' in r: C[('error', r['error'][:80])] += 1; continue
    if r.get('b') != 3 or r.get('mono') or 'block' not in r:
        C[('degenerate (b != 3, monomial, or x != x\' + 4)', 'x', r.get('x'), 'b', r.get('b'), 'mono', r.get('mono'))] += 1; continue
    blk = r['block']
    k = ('b=3', 'x', r['x'], "x'", r['xp'], 'W cap Q = U', r['WcapQ_is_U'], 'block', None if blk is None else blk['ok'],
         'R1', r.get('R1'), 'R2', r.get('R2'), 'levels', tuple(r['levels']), 'killable', r['killable'],
         'degU=degW', r['degU'] == r['degW'], 'ordU-ordW', r['ordU'] - r['ordW'])
    C[k] += 1
    if blk: keys.add((r['par'].get('r'), r['par'].get('d'), r['par'].get('lam')))
    if blk is None or not blk['ok'] or not r.get('R1') or not r.get('R2') or r['killable']: bad.append(r['par'])
for k, v in sorted(C.items(), key=str): print(k, v)
print('distinct parameter triples with a verified block:', len(keys))
lams = collections.Counter(p[2] for p in keys); print('per lam:', dict(lams))
print('b=3 spaces without block or with (R1)/(R2) false or killable:', len(bad), bad[:10])
