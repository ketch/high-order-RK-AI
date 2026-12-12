"""deficiency_own.py (check B of pair_bound, Section 1 'Saturation'): deficiency delta = kappa + e - dim ker S of every exact
block, from check B of block_count's blk_own.analyze (exact e; dim ker S = dim ker J on Q*), not from the author's code.
Reports (1) saturated blocks (delta = 0) with kappa >= 2 over all files given, (2) delta by kappa on interior levels
(K - k >= 4) of the files given after --subset.
usage: python3 -B deficiency_own.py FILES... --subset FILES..."""
import sys
from collections import defaultdict
sys.path.insert(0, '../block_count_b')
import blk_own, la
args = sys.argv[1:]
i = args.index('--subset')
allf, sub = args[:i], set(f.split('/')[-1] for f in args[i + 1:])
sat = defaultdict(int)
inter = defaultdict(list)
nb = 0
for f in allf:
    r = blk_own.analyze(f, la.Fp(blk_own.P_DEFAULT))
    for b in r['blocks']:
        nb += 1
        delta = b['kappa'] + b['e'] - b['kerJ']
        assert delta >= 0
        if delta == 0 and b['kappa'] >= 2:
            sat[(r['file'], b['k'], b['kappa'], b['q'])] += 1
        if r['file'] in sub and r['K'] - b['k'] >= 4:
            inter[b['kappa']].append(delta)
print('blocks', nb)
print('saturated blocks with kappa >= 2 (file, level, kappa, q):', sorted(sat))
for kap in sorted(inter):
    v = inter[kap]
    print(f'interior kappa={kap}: blocks {len(v)} min delta {min(v)} mean {sum(v)/len(v):.2f} delta=0: {sum(1 for x in v if x == 0)}')
