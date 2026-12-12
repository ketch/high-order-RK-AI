"""Re-read the author's insertion logs (pair_bound/logs/ws/ins_*.log): for each insertion line, compute from the printed
orders and new-level ranges the levels at which each inserted stage is rho-new (new at j and j <= h - 2), and whether
the two stages are rho-new at a common level. Also tallies the printed same-block lists. Check B of pair_bound."""
import re, sys
from collections import Counter
pat = re.compile(r"a=(\d+) H=(\d+) node=(\S+) orders=\((\d+), (\d+)\) new levels \[(\d*)\]\.\.\[(\d*)\] / \[(\d*)\]\.\.\[(\d*)\]: same-block rho levels \(k, rank_y, q, kappa, e, rank\) (\[.*?\]); excess levels (\d+)")
tot = Counter()
for f in sys.argv[1:]:
    c = Counter()
    for line in open(f):
        if not line.startswith('a='):
            continue
        m = pat.match(line)
        if not m:
            raise RuntimeError('unparsed: ' + line[:200])
        a, H, node, h1, h2, l1a, l1b, l2a, l2b, sb, ex = m.groups()
        h1, h2 = int(h1), int(h2)
        c['insertions'] += 1
        c['node ' + node] += 1
        if sb != '[]':
            c['same-block nonempty'] += 1
        if int(ex):
            c['excess'] += 1
        if not l1a or not l2a:
            c['a stage new nowhere'] += 1
            continue
        r1 = set(range(int(l1a), min(int(l1b), h1 - 2) + 1))
        r2 = set(range(int(l2a), min(int(l2b), h2 - 2) + 1))
        if len(r1): c['s1 rho-new somewhere'] += 1
        if len(r2): c['s2 rho-new somewhere'] += 1
        ov = r1 & r2
        c['common rho-new levels=%d' % len(ov)] += 1
        c['(h2-h1)=%d' % (h2 - h1)] += 1
    print(f, dict(c))
    tot.update(c)
print('TOTAL', dict(tot))
