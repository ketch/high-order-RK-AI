"""For every equal-node pair (s1 < s2) of a play: cut intervals [L_s, h_s] of both stages (levels at which the stage
is new), and the rho-new overlap [max(L1, L2), min(h1, h2) - 2]. Only pairs with both orders <= K - 3 are counted
as interior. usage: python3 -B pair_intervals.py FILES"""
import sys
from collections import Counter
import pairs

stat = Counter()
ov = Counter()
for f in sys.argv[1:]:
    try:
        K, n, c, h, levels = pairs.level_data(f)
    except ValueError:
        continue
    newl = {s: [L['k'] for L in levels if L['ev'][s].endswith('+')] for s in range(1, n)}
    pt = pairs.pair_table(K, n, c, h, levels)
    for pr in pt:
        s1, s2 = pr['s1'], pr['s2']
        if not newl[s1] or not newl[s2]:
            stat['a stage never new (order < 1 or old alpha)'] += 1
            continue
        L1, L2 = min(newl[s1]), min(newl[s2])
        h1, h2 = h[s1], h[s2]
        interior = h1 <= K - 3 and h2 <= K - 3
        o = min(h1, h2) - 2 - max(L1, L2) + 1
        key = ('interior' if interior else 'top', 'h2-h1=%d' % (h2 - h1), 'L2-L1=%d' % (L2 - L1))
        stat[key] += 1
        ov[('interior' if interior else 'top', max(o, 0))] += 1
for k, v in sorted(stat.items(), key=lambda kv: -kv[1])[:40]:
    print(k, v)
print("rho-new overlap length:", sorted(ov.items()))
