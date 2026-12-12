"""Saturated exact blocks (dim ker sigma = q - rank sigma = kappa + e) in the stored plays: kappa, q, rank, level k
relative to the top K. usage: python3 -B satur.py FILES"""
import sys
from collections import Counter
import pairs
cnt = Counter()
for f in sys.argv[1:]:
    try:
        K, n, c, h, levels = pairs.level_data(f)
    except ValueError:
        continue
    for L in levels:
        for B in L['blocks']:
            if B['q'] == 0:
                continue
            dker = B['q'] - B['rank']
            sat = dker == B['kappa'] + B['e']
            cnt[('blocks', 'K-k=%d' % min(K - L['k'], 6))] += 1
            if sat:
                cnt[('saturated', 'kappa=%d' % min(B['kappa'], 5), 'K-k=%d' % min(K - L['k'], 6))] += 1
                if B['kappa'] >= 2:
                    print(f.split('/')[-1], 'K', K, 'k', L['k'], 'kappa', B['kappa'], 'e', B['e'], 'q', B['q'], 'rank', B['rank'])
for k, v in sorted(cnt.items()):
    print(k, v)
