"""List the k best starts of a log (res, c2, gap, maxAb), and the Spearman correlation of log res with log maxAb
over all starts. Usage: python3 nearmiss_b.py k logs..."""
import sys
import numpy as np
k = int(sys.argv[1])
for fn in sys.argv[2:]:
    rows = []
    for line in open(fn):
        if line.startswith('start') and ' res ' in line:
            w = line.split(); d = {w[i]: w[i + 1] for i in range(0, len(w) - 1, 2)}
            rows.append((float(d['res']), float(d['c2']), float(d['gap']), float(d['maxAb'])))
    rows.sort()
    print('==', fn.split('/')[-1], len(rows), 'starts')
    for r in rows[:k]:
        print('   res %.2e  c2 %+.3e  gap %.1e  maxAb %.2e' % r)
