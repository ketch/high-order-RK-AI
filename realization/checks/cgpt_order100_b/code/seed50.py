"""Check B, order 100: the order-50 seed predictor (seed 3, 124 rows) over Q.

Uses engine50.py, which is the order-50 check-B reimplementation (realization/checks/cgpt_order50_b/code/engine.py,
copied unchanged) of cgpt/order50/predictor.py.  Writes the exact stage data as JSON.

Usage: python3 seed50.py OUT.json DATADIR      (DATADIR contains dense5.json from cgpt/order50, read as data)
"""
import json
import sys
import time

import engine50

t0 = time.time()
s = engine50.predictor(sys.argv[2])
assert len(s.k) == 124 and s.marks(24) == [0, 119, 120, 121, 122, 123], s.marks(24)
json.dump({'stages': engine50.dump(s)}, open(sys.argv[1], 'w'))
print('seed predictor: stages', len(s.k), 'marks', s.marks(24), 'time %.1f s' % (time.time() - t0), flush=True)
