"""15-stage seeds of order 10 for linear problems with all weights nonzero, near Stepanov's method: random nodes c_2..c_6.   python3 seeds10.py n seed out.jsonl"""
import sys; sys.dont_write_bytecode = True
import json
from build import stepanov
from moveseed import *
n, sd, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; rng = np.random.default_rng(sd); A, b = stepanov(); v0 = flat(A, b); c0 = unpack(v0, 15)[0].sum(1); k = 0
while k < n:
    w = move(v0, 15, 10, {i: c0[i-1]+rng.uniform(-.06, .06) for i in range(2, 7)}, hmin=.02)
    if w is None: continue
    A, b = unpack(w, 15); c = A.sum(1); k += 1; q = abs(b).min()
    print(k, "c", c.round(4).tolist(), "b", b.round(4).tolist(), "max %.1f min|b| %.1e" % (abs(w).max(), q), flush=True)
    open(out, 'a').write(json.dumps(dict(Q=10, s=15, nodes=[], v=w.tolist())) + '\n')
