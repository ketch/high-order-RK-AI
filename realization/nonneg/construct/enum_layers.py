"""Exhaustive over layer vectors: all vectors with lmin(i) <= L_i <= p-4, L_s = 0, n starts each.
usage: python3 enum_layers.py s p starts part parts out.jsonl"""
from search_layers import *
import itertools
s, p, n, part, parts = map(int, sys.argv[1:6]); out = open(sys.argv[6], 'a'); D = max(0, p - 4); rng = np.random.default_rng(1000 + part)
V = [v + (0,) for v in itertools.product(*[range(min(D, lmin(i, p)), D + 1) for i in range(2, s)])][part::parts]; res = []; N = 0; t0 = time.time()
for v in V:
    if sum(x == 0 for x in v) < (p - 1) // 2 + (p - 1) % 2: continue     # too few nodes for quadrature of degree p-1
    S = Solver(s, p, v); R = []
    for _ in range(n):
        r, x = S.run(rng); R.append(r); N += 1
        if r < 1e-11: out.write(json.dumps(dict(s=s, p=p, L=v, r=r, x=list(x))) + '\n'); out.flush()
    res.append((min(R), v))
res.sort(); print('s', s, 'p', p, 'vectors', len(res), 'starts', N, 'successes', sum(r < 1e-11 for r, v in res), 'seconds', round(time.time() - t0))
for r in res[:6]: print(r)
