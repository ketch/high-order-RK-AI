"""Starts for fixed layer patterns. A pattern is 'n_D,...,n_0:q_D,...,q_0' (stages per layer, from layer D = p-4 down to 0, and orders).
usage: python3 patterns.py p seconds_per_pattern seed out.jsonl pattern [pattern ...]"""
from search_layers import *
p = int(sys.argv[1]); T = float(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3])); D = p - 4
for a in sys.argv[5:]:
    cnt, qs = [[int(v) for v in u.split(',')] for u in a.split(':')]; assert len(cnt) == len(qs) == D + 1
    L = sum(((D - i,)*c for i, c in enumerate(cnt)), ()); q = {i + 2: qs[D - v] for i, v in enumerate(L) if v < D}; s = len(L) + 1
    S = Solver(s, p, L, q); R = []; t = time.time()
    while time.time() - t < T:
        r, x = S.run(rng); R.append(r)
        if r < 1e-11: open(sys.argv[4], 'a').write(json.dumps(dict(s=s, p=p, L=L, q=q, r=float(r), x=list(x))) + '\n')
    R = np.array(R); print('p', p, 's', s, a, 'equations', S.R.nr, 'unknowns', len(S.fr), 'starts', len(R), 'successes', (R < 1e-11).sum(), 'quantiles 0, .25, .5', np.quantile(R, [0, .25, .5]), flush=True)
