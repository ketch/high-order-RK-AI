"""Local search for chain methods with few stages: start from counts that work, then remove stages or move them
between orders. usage: python3 chain_opt.py p seconds seed out.jsonl n_1,...,n_{p-1} [seconds per trial]"""
import sys
from chain import *
p = int(sys.argv[1]); T = float(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3])); cur = [int(v) for v in sys.argv[5].split(',')]
tt = float(sys.argv[6]) if len(sys.argv) > 6 else 5.
assert len(cur) == p - 1
def test(c):
    S = Chain(c); t = time.time(); best = 9
    while time.time() - t < tt:
        r, x = S.run(rng); best = min(best, r)
        if r < 1e-11:
            A, b = S.AB(x); open(sys.argv[4], 'a').write(json.dumps(dict(s=S.s, p=p, counts=list(map(int, c)), r=r, A=A.tolist(), b=b.tolist())) + '\n'); return True, best
    return False, best
t0 = time.time(); Chain(cur).run(rng); ok, b = test(cur)
while not ok and time.time() - t0 < T:
    cur = [v + 1 if rng.random() < .5 else v for v in cur]; ok, b = test(cur); print('grow', cur, sum(cur) + 1, ok, b, flush=True)
fails = {}; seen = 0
while time.time() - t0 < T:
    c = list(cur); i = rng.integers(0, p - 1); c[i] -= 1
    if rng.random() < .5:
        j, k = rng.integers(0, p - 1, 2); c[j] -= 1; c[k] += 1
    equal = rng.random() < .15
    if equal: c[rng.integers(0, p - 1)] += 1
    if min(c) < 1 or tuple(c) == tuple(cur) or fails.get(tuple(c), 0) > 2: continue
    ok, b = test(c)
    if ok: cur = c; print('p', p, 's', sum(c) + 1, [int(v) for v in c], round(time.time() - t0), flush=True)
    else: fails[tuple(c)] = fails.get(tuple(c), 0) + 1
print('final p', p, 's', sum(cur) + 1, [int(v) for v in cur])
