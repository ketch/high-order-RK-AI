"""Search in a family of layer patterns for order p: a block of z stages of order 1 in layer p-4, then layers in decreasing order with
some local exchanges, with prescribed orders that do not decrease toward the output.
usage: python3 family.py s p seconds seed out.jsonl [seed file with successful patterns]"""
from search_layers import *
def pattern(rng, s, p, good):
    D = p - 4
    if good and rng.random() < .5:      # modify a successful pattern (remove or move entries so that the length is s)
        L, q = good[rng.integers(len(good))]; L = list(L); o = [q.get(i + 2, 1) for i in range(len(L))]
        while len(L) > s - 1: k = int(rng.integers(0, len(L) - 1)); del L[k]; del o[k]
        while len(L) < s - 1: k = int(rng.integers(0, len(L) - 1)); L.insert(k, L[k]); o.insert(k, o[k])
        if rng.random() < .4:
            k = int(rng.integers(0, len(L) - 1)); L[k] = int(np.clip(L[k] + rng.integers(-1, 2), 0, D))
        om = [1]*(D + 1)
        for v in range(D): om[v] = min([b for a, b in zip(L, o) if a == v and b > 1], default=3)
    else:
        z = int(rng.integers(3, 7)); nB = int(rng.integers((p - 1)//2, (p - 1)//2 + 4)); m = s - 1 - z - nB
        if m < D - 1: return None
        mid = list(range(D - 1, 0, -1)) + [int(v) for v in rng.integers(1, D, m - D + 1)]; mid.sort(reverse=True)
        L = [D]*z + mid + [0]*nB; om = [0]*(D + 1); v = 3
        for l in range(D - 1, -1, -1):
            om[l] = v
            if rng.random() < .35 and v < (p + 1)//2: v += 1
    if rng.random() < .3:
        k = int(rng.integers(0, len(L) - 2)); L[k], L[k+1] = L[k+1], L[k]
    L[-1] = 0
    if sum(v == D for v in L) < 2: return None
    L = [max(v, min(D, lmin(i + 2, p))) for i, v in enumerate(L)]
    q = {i + 2: max(3, om[v]) for i, v in enumerate(L) if v < D}
    return tuple(L), q
if __name__ == "__main__":
    s, p = int(sys.argv[1]), int(sys.argv[2]); T = float(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4])); t0 = time.time(); tot = ok = 0; P = {}
    good = []
    if len(sys.argv) > 6:
        for l in open(sys.argv[6]):
            d = json.loads(l); good.append((d['L'], {int(k): v for k, v in d['q'].items()}))
    while time.time() - t0 < T:
        a = pattern(rng, s, p, good)
        if a is None: continue
        L, q = a
        try: S = Solver(s, p, L, q)
        except AssertionError: continue
        key = (L, tuple(sorted(q.items())))
        for _ in range(4):
            r, x = S.run(rng); tot += 1; u = P.get(key, (9, 0, 0)); P[key] = (min(u[0], r), u[1] + 1, u[2] + (r < 1e-11))
            if r < 1e-11:
                ok += 1; open(sys.argv[5], 'a').write(json.dumps(dict(s=s, p=p, L=[int(v) for v in L], q=q, r=float(r), x=list(x))) + '\n'); good += [(L, q)]
    print('s', s, 'p', p, 'starts', tot, 'successes', ok, 'patterns', len(P))
    for k in sorted(P, key=lambda k: (-P[k][2], P[k][0]))[:6]: print(k[0], [v for i, v in k[1]], P[k])
