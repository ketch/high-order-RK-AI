"""Search for solutions of the reduced system with prescribed stage orders: a starting block of z stages in layer p-4 (order 1),
then stages of order Q (optionally a second block of order Q and then order Q2).
usage: python3 search_boost.py s p seconds seed out.jsonl Q [Q2]"""
from search_layers import *
def lay(rng, s, p, Q, Q2, lm_):
    D = p - 4; z = int(rng.integers(max(2, Q), Q + 4)); n = s - 1 - z; nB = int(rng.integers((p - 1) // 2, (p - 1) // 2 + 4))
    if n - nB < D - 1: return None
    mid = n - nB; cuts = np.sort(rng.integers(0, mid + 1, D - 2)) if D > 2 else []; L = [D] * z
    for k in range(mid): L.append(max(1, D - 1 - int((np.asarray(cuts) <= k).sum())))
    L += [0] * nB
    for _ in range(int(rng.integers(0, 4))):   # local changes after the block
        k = int(rng.integers(z, s - 2)); L[k] = int(np.clip(L[k] + rng.integers(-1, 2), 0, D - 1))
    L = [max(lm_[i + 2], v) for i, v in enumerate(L)]; q = {}
    for i, v in enumerate(L):
        if v < D: q[i + 2] = Q
    if Q2:
        l2 = int(rng.integers(0, D - 1))
        for i, v in enumerate(L):
            if v <= l2: q[i + 2] = Q2
    return tuple(int(v) for v in L), q
if __name__ == "__main__":
    s, p = int(sys.argv[1]), int(sys.argv[2]); T = float(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4])); out = open(sys.argv[5], 'a')
    Q = int(sys.argv[6]); Q2 = int(sys.argv[7]) if len(sys.argv) > 7 else 0
    lm_ = {i: min(p - 4, lmin(i, p)) for i in range(2, s + 1)}; t0 = time.time(); n = ok = 0; good = []; res = []
    while time.time() - t0 < T:
        if good and rng.random() < .3: L, q = good[rng.integers(len(good))]
        else:
            a = lay(rng, s, p, Q, Q2, lm_)
            if a is None: continue
            L, q = a
        S = Solver(s, p, L, q)
        for _ in range(8):
            r, x = S.run(rng); n += 1; res.append((r, L))
            if r < 1e-11:
                ok += 1; good.append((L, q)); out.write(json.dumps(dict(s=s, p=p, L=L, q=q, r=r, x=list(x))) + '\n'); out.flush()
    res.sort(key=lambda t: t[0]); print('s', s, 'p', p, 'starts', n, 'successes', ok)
    for r in res[:5]: print(r)
