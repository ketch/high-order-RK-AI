import random, time, sys
import kx, gen
rng = random.Random(int(sys.argv[2])); fam = sys.argv[1]; N = int(sys.argv[3])
cnt = {}
t0 = time.time()
for i in range(N):
    par, Wp = getattr(gen, fam)(rng)
    try: S = kx.Space(Wp)
    except AssertionError as e: continue
    if S.x == 0 or kx.has_monomial(Wp): continue
    dims, V, inf = S.closure(rng)
    kil = (dims[-1] if dims else 0) == S.m
    cnt[(S.b, S.x, kil)] = cnt.get((S.b, S.x, kil), 0) + 1
    if kil and S.b >= 3: print(par, S.x, S.b, dims, flush=True)
print(sorted(cnt.items()), '%.1fs' % (time.time() - t0))
