"""Free marks (order 20: K = 9, e = 8; order 16: K = 6, e = 7): refine every candidate with distinct nodes; the marks are unknowns too.
python3 refine20.py candidates_file out_prefix [dps]"""
import json
from refine import *
f, pre = sys.argv[1], sys.argv[2]; mp.mp.dps = int(sys.argv[3]) if len(sys.argv) > 3 else 140
for ln, l in enumerate(open(f).read().splitlines(), 1):
    c = json.loads(l); e, K, I, br = c['e'], c['K'], c['I'], c['br']; assert K in (6, 9) and I == K - len(c['mk']); s = c['v'][2 + I:7 + I]; N = [0, 1] + c['v'][2:7 + I]
    dist = min(abs(a - b) for i, a in enumerate(N) for b in N[:i]); print("\nline", ln, "least distance %.1e" % dist, "a,d", c['v'][:2], "marks/a", c['mk'])
    if dist < 1e-6: print("  not admissible (equal nodes)"); continue
    q = seedU(SEED[e], e - 3)[0]; U0 = seedU(SEED[e], e); assert len(U0) == 7
    v, _ = start(c, e, I, br, q); fun = lambda u: residual(u, e, I, None, br, q, U0); v = newton(fun, v, verbose=False); r, P, T1, T2, T3, s6 = residual(v, e, I, None, br, q, U0, True); report(P, s6); print("residual", mp.nstr(max(map(abs, r)), 3), flush=True)
    json.dump(dict(e=e, K=K, I=I, br=br, source=f.split('/')[-1], line=ln, dps=mp.mp.dps, v=[mp.nstr(x, 120) for x in v]), open('%s_%d.json' % (pre, ln), 'x'), indent=0)
