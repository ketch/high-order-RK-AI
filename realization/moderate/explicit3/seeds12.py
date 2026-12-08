"""19-stage seeds of order 12 for linear problems with all weights nonzero, near a stored method.   python3 seeds12.py METHOD n seed out.jsonl [size]"""
import sys; sys.dont_write_bytecode = True
import json
from info import load
from moveseed import *
f, n, sd, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]; am = float(sys.argv[5]) if len(sys.argv) > 5 else .02
rng = np.random.default_rng(sd); A, b = load(f, 19); v0 = flat(A, b); c0 = unpack(v0, 19)[0].sum(1); k = 0
r = words_res(v0, 19, 12, []); D = jac(v0, 19, 12, []); s = np.linalg.svd(D/np.maximum(np.linalg.norm(D, axis=1), 1e-30)[:, None], compute_uv=False); i = int(np.argmax(s[:-1]/np.maximum(s[1:], 1e-17)*(s[:-1] > 1e-12))); print("residual %.1e" % abs(r).max(), "equations, unknowns", D.shape, "rank", i+1, "gap %.1e %.1e" % (s[i], s[i+1] if i+1 < len(s) else 0), flush=True)
for t in range(10*n):
    w = move(v0, 19, 12, {i: c0[i-1]+rng.uniform(-am, am) for i in (2, 3, 4, 6)}, hmin=.02, h=.5)
    if w is None: print("no", flush=True); continue
    A, b = unpack(w, 19); c = A.sum(1); k += 1
    print(k, "c", c.round(4).tolist(), "b", b.round(5).tolist(), "max %.1f min|b| %.1e" % (abs(w).max(), abs(b).min()), flush=True)
    open(out, 'a').write(json.dumps(dict(Q=12, s=19, nodes=[], v=w.tolist())) + '\n')
    if k == n: break
