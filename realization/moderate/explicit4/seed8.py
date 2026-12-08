"""11-stage methods of order 8 for linear problems near Cooper and Verner's method: perturb, then least squares.
python3 seed8.py nstarts seed out.jsonl [size of the perturbation]"""
from seedlin import *
from scipy.optimize import least_squares
from real import cv8
import time
ns, sd, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; amp = float(sys.argv[4]) if len(sys.argv) > 4 else 0.1
A, b = cv8(); v0 = np.array([float(x) for r in A for x in r] + [float(x) for x in b]); assert len(v0) == 66; print("residual of Cooper-Verner %.1e" % np.abs(words_res(v0, 11, 8, [])).max())
J0 = jac(v0, 11, 8, []); sv = np.linalg.svd(J0)[1]; print("rank at Cooper-Verner", (sv > 1e-9).sum(), "of", J0.shape, "singular values near the gap", sv[(sv < 1e-2)][:6]); rng = np.random.default_rng(sd); found = 0; t0 = time.time()
for t in range(ns):
    a = amp * 10 ** rng.uniform(-1, .5); v = v0 + a * rng.normal(size=66)
    R = least_squares(words_res, v, jac, args=(11, 8, []), method='lm', max_nfev=600, xtol=1e-15, ftol=1e-15, gtol=1e-15); f = np.abs(R.fun).max()
    if f < 1e-12 and np.abs(R.x).max() < 100:
        found += 1; A, b = unpack(R.x, 11); s = np.linalg.svd(jac(R.x, 11, 8, []))[1]
        print("start", t, "sol %.1e amp %.2f rank %d" % (f, a, (s > 1e-9 * s[0]).sum()), "c", A.sum(1).round(4).tolist(), "b", b.round(5).tolist(), "max %.1f" % abs(R.x).max(), flush=True)
        open(out, 'a').write(json.dumps(dict(Q=8, s=11, nodes=[], v=R.x.tolist())) + '\n')
    if t % 20 == 19: print(t + 1, "starts", found, "found %.0fs" % (time.time() - t0), flush=True)
