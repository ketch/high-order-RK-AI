"""pc_planted.py: positive control of the residual and of the LM step of solve.py on a planted problem [N]:
random left + middle parameters p0, R* = a fixed 4-dimensional subspace of the B-annihilator of U^L_10(p0) (in V_9 of s);
LM on the left + middle parameters (15) from p0 + perturbation must return to a zero."""
import random, time, os
from hybrid import *
rng = random.Random(5); p = start(rng, 5); IY = 1; pl, pm, pr = split(p)
U, nodes, L, X = leftU10(pl, pm, IY)
# R*: B-annihilator of U in V_9(s), 9-dim coefficient vectors (index 1..9), take a random 4-dim subspace
Ann = null([[mp.fsum(GR[i][j]*u[j] for j in range(N)) for i in range(1, 10)] for u in U], 9); assert len(Ann) == 4, len(Ann)
Rs = [[mpf(0)]+a for a in Ann]
def res(q):
    U, _, _, _ = leftU10(q[:5], q[5:5+NM], IY); return joinres(Rs, U)
p0 = pl+pm; print("residual at the planted point", mp.nstr(max(abs(x) for x in res(p0)), 3))
q = [t*(1+mpf(os.environ.get("PERT", "0.02"))*mpf(rng.uniform(-1, 1))) for t in p0]; t0 = time.time()
q, r, nr = lm(res, q, 25, mpf(10)**-60, lambda it, nr, lam: print("it", it, mp.nstr(nr, 3), mp.nstr(lam, 2), "%.0f s" % (time.time()-t0)))
sv = mp.svd_r(jac(res, q), compute_uv=False); print("singular values of the 20 x 15 Jacobian at the zero", [mp.nstr(s, 3) for s in sv])
