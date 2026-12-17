"""rank_left.py: dimension of the family of L = U^L_9 after the left end S'' (parameters k, x3, x4, x5, d), by Jacobian rank [N]."""
from hybrid import *
import random
for sd in (1, 2, 3):
    rng = random.Random(sd); pl = start(rng, sd)[:5]
    def F(q): L = LF.Lspace(*LF.leftS(q[0], 2, 1, q[1], q[2], q[3]), q[4]); Q, _ = onb(L, N); return [mp.fsum(u[a]*u[b] for u in Q) for a in range(N) for b in range(a, N)]
    sv = mp.svd_r(jac(F, pl), compute_uv=False); print("seed", sd, "singular values", [mp.nstr(s, 3) for s in sv])
