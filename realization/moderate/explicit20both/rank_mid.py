"""rank_mid.py: dimension of the family of U^L_10(26) (left end + five middle moves of order 10) by Jacobian rank [N]."""
import random
from hybrid import *
for sd in (1, 2):
    p = start(random.Random(sd), sd); pl, pm, pr = split(p); q0 = pl+pm
    def F(q): U, _, _, _ = leftU10(q[:5], q[5:], 1); Q, _ = onb(U, N); return [mp.fsum(u[a]*u[b] for u in Q) for a in range(N) for b in range(a, N)]
    sv = mp.svd_r(jac(F, q0), compute_uv=False); print("seed", sd, "parameters", len(q0), "singular values", [mp.nstr(s, 2) for s in sv[:20]])
