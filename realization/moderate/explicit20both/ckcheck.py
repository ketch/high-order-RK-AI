"""ckcheck.py CKPT IY: at a checkpoint of solve.py, the cosines of the principal angles between the span of the functionals
B(r, .), r in R, and U^L_10(26), in orthonormal Legendre coordinates (all zero at a zero of the join) [N]; left reality checks."""
import sys
from hybrid import *
p = [mpf(l) for l in open(sys.argv[1]) if l.strip()]; IY = int(sys.argv[2]); pl, pm, pr = split(p)
U, nodes, L, X = leftU10(pl, pm, IY); Rb, rc = rightR(pr); Tm, Ti = leg(N)
Ul = [list(Ti.T*mp.matrix(u)) for u in U]; Ph = [list(Tm*mp.matrix([mp.fsum(r[i]*GR[i][j] for i in range(10)) for j in range(N)])) for r in Rb]
QU, _ = onb(Ul, N); QP, _ = onb(Ph, N); M = mp.matrix([[mp.fsum(a*b for a, b in zip(u, v)) for v in QU] for u in QP])
print("cosines", [mp.nstr(s, 3) for s in mp.svd_r(M, compute_uv=False)], " old residual", mp.nstr(nrm2(joinres(Rb, U)), 3) if False else "")
di, x8 = LF.left_checks(pl[0], 2, 1, pl[1], pl[2], pl[3]); print("left di", mp.nstr(di, 3), "real x8", len(x8), "k x3 x4 x5 d", [mp.nstr(t, 5) for t in pl], "middle nodes", [mp.nstr(t, 4) for t in nodes], "right nodes", [mp.nstr(t, 4) for t in rc[-5:]])
