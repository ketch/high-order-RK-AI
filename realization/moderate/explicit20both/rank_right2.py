"""rank_right2.py SEED: dimension of the family of U(9) after 20' (special right end, opening of the 47-stage record) at a generic
point: all nodes of 16'..20' free, functionals random in the admissible spaces; parameters = nodes, coordinates of the functionals
(one fixed per stage), the five hidden parameters, the unit dR.  Rank of the Jacobian of the projector onto U(9) [N]."""
import sys, random
from right20 import *
D = load(); rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1); H0 = [mpf(t) for t in ('0.31','0.72','0.23','0.41','0.57')]
ORD = [o for o, _, _ in D['stages']]; Y0 = [mpf(y) + mpf(rng.uniform(-.05, .05)) for _, y, _ in D['stages']]
DIM = []; S, W, _ = build(D, H0, stages=[])
for o, y in zip(ORD, Y0): B, same = admissible(S, o, y); assert not same; DIM.append(len(B)); a = [mpf(rng.uniform(-1, 1)) for _ in B]; S.stage(y, o, [mp.fsum(a[k]*B[k][d] for k in range(len(B))) for d in range(o+1)])
A0 = [[mpf(rng.uniform(-1, 1)) for _ in range(m-1)] for m in DIM]
def F(p, j=9):
    i = 0; S, W, _ = build(D, p[-6:-1], stages=[])
    for s_, o in enumerate(ORD):
        y = p[i]; i += 1; a = [mpf(1)] + list(p[i:i+DIM[s_]-1]); i += DIM[s_]-1; B, same = admissible(S, o, y); S.stage(y, o, [mp.fsum(a[k]*B[k][d] for k in range(len(B))) for d in range(o+1)])
    assert len(S.U(8)) == 0 and len(S.U(9)) == 4; return u9proj(S, p[-1], j)
P = []
for y, a in zip(Y0, A0): P += [y] + a
P += H0 + [mpf(1)]; n = len(P); e = mpf(10)**-30; Jc = []
for i in range(n):
    q = list(P); q[i] += e; fp = F(q); q[i] -= 2*e; fm = F(q); Jc.append([(a-b)/(2*e) for a, b in zip(fp, fm)])
sv = mp.svd_r(mp.matrix(Jc).T, compute_uv=False); print("admissible dims", DIM, "parameters", n); print("singular values", [mp.nstr(s, 3) for s in sv])
gap = [i for i in range(len(sv)-1) if sv[i+1] < sv[i]*mpf(10)**-20]; print("rank (first gap of 20 decades):", gap[0]+1 if gap else None)
