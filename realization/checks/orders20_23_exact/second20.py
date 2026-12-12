"""Order 20: second part (15 + 5 + 5 stages), hypotheses of Theorem E, 47-stage tableau, all rooted trees. The zero of joint20.py, the predictor of pred20.py, the exact opening of dump.py.
The functionals of 16'..20' are the stored ones plus a correction, as in join21.build. usage: second20.py JOINT.pkl FIRST.json CHAIN.json OPENING.json PRED.pkl search/solutions/s47_p20_cgpt.txt STORED.txt BITS OUT.txt"""
import sys, pickle
from joint20 import *
from pred20 import act, pw
setprec(int(sys.argv[8])); K, A_, D_ = setup(*sys.argv[2:4]); start(A_, D_); V = [loadx(t) for t in pickle.load(open(sys.argv[1], 'rb'))]; VL, V = V[:17], V[17:]; ratios = VL[2:5]; PR = [[[loadx(t) for t in r] for r in M] for M in pickle.load(open(sys.argv[5], 'rb'))]
import joint20 as jt; us, bs, L0, L1, L2, x1c = jt.us, jt.bs, jt.L0, jt.L1, jt.L2, jt.x1c
d, a = V[:2]; ch = [x1c]+V[2:6]; y1, y2, b1 = V[6:9]; th, X_, k3 = V[10], V[13], V[15]; fq = functionals(a, ch, ratios); u, b, N, E, c, U = polys(V); y4 = y2+(2*b1+L2)*(1-y2/y1)*k3; T = sh(u, y1)
Dm = [[ap(fq[j], f) for f in U] for j in (1, 2, 3, 4)]; solve(Dm, [[int(i == 0)] for i in range(4)]); print('   the matrix f_i(U_j), i, j = 1..4, is regular (certified solve); nodes y1, y2, y4, X =', *[t.str(12, radius=False) for t in (y1, y2, y4, X_)])
S = System(sys.argv[4], K); dp = pows(d, 24); fs = [[t/dp[i]*dp[k] for i, t in enumerate(f)] for k, f in enumerate(fq)]          # unit s: f_k(s^i) = f_k(q^i)/d^i, times d^k, so that f_(k-1) = f_k((s-x_k/d) .)
def dual(deg, pol, vals, ref):
    """ref + correction: value 0 on the first polynomials and the value ref(last), or the given multiples, on the others; correction supported on len(pol) monomials"""
    ref = [R(t)*w for t, w in zip(ref, dp)]; k = next(i for i, t in enumerate(vals) if not R(t).has0()); sc = ap(ref, pol[k])/vals[k]; chk(sc); M = [[coef(p, j) for p in pol] for j in range(1, deg+1)]; ids = pick(M, len(pol)); w = solve1([[M[i][l] for i in ids] for l in range(len(pol))], [R(t)*sc-ap(ref, p) for t, p in zip(vals, pol)]); f = list(ref)
    for i, t in zip(ids, w): f[i+1] = f[i+1]+t
    S.log.append('functional of order %d: distance from the stored one %s' % (deg, small(biggest([(x-y)/w for x, y, w in zip(f, ref, dp)])))); return [t/w for t, w in zip(f, dp)]
rf = [s[2] for s in D_['stages']]; R16 = S.stage(8, y1/d, dual(8, [u, shift(u), N, b, J(b)], [1, y1, 0, b1, 0], rf[0]), S.R7); o8 = S.R8+[R16]; R17 = S.stage(9, y2/d, dual(9, U+[c, E, N, T], [0]*7+[1], rf[1]), o8); R18 = S.stage(9, y1/d, dual(9, U+[c, E, N], [0]*6+[1], rf[2]), o8+[R17], same=15)
R19 = S.stage(9, y4/d, dual(9, U+[c, E], [0]*5+[1], rf[3]), o8+[R17, R18]); R20 = S.stage(9, X_/d, dual(9, U+[c], [0]*4+[1], rf[4]), o8+[R17, R18, R19]); o9 = S.R9+[R17, R18, R19, R20]; rho = S.row(o9, fs[0], 9)
for i in range(1, 6): r = S.stage(10, ch[i-1]/d, fs[i][:11], o9[:10], prev=rho); o9.append(r); rho = r[2]
H = [S.row(o9[:10], [R(int(i == k)) for i in range(10)], 9) for k in range(10)]; n2 = len(S.c); print('   ten rows of order >= 9 are independent on P_9 (regular solve): admissible at e = 9; second part: %d stages' % n2)
for l in S.log: print('   ', l)
print('   [N] largest residual of the overdetermined systems', small(S.worst)); eq = [(i+1, k+1) for i in range(n2) for k in range(i) if (S.c[i]-S.c[k]).has0()]; print('   stages with equal nodes:', eq, '; smallest other distance (physical)', small(least([(S.c[i]-S.c[k])*d for i in range(n2) for k in range(i) if (i+1, k+1) not in eq])))
words(S, rho, fs[5], 5, 9, 10, H); marks = [R(0), a]+[a*t for t in ratios]; A, bb = join(S, rho, H, d, marks, [0, 13, 19, 20, 21], PR[0], PR[1], a, 9, 1/dp[5]); n = len(bb); assert n == 47
print('   largest distance, relative to max(1, |a|): from s47-p20.txt %s; from the stored numerical method %s' % (small(compare(A, bb, sys.argv[6])), small(compare(A, bb, sys.argv[7])))); cc = [dot([R(1)]*len(r), r) if r else R(0) for r in A]; e = 21*dot(bb, pw(cc, 20))-1; chk(e); print('   21 b c^20 - 1 = %s: nonzero, the order is exactly 20; max|a|, |b|: %s, %s' % (e.str(12), small(biggest([x for r in A for x in r])), small(biggest(bb))))
with open(sys.argv[9], 'w') as f:
    for i, r in enumerate(A): f.writelines('a %d %d %s\n' % (i+1, j+1, x.mid().str(310, radius=False)) for j, x in enumerate(r))
    f.writelines('b %d %s\n' % (i+1, x.mid().str(310, radius=False)) for i, x in enumerate(bb))
print('   [N] all rooted trees by spans:', flush=True); trees(A, bb, 20, -600)
