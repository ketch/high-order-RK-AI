"""Order 23: second part (15 + 9 + 6 stages), hypotheses of Theorem E, 60-stage tableau, all rooted trees. The zero of adj23.py, the predictor of p23.py, the exact opening of dump.py.
Every condition that a new stage needs (its functional is 0 on J U and (s-x) U, U = kernel before the stage) is evaluated on an explicit basis of U, and the dimension of U after the stage is certified.
usage: second23.py CHAIN.json PRED.pkl ADJ.pkl OPENING.json search/solutions/s60_p23_cgpt.txt STORED.txt BITS OUT.txt"""
import sys, pickle
import adj23 as ad
from adj23 import *
setprec(int(sys.argv[7])); setup(sys.argv[1], sys.argv[2]); start(); V = [loadx(t) for t in pickle.load(open(sys.argv[3], 'rb'))]; dat, ratios, PR, K, u, b, F2, G = ad.dat, ad.ratios, ad.PR, ad.K, ad.u, ad.b, ad.F2, ad.G
d, a, x3, x4, x5, x6, y2, y1 = V[:8]; xs = [ad.X1, ad.X2, x3, x4, x5, x6]; fl = psi(d, a, xs); f, ij, (W2, W3, n1), g, h = objects(V); W1 = ij[1][:11]; W0 = f[0][:11]; st = dat['stages']; mx = lambda L: small(biggest(L))
def basisf(ps, deg, k):
    """k functionals on s P_(deg-1), supported on k + len(ps) monomials, that vanish on the polynomials ps"""
    M = [[coef(p, i) for p in ps] for i in range(1, deg+1)]; ids = pick(M, len(ps)); free = [i for i in range(deg) if i not in ids]; assert len(free) == k; out = []
    for t in free: w = solve1([[M[i][l] for i in ids] for l in range(len(ps))], [-M[t][l] for l in range(len(ps))]); F = [R(0)]*(deg+1); F[t+1] = R(1); [F.__setitem__(i+1, x) for i, x in zip(ids, w)]; out.append(F)
    return out
def triple(n, nz, low, al, r=None):
    """nodes al (given), be, ga from the cubic relation on the plane low; functionals q((s-be) .), q = nz - ga n, nz - r n"""
    M, rhs = [], []
    for p in low: t = sh(p, al); M.append([-ap(n, shift(t)), ap(n, t)]); rhs.append(-(ap(nz, shift(shift(p)))-al*ap(n, shift(shift(p)))))
    s, p = solve1(M, rhs); D = s*s-4*p; w = D.sqrt(); be, ga = (s-w)/2, (s+w)/2; q = comb((R(1), nz), (-ga, n)); rr = ga+1 if r is None else r; chk(rr-ga); print('   triple: sum, product of the two nodes %s, %s; discriminant %s > 0; nodes %s %s %s' % (s.str(8, radius=False), p.str(8, radius=False), D.str(5), *[x.str(12, radius=False) for x in (al, be, ga)])); return [(al, ns(q, be)), (be, q), (ga, comb((R(1), nz), (-rr, n)))]
# first triple: n, nz on P_9 vanish on G and h; n(s t) = nz(t) for t = u, su, b (on Ju, Jb both sides are 0). Modulo the functional of order 9 of the opening two dimensions are left
S = System(sys.argv[4], K); mu9 = S.R9[1][1]; B3 = basisf(G+[h], 9, 3); M = [[coef(t, i) for t in B3] for i in range(10)]; wm = solve1([M[i] for i in pick(M, 3)], [mu9[i] for i in pick(M, 3)]); k0 = 0
for k in (1, 2):
    if abs(wm[k]).mid() > abs(wm[k0]).mid(): k0 = k
chk(wm[k0]); B2 = [B3[k] for k in range(3) if k != k0]; E3 = [[ap(t, shift(p)) for t in B2]+[-ap(t, p) for t in B2] for p in (u, shift(u), b)]; sol = None
for k in range(4):
    try: w = solve1([[r[j] for j in range(4) if j != k] for r in E3], [-r[k] for r in E3]); sol = w[:k]+[R(1)]+w[k:]; break
    except ZeroDivisionError: pass
n, nz = comb((sol[0], B2[0]), (sol[1], B2[1])), comb((sol[2], B2[0]), (sol[3], B2[1])); s1 = triple(n, nz, [u, b], R(st[0][1]))
# second triple: n = n' + t W3, nz = r n' + k W3 on G + <h>
T3 = [J(u), J(b), shift(J(u))]; t, r, k = solve1([[ap(W3, shift(p)), -ap(n1, p), -ap(W3, p)] for p in T3], [-ap(n1, shift(p)) for p in T3]); chk(k-r*t); N2 = comb((R(1), n1), (t, W3)); Z2 = comb((r, n1), (k, W3)); s2 = triple(N2, Z2, F2, R(st[3][1]), r); JF = [J(p) for p in F2]
W1g, W1h = ap(W1, g), ap(W1, h); f1 = comb((W1h, g), (-W1g, h)); y0 = ap(W0, shift(f1))/ap(W0, f1); print('   W1(g), W1(h), W0(f1): %s %s %s; y1, y0 = %s %s' % (small(W1g), small(W1h), small(ap(W0, f1)), y1.str(12, radius=False), y0.str(12, radius=False)))
plan = list(zip([8, 9, 9, 9]+[10]*5, s1+s2+[(y2, W2), (y1, W1), (y0, W0)])); print('   distance of the nine nodes from the stored ones:', mx([x-R(s[1]) for (_, (x, _)), s in zip(plan, st)]))
U = {7: [u, b], 8: [u, shift(u), J(u), b, J(b)], 9: list(ad.U9)}; use = {7: S.R7, 8: list(S.R8), 9: list(S.R9), 10: [S.e1]}; worst = R(0)
def cut(L, F):
    v = [ap(F[:max(map(len, L))] if len(F) >= max(map(len, L)) else F, p) for p in L]; i = max(range(len(L)), key=lambda i: float(abs(v[i]).mid().str(15, radius=False))); chk(v[i]); return [comb((R(1), p), (-v[j]/v[i], L[i])) for j, p in enumerate(L) if j != i]
for (o, (x, F)), ref in zip(plan, st):
    ref = list(map(R, ref[2])); base = [q[1][:o+1] for q in use[o]]+[F[:o+1]]; M = [[q[i] if i < len(q) else R(0) for q in base] for i in range(o+1)]; ids = pick(M, len(base)); w = solve1([M[i] for i in ids], [ref[i] for i in ids]); chk(w[-1]); Fn = [dot(w, r) for r in M]; dist = biggest([p-q for p, q in zip(Fn, ref)])/biggest(ref)
    L = U[o-1]; cv = [ap(Fn, J(p)) for p in L]+[ap(Fn, sh(p, x)) for p in L]; assert all(q.has0() for q in cv); c1 = biggest(cv)/biggest(Fn); row = S.stage(o, x, Fn, use[o-1]); before = len(L)
    for q in (7, 8, 9, 10):
        if q <= o: use[q].append(row)
    for q in (8, 9):
        if q <= o: U[q] = cut(U[q], Fn[:q+1]) if U[q] else U[q]
    print('   stage %d: order %d, node %s; conditions on J U(%d), (s-x) U(%d), dimension %d: all %d balls contain 0, <= %s; distance from the stored functional %s; dimensions of U(8), U(9) after it: %d %d' % (len(S.c), o, x.str(10, radius=False), o-1, o-1, before, len(cv), small(c1), small(dist), len(U[8]), len(U[9])), flush=True)
assert not U[9] and len(use[10]) == 6
G6 = [q[:] for q in fl]; o10 = list(use[10]); Ms = [[q[i] for q in [r[1] for r in o10]+[t[:11] for t in G6[1:6]]] for i in range(11)]; solve(Ms, [[int(i == 0)] for i in range(11)]); print('   e0, five rows of order 10 and psi_1..psi_5 are independent on P_10 (certified solve)')
rho = S.row(o10, G6[0], 10)
for i in range(1, 7): row = S.stage(11, xs[i-1], G6[i][:12], o10[:11], prev=rho); o10.append(row); rho = row[2]
H = [S.row(o10[:11], [R(int(i == k)) for i in range(11)], 10) for k in range(11)]; n2 = len(S.c); print('   eleven independent rows of order >= 10: admissible at e = 10; second part: %d stages; [N] largest residual of the overdetermined systems %s' % (n2, small(S.worst)))
eq = [(i+1, j+1) for i in range(n2) for j in range(i) if (S.c[i]-S.c[j]).has0()]; print('   stages with equal nodes:', eq, '; smallest other distance (physical)', small(least([(S.c[i]-S.c[j])*d for i in range(n2) for j in range(i) if (i+1, j+1) not in eq]))); words(S, rho, G6[6], 6, 10, 11, H)
marks = [R(0), a]+[a*q for q in ratios]; A, bb = join(S, rho, H, d, marks, [0, 19, 26, 27, 28, 29], PR[0], PR[1], a, 10, R(1)); nn = len(bb); assert nn == 60
print('   largest distance, relative to max(1, |a|): from s60-p23.txt %s; from the stored numerical method %s' % (small(compare(A, bb, sys.argv[5])), small(compare(A, bb, sys.argv[6])))); cc = [dot([R(1)]*len(r), r) if r else R(0) for r in A]; e = 24*dot(bb, [pows(x, 23)[23] for x in cc])-1; chk(e); print('   24 b c^23 - 1 = %s: nonzero, the order is exactly 23; max|a|, |b|: %s, %s' % (e.str(12), mx([x for r in A for x in r]), mx(bb)))
with open(sys.argv[8], 'w') as out:
    for i, r in enumerate(A): out.writelines('a %d %d %s\n' % (i+1, j+1, x.mid().str(310, radius=False)) for j, x in enumerate(r))
    out.writelines('b %d %s\n' % (i+1, x.mid().str(310, radius=False)) for i, x in enumerate(bb))
print('   [N] all rooted trees by spans:', flush=True); trees(A, bb, 23, -300)
