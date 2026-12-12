"""Order 22 with 56 stages: second part and join. Adapted from ../orders16_21_exact/b21.py. 24 equations in 24 unknowns (nothing eliminated), own stages, own join.
Changes: the four normalized marks are the balls computed by p22.py, so every test is uniform in them; six marks, dense order 11, 30 predictor stages.
Variable q: physical reversed time. usage: b22.py CHAIN.json OPENING.json PRED.pkl search/solutions/s56_p22_cgpt.txt BITS OUT [controls]"""
import sys, json, pickle
from ball import *
from ball import D as Dual
import spans
Fr = Fraction; small = spans.small
setprec(int(sys.argv[5])); dat = json.load(open(sys.argv[1])); mk = list(map(Fr, dat['marks'])); d0 = Fr(dat['d']); PR = [[[arb(m)+arb(0, arb(q)) if q != '0' else arb(m) for m, q in r] for r in M] for M in pickle.load(open(sys.argv[3], 'rb'))]; ratios = PR[2][0]; nodes = [Fr(x)*d0 for x in dat['x']]; x1 = R(nodes[0]); assert len(nodes) == 6 and len(ratios) == 4; print('marks (balls):', *[t.str(25) for t in ratios], '; radii', *[t.rad().str(2, radius=False) for t in ratios], '; distance from the marks of the stored data', *[small(abs(t-R(m/mk[0]))) for t, m in zip(ratios, mk[1:])])
quint = [48, -346, 72, 723, -738, 216]; kk = newton(lambda v: [ev([R(c) for c in quint], v[0])], [R('0.1493')], 10, log=lambda s: 0); K = krawczyk(lambda v: [ev([R(c) for c in quint], v[0])], kk, '1e-600')[0]; assert K > R('0.149') and K < R('0.150'); print('k =', K.str(30))
# ---------- opening: v0, g, L0, L1, L2 (unit s); the identity itself is exact, open21.py ----------
h = J(mul([R(0), R(1)/2, -R(3)/2, R(1)], lin(K))); e_ = (72*K**3-108*K**2+12*K+12)/(6*K**4-10*K**3+3*K**2); v0s = [R(0), R(1)]+[e_*h[j]/(j-1) for j in range(2, 6)]
oms = J(v0s); us = J(oms); as_ = comb((R(1), shift(v0s)), (R(-2), oms)); Ls = [shift(as_), as_, us, shift(us), J(us)]; g_ = lambda f, j: f[j] if j < len(f) else R(0)
xs_ = [r[0] for r in solve([[g_(f, j) for f in Ls] for j in range(4, 9)], [[-g_(shift(as_, 2), j)] for j in range(4, 9)])]; gP, gM = -xs_[0], xs_[1]; L0, L1, L2 = 2*xs_[0]-xs_[2], 4-xs_[3], -4-xs_[4]; gs = [gM, -gP, R(1)]; bs_ = mul(gs, v0s)
print('[N] s b - 2Jb - L0 u - L1 s u - L2 Ju:', small(max(abs(t) for t in comb((R(1), shift(bs_)), (R(-2), J(bs_)), (-L0, us), (-L1, shift(us)), (-L2, J(us)))))); assert L0.abs_lower() > 0
NM = 'd a x2 x3 x4 x5 x6 y1 y2 b1 rh th al be X k1 k3 k4 z21 z31 z32 z41 z42 z43'.split()
def functionals(a, xs, n=22):
    pi = prod(*[[1-m, R(-1)] for m in [R(0), a]+[a*R(t) for t in ratios]]); top = [dot(pi, [Fr(1, i+j+1) for j in range(len(pi))]) for i in range(n)]; fs = [top]
    for x in reversed(xs): f = fs[0]; fs.insert(0, [f[i+1]-x*f[i] for i in range(len(f)-1)])
    return fs                                             # fs[0..6]
def polys(v):
    d, a, x2, x3, x4, x5, x6, y1, y2, b1, rh, th, al, be, X, k1, k3, k4 = v[:18]; p = pows(1/d, 8)
    un = lambda f, w: [c*t*w for c, t in zip(f, p)]; u = un(us, d*d); b = un(bs_, d*d); N = J(u); Jb = J(b)         # f(q/d) times a power of d: u = J^2 v0(q/d), b = (q^2-Pdq+Md^2) v0(q/d)
    c = comb((R(1), b), (rh, u), (th, shift(u)), (al, N), (be, Jb)); Dp = comb((R(1), b), (-b1, u)); E = J(Dp); U = [J(c), comb((R(1), shift(c)), (-X, c)), comb((R(1), J(E)), (-k1, c)), comb((R(1), J(N)), (-k3, E), (-k4, c))]
    return u, b, N, E, c, U
def system(v):
    d, a, x2, x3, x4, x5, x6, y1, y2, b1, rh, th, al, be, X, k1, k3, k4, z21, z31, z32, z41, z42, z43 = v; fs = functionals(a, [x1, x2, x3, x4, x5, x6]); u, b, N, E, c, U = polys(v); JU = [J(f) for f in U]
    eq = [b1+rh+th*y1, 2*b1+L2+(al+be*b1)*y1, y1*(b1-L1)-d*L0, th*y1*y2-d*L0]; Z = {0: [], 1: [], 2: [z21], 3: [z31, z32], 4: [z41, z42, z43]}
    for f, g in zip(U, JU): eq.append(ap(fs[0], f)); eq += [ap(fs[i], g)+dot(Z[i], [ap(fs[j+1], f) for j in range(len(Z[i]))]) for i in (1, 2, 3, 4)]
    return eq
def start():
    d, a, xs = R(d0), R(mk[0]), list(map(R, nodes)); fs = functionals(a, xs); z = R(0); u, b, N, E, c, U = polys([d, a]+xs[1:]+[z]*11); g = lambda i, f, k=1: (g(i, J(f), k-1) if k else ap(fs[i], f))
    B_ = [u, shift(u), N, J(b)]; fn = [lambda t: g(0, t), lambda t: g(1, t), lambda t: g(1, t, 2), lambda t: g(2, t, 2)]; rh, th, al, be = [r[0] for r in solve([[f(t) for t in B_] for f in fn], [[-f(b)] for f in fn])]
    b1 = g(1, b, 3)/g(1, u, 3); y1 = d*L0/(b1-L1); y2 = d*L0/(th*y1); v = [d, a]+xs[1:]+[y1, y2, b1, rh, th, al, be]; E, c = polys(v+[z]*4)[3:5]; X = g(0, shift(c), 0)/g(0, c, 0); k1 = g(0, E)/g(0, c, 0); JN = J(N)
    k3, k4 = [r[0] for r in solve([[g(0, E, 0), g(0, c, 0)], [g(1, E), g(1, c)]], [[g(0, JN, 0)], [g(1, JN)]])]; v += [X, k1, k3, k4]; U = polys(v)[5]; out = []
    F_ = [[g(i, f, 0) for f in U] for i in range(5)]; G = [[g(i, f) for f in U] for i in range(5)]
    for i, cols in ((2, [1]), (3, [0, 1]), (4, [0, 1, 2])): out += [r[0] for r in solve([[F_[j+1][q] for j in range(len(cols))] for q in cols], [[-G[i][q]] for q in cols])]
    return [mid(t) for t in v+out]
v = start(); print('24 equations, start: max|F|', small(max(abs(t) for t in system(v)))); v = newton(system, v, 6)
if len(sys.argv) > 7:                                     # negative controls: changes of 1e-40 must be noticed
    eps = R('1e-40')
    def attempt(name, f):
        try: f(); print('   CONTROL', name, ': PASSED')
        except ArithmeticError as e: print('   CONTROL', name, ': rejected,', e)
    attempt('unchanged', lambda: krawczyk(system, v, '1e-95'))
    for i in (0, 9, 23): attempt('center, unknown %s + 1e-40' % NM[i], lambda: krawczyk(system, v[:i]+[v[i]+eps]+v[i+1:], '1e-95'))
    for i in (0, 4, 13, 23): attempt('1e-40 added to equation %d' % (i+1), lambda: krawczyk(lambda w: [x+eps if k == i else x for k, x in enumerate(system(w))], v, '1e-95'))
    for i in range(4): old = ratios[i]; ratios[i] = old+eps; attempt('mark %d + 1e-40' % (i+3), lambda: krawczyk(system, v, '1e-95')); ratios[i] = old
    for i in range(4): old = ratios[i]; ratios[i] = arb(old.mid(), arb('1e-85')); attempt('mark %d known only to 1e-85' % (i+3), lambda: krawczyk(system, v, '1e-95')); ratios[i] = old
    sys.exit()
krawczyk(system, v, '1e-95'); V = krawczyk(system, v, '1e-380')
for n_, t in zip(NM, V): print('     %-4s %s' % (n_, t.str(30)))
print('   distance from the stored data: d', small(abs(V[0]-R(d0))), 'a', small(abs(V[1]-R(mk[0]))), 'x2..x6', small(max(abs(V[2+i]-R(nodes[i+1])) for i in range(5))))
d, a = V[:2]; chain = [x1]+V[2:7]; y1, y2, b1 = V[7:10]; th, X, k3 = V[11], V[14], V[16]; fs = functionals(a, chain); u, b, N, E, c, U = polys(V); y4 = y2+(2*b1+L2)*(1-y2/y1)*k3; T = comb((R(1), shift(u)), (-y1, u))
print('   nodes y1, y2, y4, X =', *[t.str(15) for t in (y1, y2, y4, X)]); chk(V[0]); chk(th)
det = arb_mat([[ap(fs[j], f) for f in U] for j in (1, 2, 3, 4)]).det(); chk(det); print('   det f_i(U_j), i, j = 1..4:', det.str(5), '(nonzero: U has dimension 4 and the chain reaches it)')
# ---------- second part in physical units ----------
O = json.load(open(sys.argv[2])); qv = lambda l: ev([R(Fr(s)) for s in l], K) if l else R(0); disc = qv(O['disc'][0]); assert disc > 0; rt = disc.sqrt(); cv = lambda t: qv(t[0])+rt*qv(t[1]); dp = pows(d, 24)
A = [[cv(t)*d for t in r] for r in O['A']]; C = [cv(t)*d for t in O['c']]; z = [cv(t) for t in O['z']]; rows = [(o, [cv(t)*w for t, w in zip(f, dp)], [cv(t) for t in r]) for o, f, r in O['rows']]
def leftmost(M, r):
    """indices of the first r independent columns (midpoints only; a wrong choice would make the certified solve fail)"""
    T_ = [[mid(x) for x in q] for q in M]; piv = []; rr = []
    for j in range(len(T_[0])):
        if len(piv) == r: break
        cand = [i for i in range(len(T_)) if i not in rr]; i = max(cand, key=lambda i: abs(T_[i][j]))
        if not abs(T_[i][j]) > arb('1e-120'): continue
        for k in cand:
            if k != i: q = T_[k][j]/T_[i][j]; T_[k] = [(s-q*t).mid() for s, t in zip(T_[k], T_[i])]
        piv.append(j); rr.append(i)
    assert len(piv) == r; return piv, rr
worst = arb(0)
def rowfor(use, target, j):
    """the combination of the rows 'use' (independent functionals on P_j) with the functional target; existence is proved in CHECK.md; solved by a regular minor"""
    global worst; m = len(use); _, mono = leftmost([[f[i] for _, f, _ in use] for i in range(j+1)], m); w = [r[0] for r in solve([[f[i] for _, f, _ in use] for i in mono], [[target[i]] for i in mono])]
    worst = max(worst, max(abs(dot(w, [f[i] for _, f, _ in use])-target[i]).mid() for i in range(j+1)))
    return [dot(w, [r[k] if k < len(r) else R(0) for _, _, r in use]) for k in range(len(C))]
def stage(o, x, f, use, prev=None, same=None, nm=''):
    g = rowfor(use, [f[i+1]/(i+1) for i in range(o)], o-1); s = rowfor(use, [f[i+1]-x*f[i] for i in range(o)], o-1) if prev is None else prev
    if same is not None: print('   [N] entry of the multiplication row of %s at stage %d (0 by proof): %s; next entries: %s' % (nm, same+1, s[same].str(3), s[same+1].str(5))); s = list(s); s[same] = R(0)
    m = [R(0) if i == same else q/(x-t) for i, (q, t) in enumerate(zip(s, C))]; A_ = [g[i]+dot(m, [r[i] if i < len(r) else R(0) for r in A]) for i in range(len(C))]
    A.append(A_); z.append(f[0]+dot(m, z)); C.append(x); r = [-q for q in m]+[R(1)]; rows.append((o, f, r)); return r
def dual(deg, pol, vals):
    M = [[g_(p, j) for j in range(1, deg+1)] for p in pol]; cols, _ = leftmost(M, len(M)); s = solve([[r[j] for j in cols] for r in M], [[R(t)-sum(r, R(0))] for t, r in zip(vals, M)]); w = [R(1)]*deg
    for j, t in zip(cols, s): w[j] = 1+t[0]
    return [R(0)]+w
op = {i+1: None for i in range(15)}; e1 = rows[0]; by = [r for r in rows]; r9 = rows[-1]; R11, R12, R13, R14, R15 = rows[-6:-1]; assert [r[0] for r in (R11, R12, R13, R14, R15, r9)] == [7, 7, 8, 8, 8, 9]
stage(8, y1, dual(8, [u, shift(u), N, b, J(b)], [1, y1, 0, b1, 0]), [e1, R11, R12, R13, R14, R15], nm="16'"); R16 = rows[-1]; o8 = [e1, R13, R14, R15, R16]
stage(9, y2, dual(9, U+[c, E, N, T], [0]*7+[1]), o8, nm="17'"); R17 = rows[-1]; stage(9, y1, dual(9, U+[c, E, N], [0]*6+[1]), o8+[R17], same=15, nm="18'"); R18 = rows[-1]
stage(9, y4, dual(9, U+[c, E], [0]*5+[1]), o8+[R17, R18], nm="19'"); R19 = rows[-1]; stage(9, X, dual(9, U+[c], [0]*4+[1]), o8+[R17, R18, R19], nm="20'"); R20 = rows[-1]; o9 = [e1, r9, R17, R18, R19, R20]
rho = rowfor(o9, fs[0][:10], 9)
for i in range(1, 7): rho = stage(10, chain[i-1], fs[i][:11], o9[:10], prev=rho); o9.append(rows[-1])
n2 = len(C); print('   second part: %d stages; [N] largest residual of the overdetermined systems: %s' % (n2, small(worst))); H = [rowfor(o9[:10], [R(int(i == j)) for i in range(10)], 9) for j in range(10)]; print('   ten rows of order >= 9 are independent on P_9 (regular solve): admissible at e = 9')
marks = [R(0), a]+[a*R(t) for t in ratios]; X2 = [1-t for t in C]
for t in rho: chk(t)
for t in X2:
    for m in marks: chk(t-m)
print('   (H3): all %d entries of rho nonzero, smallest %s; smallest distance node - mark %s' % (len(rho), min(abs(t) for t in rho).str(5), min(abs(t-m) for t in X2 for m in marks).str(5))); pairs = [(i+1, j+1) for i in range(n2) for j in range(i) if (C[i]-C[j]).contains(0)]; print('   stages with equal nodes:', pairs, '; smallest other distance', min(abs(C[i]-C[j]) for i in range(n2) for j in range(i) if (i+1, j+1) not in pairs).str(5))
# words for (H1), (H2) and the coefficient rows, all words of length <= 5 and random longer ones [N]
import random; random.seed(1); Af = [r+[R(0)]*(n2-len(r)) for r in A]; w1 = w2 = w3 = arb(0); ctrl = arb(0)
for _ in range(300):
    L_ = random.randint(0, 10); vv, co, dg = list(z), R(1), 0
    for q in range(L_):
        dg += 1
        if random.random() < .5: vv = [dot(Af[i][:i], vv) for i in range(n2)]; co = co/dg
        else: vv = [s*t for s, t in zip(C, vv)]
    for i in range(7):
        t = abs(dot([p*pows(s, i)[i] for p, s in zip(rho, C)], vv)-co*fs[6][L_+i]).mid()
        if L_ <= 9 or i < 6: w1 = max(w1, t)
        else: ctrl = max(ctrl, t)
    if L_ <= 9: w2 = max([w2]+[abs(dot(H[j], vv)-(co if j == L_ else 0)).mid() for j in range(10)])
print('   [N] 300 random words: (H1), (H2) defect', small(w1), '; coefficient rows', small(w2), '; control (i = 6, length 10)', small(ctrl), flush=True)
# ---------- join, written from the text of Theorem E ----------
A1, B1 = PR[:2]; n1 = len(A1); n = n1+n2; assert n1 == 30 and n2 == 26 and len(B1) == 11 and len(marks) == 6
Z = [R(0)]*n; ext = lambda r: list(r)+[R(0)]*(n-len(r)); unit = lambda i: [R(int(i == j)) for j in range(n)]; lc = lambda *s: [dot([q for q, _ in s], [r[j] for _, r in s]) for j in range(n)]; at = lambda Y, t: lc(*zip(pows(t, len(Y)-1), Y)); ms = [0, 19, 26, 27, 28, 29]
A1 = [ext([a*t for t in r]) for r in A1]; Y = [Z]+[ext([t/(a**i*(i+1)) for t in B1[i]]) for i in range(11)]; lag = []
for i, m in enumerate(marks): q = prod(*[lin(t) for j, t in enumerate(marks) if j != i]); lag.append([t/ev(q, m) for t in q])
cor = [lc((R(1), A1[s]), (R(-1), at(Y, m))) for s, m in zip(ms, marks)]; Y = [lc((R(1), Y[k]), *[(lag[i][k], cor[i]) for i in range(6)]) if k < 6 else Y[k] for k in range(12)]
dY = [[t*k for t in Y[k]] for k in range(1, 12)]; Fv = [lc((R(1), unit(s)), (R(-1), at(dY, m))) for s, m in zip(ms, marks)]; Fp = [lc(*[(lag[i][k], Fv[i]) for i in range(6)]) for k in range(6)]; JF = [Z]+[[t/(k+1) for t in Fp[k]] for k in range(6)]
mo = [lc(*[(R(Fr(factorial(i)*factorial(k), factorial(i+k+1))), JF[k]) for k in range(1, 7)]) for i in range(10)]; AA = [list(r) for r in A1]; G = {}
for s in range(n2-1, -1, -1):
    x = X2[s]; zs = rho[s]/prod(*[[x-m] for m in marks])[0]; chk(zs); w = lc(*[(H[i][s], mo[i]) for i in range(10)], *[(Af[l][s], G[l]) for l in range(s+1, n2)]); pos = len(AA)
    AA.append(lc((R(1), at(Y, x)), (1/zs, w))); G[s] = lc((zs, unit(pos)), (-zs, at(dY, x)), (-zs, at(Fp, x)))
bb = lc((R(1), at(Y, R(1))), *[(R(1)/(k+1), Fp[k]) for k in range(6)], *[(z[s], G[s]) for s in range(n2)]); print('   stages: %d + %d = %d; strictly lower triangular: %s; largest radius %s' % (n1, n2, len(AA), all(AA[i][j].is_zero() for i in range(n) for j in range(i, n)), max(t.rad() for r in AA+[bb] for t in r).str(2)))
st = {}
for line in open(sys.argv[4]):
    t = line.split()
    if t and t[0] in ('a', 'b'): st[(int(t[1])-1, int(t[2])-1) if t[0] == 'a' else (n, int(t[1])-1)] = R(t[-1])
rel = lambda x, y: (abs(x-y)/max(arb(1), abs(y))).mid(); print('   scaled distance from s56-p22.txt: A', small(max(rel(AA[i][j], st.get((i, j), R(0))) for i in range(n) for j in range(i))), 'b', small(max(rel(bb[i], st.get((n, i), R(0))) for i in range(n))), '; max|a|', small(max(abs(t) for r in AA for t in r)), 'max|b|', small(max(abs(t) for t in bb)))
cc = [sum(r, R(0)) for r in AA]; e23 = 23*dot(bb, [pows(t, 22)[22] for t in cc])-1; chk(e23); print('   order 23, bush: 23 b c^22 - 1 =', e23.str(10), '(nonzero: the order is exactly 22)', flush=True)
Am = [[mid(t) for t in r] for r in AA]; bm = [mid(t) for t in bb]
with open(sys.argv[6], 'w') as f:
    for i in range(n):
        for j in range(i): f.write('a %d %d %s\n' % (i+1, j+1, Am[i][j].str(310, radius=False)))
    for i in range(n): f.write('b %d %s\n' % (i+1, bm[i].str(310, radius=False)))
print('   all rooted trees by spans:', flush=True); spans.trees(Am, bm, 22, arb('1e-120'))
