"""Independent check of the 47-stage first part (dense order 14) used for order 28 with 89 stages.
Own formulation and own code (python-flint arb / arb_mat only; nothing from ballc.py, predict.py or pred28.py).

Formulation (Lemma A of realization/nonlinear/build/NOTES.md, Section 1), all in monomial moments:
  rows of the order-16 seed: E_0 (order 'infinity'), E_1 (endpoint stage, order 16), mu_k: f -> int_0^1 t^k f (order 15-k, row b c^k);
  ten new stages k of orders 10,11,11,12,12,12,13,13,13,13, node y_k, functional f_k (moments f_k[0..o_k]);
  five evaluation stages (order 14) at the marks x_1..x_5.
  L_k = functionals of the rows of order >= o_k - 1 available before stage k (restricted to P_(o_k - 1)).
Unknowns: y_k, f_k[m], x_i, and the coefficients of every fit (lifted, so all equations are polynomial):
  (J)  f_k[m+1]/(m+1)          - sum_l wJ_k[l] L_l[m] = 0,  m = 0..o_k-1    (f_k J is a combination of L_k: integration predecessor)
  (S)  f_k[m+1] - y_k f_k[m]   - sum_l wS_k[l] L_l[m] = 0,  m = 0..o_k-1    (f_k((t-y_k) .) likewise: multiplication predecessor)
  (E)  x_i^(m+1)/(m+1)         - sum_l wE_i[l] L_l[m] = 0,  m = 0..13       (I_(x_i) is a combination of the rows of order >= 13)
  310 equations, 400 unknowns. 90 of the coordinates (y, f, x) are fixed as parameters: x_1..x_4 and 86 others chosen by a
  pivoted QR (floating point; a choice only). Their values are balls taken from a file (here: ChatGPT's dumped enclosures,
  used only as numbers). Krawczyk's test (own code) proves: for every parameter vector in these balls there is exactly one zero
  in the box. No property of ChatGPT's certificate is used.
Then, on the certified box: the tableau of the 47 stages by Lemma A in ball arithmetic from the seed enclosure (every division
certified), the normalizations z, node separation, the 14 rows of order >= 13 independent on P_13 (front 13: dense order 14),
the dense rows B_0..B_13, the marks; comparison with realization/certify28/data/pred28_exact.json (the input of the join).

usage: python3 -B own_pred.py SEED.txt SEED_EPS DUMP.json PRED28.json OUT.json BITS [control]
  SEED.txt: 'a i j value' / 'b i value' lines; every entry is a ball of radius SEED_EPS*max(1,|value|); b = 0 exactly on the
  dead stages Z = {2..8, 11} (proved in realization/checks/orders16_21_exact, FINDINGS 137).
  control: 'x3+' (parameter x_3 + 1e-40 after Newton), 'eq' (1e-40 added to one equation), 'none'."""
import sys, json, time, pickle
import numpy as np
from flint import arb, arb_mat, ctx
T0 = time.time()
def stamp(): return '[%.0f s]' % (time.time()-T0)
SEEDF, SEPS, DUMPF, P28F, OUTF, BITS = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], int(sys.argv[6])
CONTROL = sys.argv[7] if len(sys.argv) > 7 else 'none'
ctx.prec = BITS
ORD = [10, 11, 11, 12, 12, 12, 13, 13, 13, 13]; NK = len(ORD); NX = 5; K = 13; Q = 16; NS0 = 31
Z_DEAD = [1, 2, 3, 4, 5, 6, 7, 10]                      # zero based: stages 2..8, 11
def ball(m, r): m = arb(m); return arb(m.mid(), arb(r).abs_upper()+m.rad())
def loadx(t):                                          # as loadx of cert2.py / pred28.py: [mid +- 1.0001 rad + 1e-1240 |mid|]
    m = arb(t[0]); return arb(m.mid(), (arb(t[1])*arb('1.0001')+arb('1e-1240')*abs(m)).abs_upper()+m.rad())
def sm(x): return arb(x).abs_upper().str(3, radius=False)
def biggest(v):
    m = arb(0)
    for t in v:
        u = arb(t).abs_upper()
        if u > m: m = u
    return m
def least(v):
    m = None
    for t in v:
        u = arb(t).abs_lower()
        if m is None or u < m: m = u
    return m
def nonzero(x, what):
    if (arb(0) in x) or not x.is_finite(): raise ArithmeticError('not certified nonzero: '+what)
# ---------------- seed rows (functionals) and the list of rows in order of creation ----------------
# a row is (order, kind, index): kind 'E0', 'E1', 'mu' (index k), 'new' (index k), 'ev' (index i)
ROWS0 = [(99, 'E0', 0), (Q, 'E1', 0)]+[(Q-1-k, 'mu', k) for k in range(Q)]
def avail(rows, j): return [r for r in rows if r[0] >= j]
LK, LE = [], []; rows = list(ROWS0)
for k, o in enumerate(ORD): LK.append(avail(rows, o-1)); rows.append((o, 'new', k))
for i in range(NX): LE.append(avail(rows, K)); rows.append((K+1, 'ev', i))
LFIN = avail(rows, K); assert len(LFIN) == K+1
# ---------------- variables ----------------
NAMES = []; IDX = {}
def var(nm): IDX[nm] = len(NAMES); NAMES.append(nm)
for k, o in enumerate(ORD):
    var(('y', k))
    for m in range(o+1): var(('f', k, m))
for i in range(NX): var(('x', i))
NCOORD = len(NAMES)
for k in range(NK):
    for l in range(len(LK[k])): var(('wJ', k, l))
    for l in range(len(LK[k])): var(('wS', k, l))
for i in range(NX):
    for l in range(len(LE[i])): var(('wE', i, l))
NV = len(NAMES)
EQS = [('J', k, m) for k in range(NK) for m in range(ORD[k])]+[('S', k, m) for k in range(NK) for m in range(ORD[k])]+[('E', i, m) for i in range(NX) for m in range(K+1)]
print('unknowns %d (coordinates y, f, x: %d; fit coefficients: %d), equations %d; |L_k| = %s, |L_E| = %s' % (NV, NCOORD, NV-NCOORD, len(EQS), [len(L) for L in LK], [len(L) for L in LE]), flush=True)
INV = {n: arb(1)/n for n in range(1, 40)}
def mom(row, m, V):
    """moment m of the functional of a row, and its derivative entries {var: d}"""
    o, kind, j = row
    if kind == 'E0': return (arb(1) if m == 0 else arb(0)), {}
    if kind == 'E1': return arb(1), {}
    if kind == 'mu': return INV[m+j+1], {}
    if kind == 'new': return V[IDX[('f', j, m)]], {IDX[('f', j, m)]: arb(1)}
    x = V[IDX[('x', j)]]; return x**m, ({IDX[('x', j)]: m*x**(m-1)} if m else {})
def equation(e, V, deriv):
    t, k, m = e; D = {}
    def add(i, d):
        if deriv: D[i] = D.get(i, arb(0))+d
    if t == 'J':
        val = V[IDX[('f', k, m+1)]]*INV[m+1]; add(IDX[('f', k, m+1)], INV[m+1]); L = LK[k]; wn = 'wJ'
    elif t == 'S':
        y = V[IDX[('y', k)]]; fm, fm1 = V[IDX[('f', k, m)]], V[IDX[('f', k, m+1)]]; val = fm1-y*fm
        add(IDX[('f', k, m+1)], arb(1)); add(IDX[('f', k, m)], -y); add(IDX[('y', k)], -fm); L = LK[k]; wn = 'wS'
    else:
        x = V[IDX[('x', k)]]; val = x**(m+1)*INV[m+1]; add(IDX[('x', k)], x**m); L = LE[k]; wn = 'wE'
    for l, row in enumerate(L):
        w = V[IDX[(wn, k, l)]]; mv, md = mom(row, m, V); val -= w*mv; add(IDX[(wn, k, l)], -mv)
        for i, d in md.items(): add(i, -w*d)
    return val, D
def G(V): return [equation(e, V, False)[0] for e in EQS]
def jac(V, act):
    pos = {v: c for c, v in enumerate(act)}; M = arb_mat(len(EQS), len(act))
    for r, e in enumerate(EQS):
        for i, d in equation(e, V, True)[1].items():
            if i in pos: M[r, pos[i]] = d
    return M
# ---------------- start point from the dump (numbers only) ----------------
DU = json.load(open(DUMPF)); P28 = json.load(open(P28F))
PARVAL = {}
for k, (h, y, f) in enumerate(DU['stages']):
    assert h == ORD[k] and len(f) == h+1; PARVAL[('y', k)] = loadx(y)
    for m in range(h+1): PARVAL[('f', k, m)] = loadx(f[m])
for i in range(4): PARVAL[('x', i)] = loadx(DU['marks4'][i])
V = [arb(0)]*NV
for nm, b in PARVAL.items(): V[IDX[nm]] = arb(b.mid())
V[IDX[('x', 4)]] = arb(arb(P28['ratios'][4][0]).mid())          # start value of x_5 only (an unknown here)
# fit coefficients by least squares (normal equations), block by block
def ls_block(L, target, mmax):
    A = arb_mat([[mom(row, m, V)[0] for row in L] for m in range(mmax)]); b = arb_mat([[t] for t in target])
    At = A.transpose(); w = (At*A).solve(At*b, algorithm='approx'); return [arb(w[l, 0].mid()) for l in range(len(L))]
for k, o in enumerate(ORD):
    f = [V[IDX[('f', k, m)]] for m in range(o+1)]; y = V[IDX[('y', k)]]
    for l, t in enumerate(ls_block(LK[k], [f[m+1]*INV[m+1] for m in range(o)], o)): V[IDX[('wJ', k, l)]] = t
    for l, t in enumerate(ls_block(LK[k], [f[m+1]-y*f[m] for m in range(o)], o)): V[IDX[('wS', k, l)]] = t
for i in range(NX):
    x = V[IDX[('x', i)]]
    for l, t in enumerate(ls_block(LE[i], [x**(m+1)*INV[m+1] for m in range(K+1)], K+1)): V[IDX[('wE', i, l)]] = t
print('start: max |G| = %s %s' % (sm(biggest(G(V))), stamp()), flush=True)
# ---------------- choice of the active coordinates (80-digit mpmath; a choice only, certified later by the Krawczyk test) ----------------
Jall = jac(V, list(range(NV))); fitc = list(range(NCOORD, NV))
import mpmath as mp
mp.mp.dps = 80
def tomp(x): return mp.mpf(x.mid().str(80, radius=False))
# per block (the equations of one fit): left null space N of the block's fit columns; N^T (block rows) eliminates the fit coefficients
blocks = {}
for r, e in enumerate(EQS):
    wn = {'J': 'wJ', 'S': 'wS', 'E': 'wE'}[e[0]]; blocks.setdefault((wn, e[1]), []).append(r)
cand = [cc for cc in range(NCOORD) if NAMES[cc][0] != 'x']+[IDX[('x', 4)]]          # last column: x_5 (always active)
Red = []
for (wn, k), rr in blocks.items():
    wc = [IDX[nm] for nm in NAMES if nm[0] == wn and nm[1] == k]
    Lb = mp.matrix([[tomp(Jall[r, cc]) for cc in wc] for r in rr]); U_, S_, V_ = mp.svd_r(Lb, full_matrices=True)
    assert min(S_) > mp.mpf('1e-40'), (wn, k, min(S_))
    Jc = mp.matrix([[tomp(Jall[r, cc]) for cc in cand] for r in rr])
    for q in range(len(wc), len(rr)):
        row = [mp.fsum(U_[i, q]*Jc[i, j] for i in range(len(rr))) for j in range(len(cand))]; nr = mp.sqrt(mp.fsum(t*t for t in row)); Red.append([t/nr for t in row])
need = len(EQS)-len(fitc)-1                          # x_5 is always active
assert len(Red) == need+1, len(Red)
Mc = [[Red[i][j] for i in range(len(Red))] for j in range(len(cand))]          # columns of the reduced Jacobian
piv = []
def take(j):
    nj = mp.sqrt(mp.fsum(t*t for t in Mc[j])); piv.append(j); q = [t/nj for t in Mc[j]]
    for l in range(len(cand)):
        if l not in piv: d = mp.fsum(a*b for a, b in zip(q, Mc[l])); Mc[l] = [a-d*b for a, b in zip(Mc[l], q)]
    return nj
px5 = take(len(cand)-1); pv = []
for step in range(need+1):
    nb = [(mp.sqrt(mp.fsum(t*t for t in Mc[j])), j) for j in range(len(cand)) if j not in piv]; best, bj = max(nb)
    if step == need: nextp = best; break
    pv.append(take(bj))
firstp, lastp = pv[0], pv[-1]; piv = piv[1:]
chosen = [cand[j] for j in piv]
print('active coordinates: x_5 and %d chosen by Gram-Schmidt with column pivoting on the %d x %d reduced Jacobian (fit coefficients eliminated, rows normalized, 80 digits); pivots: x_5 %s, then from %s down to %s' % (need, len(Red), len(cand), mp.nstr(px5, 3), mp.nstr(firstp, 3), mp.nstr(lastp, 3)), flush=True)
ACT = sorted(chosen+[IDX[('x', 4)]])+fitc; assert len(ACT) == len(EQS)
PARS = [c for c in range(NCOORD) if c not in ACT]; assert len(PARS) == NCOORD-(len(EQS)-len(fitc)) and all(NAMES[c] in PARVAL for c in PARS)
print('parameters (%d): x_1..x_4 and %s' % (len(PARS), ' '.join('%s%d[%d]' % (n[0], n[1]+1, n[2]) if len(n) == 3 else '%s%d' % (n[0], n[1]+1) for n in (NAMES[c] for c in PARS) if n[0] != 'x')), flush=True)
print('active coordinates: %s' % ' '.join('%s%d[%d]' % (n[0], n[1]+1, n[2]) if len(n) == 3 else '%s%d' % (n[0], n[1]+1) for n in (NAMES[c] for c in ACT[:len(EQS)-len(fitc)])), flush=True)
# ---------------- Newton with the parameters at their midpoints ----------------
def setact(V, w): V = list(V); [V.__setitem__(c, t) for c, t in zip(ACT, w)]; return V
w = [V[c] for c in ACT]
for it in range(6):
    Vc = setact(V, w); g = G(Vc); Jm = jac(Vc, ACT); d = Jm.solve(arb_mat([[t] for t in g]), algorithm='approx')
    w = [arb((a-d[i, 0]).mid()) for i, a in enumerate(w)]; print('   Newton %d: max|G| %s, max|step| %s %s' % (it, sm(biggest(g)), sm(biggest([d[i, 0] for i in range(len(w))])), stamp()), flush=True)
    if biggest(g) < arb('1e-1100'): break
# test of the hand-written Jacobian: central differences in three fixed directions (all 400 variables moved)
Vc = setact(V, w); Jfull = jac(Vc, list(range(NV))); eps_ = arb('1e-200'); worst_fd = arb(0)
for s_ in range(3):
    dvec = [arb(((7919*(i+1)*(s_+3)) % 23)-11)/11 for i in range(NV)]
    gp = G([a+eps_*b for a, b in zip(Vc, dvec)]); gm = G([a-eps_*b for a, b in zip(Vc, dvec)]); Jd = Jfull*arb_mat([[t] for t in dvec])
    worst_fd = biggest([worst_fd]+[(gp[r]-gm[r])/(2*eps_)-Jd[r, 0] for r in range(len(EQS))])
print('Jacobian test (central differences, step 1e-200, 3 directions in all 400 variables): largest difference %s' % sm(worst_fd), flush=True)
assert worst_fd < arb('1e-300'), 'hand-written Jacobian disagrees with differences'
# ---------------- Krawczyk test with the parameters as balls ----------------
VP = list(V)
for c in PARS: VP[c] = PARVAL[NAMES[c]]
if CONTROL == 'x3+': VP[IDX[('x', 2)]] = VP[IDX[('x', 2)]]+arb('1e-40'); print('CONTROL: parameter x_3 + 1e-40')
x0 = w; n = len(x0); RAD = arb('1e-650'); r = [RAD*max(arb(1), abs(t)) for t in x0]; r = [arb(t.upper()) for t in r]
BX = [arb(a.mid(), t) for a, t in zip(x0, r)]
J0 = jac(setact(VP, x0), ACT); Jmid = arb_mat([[J0[i, j].mid() for j in range(n)] for i in range(n)]); Yb = Jmid.solve(arb_mat([[int(i == j) for j in range(n)] for i in range(n)]), algorithm='approx'); Y = arb_mat([[Yb[i, j].mid() for j in range(n)] for i in range(n)])
print('   midpoint inverse done %s' % stamp(), flush=True)
g0 = G(setact(VP, x0))
if CONTROL == 'eq': g0[17] = g0[17]+arb('1e-40'); print('CONTROL: 1e-40 added to equation 18')
JX = jac(setact(VP, BX), ACT); M = arb_mat([[int(i == j) for j in range(n)] for i in range(n)])-Y*JX
Ymg = Y*arb_mat([[t] for t in g0]); Mr = M*arb_mat([[arb(0, t)] for t in r])
Kx = [-Ymg[i, 0]+Mr[i, 0] for i in range(n)]
norm = biggest([sum((abs(M[i, j]).upper() for j in range(n)), arb(0)) for i in range(n)])
ok = all(abs(Kx[i]).upper() < r[i] for i in range(n))
ratio = max(float((abs(Kx[i]).upper()/r[i]).str(5, radius=False)) for i in range(n))
print('Krawczyk: %d unknowns, %d parameters (balls, largest radius %s); box radius 1e-650 max(1,|x|); max |K - x0|/r = %.3g; row-sum norm of (1 - Y F\') <= %s; max |Y F(x0)| = %s : %s %s' % (n, len(PARS), sm(biggest([VP[c].rad() for c in PARS])), ratio, sm(norm), sm(biggest([Ymg[i, 0] for i in range(n)])), 'PASSED' if ok else 'FAILED', stamp()), flush=True)
if not ok: raise SystemExit('Krawczyk test failed')
if CONTROL != 'none': raise SystemExit('control run: the test passed although it should not')
Zb = [arb(a.mid())+k for a, k in zip(x0, Kx)]          # encloses the unique zero in the box, for every parameter vector
VZ = setact(VP, Zb)
print('enclosure of the zero: largest radius %s (coordinates y, f, x: %s)' % (sm(biggest([t.rad() for t in Zb])), sm(biggest([VZ[c].rad() for c in range(NCOORD)]))), flush=True)
print('   all equations on the enclosure contain 0: %s, largest %s' % (all(arb(0) in t for t in G(VZ)), sm(biggest(G(VZ)))))
# comparison of the coordinates with the dump
dist = []; cont = 0; ov = 0
for c in range(NCOORD):
    if NAMES[c] in PARVAL and c in ACT:
        a, b = VZ[c], PARVAL[NAMES[c]]; dist.append(abs(arb(a.mid())-arb(b.mid()))); cont += b.contains(a); ov += a.overlaps(b)
print('active coordinates against the dumped balls: %d compared, %d overlap, %d inside the dumped ball, largest distance of midpoints %s' % (len(dist), ov, cont, sm(biggest(dist))))
x5 = VZ[IDX[('x', 4)]]; t28 = loadx(P28['ratios'][4]); print('x_5 = %s, radius %s; inside the ball of pred28_exact.json (radius %s): %s; distance of midpoints %s' % (x5.str(30), sm(x5.rad()), sm(t28.rad()), t28.contains(x5), sm(abs(arb(x5.mid())-arb(t28.mid())))))
# ---------------- seed and tableau (Lemma A) ----------------
SA = {}; SB = {}
for line in open(SEEDF):
    s = line.split()
    if not s or s[0] not in ('a', 'b'): continue
    if s[0] == 'a': SA[(int(s[1])-1, int(s[2])-1)] = s[3]
    else: SB[int(s[1])-1] = s[2]
EPS = arb(SEPS)
def sv(s):
    v = arb(s); return arb(v.mid(), (EPS*max(arb(1), abs(v))).upper()+v.rad())
A = [[sv(SA[(i, j)]) if (i, j) in SA else sv('0') for j in range(i)] for i in range(NS0)]
bz = [SB.get(i) for i in Z_DEAD]; print('seed: b on Z in the file:', [x if x is None else '%.1e' % abs(float(x)) for x in bz])
b0 = [arb(0) if i in Z_DEAD else sv(SB[i]) for i in range(NS0)]
c = [sum(r, arb(0)) for r in A]; c[0] = arb(0)
print('seed: sum b - 1 = %s; largest radius of the seed balls %s' % ((sum(b0, arb(0))-1).str(5), sm(biggest([t.rad() for r in A for t in r]+[t.rad() for t in b0]))))
A.append(list(b0)); c.append(arb(1))                 # endpoint stage, node 1 = sum b (order condition of the seed)
NS = NS0+1
def unit(i, n): v = [arb(0)]*n; v[i] = arb(1); return v
ROWVEC = {('E0', 0): unit(0, NS), ('E1', 0): unit(NS0, NS)}
for k in range(Q): ROWVEC[('mu', k)] = [b0[i]*c[i]**k for i in range(NS0)]+[arb(0)]
def rv(row, n): v = ROWVEC[(row[1], row[2])]; return list(v)+[arb(0)]*(n-len(v))
def comb(L, wn, k, n): return [sum((VZ[IDX[(wn, k, l)]]*rv(row, n)[i] for l, row in enumerate(L)), arb(0)) for i in range(n)]
zs, seps, rsum = [], [], []
for k, o in enumerate(ORD):
    n = len(A); y = VZ[IDX[('y', k)]]; f0 = VZ[IDX[('f', k, 0)]]
    g = comb(LK[k], 'wJ', k, n); Rp = comb(LK[k], 'wS', k, n); m = []
    for i in range(n):
        if Rp[i].is_zero(): m.append(arb(0)); continue
        d = y-c[i]; nonzero(d, 'node of new stage %d - node of stage %d' % (k+1, i+1)); seps.append(abs(d)); m.append(Rp[i]/d)
    z = f0+sum(m, arb(0)); nonzero(z, 'z of new stage %d' % (k+1)); zs.append(z)
    row = [(g[j]+sum((m[i]*A[i][j] for i in range(j+1, n)), arb(0)))/z for j in range(n)]
    A.append(row); c.append(y); rsum.append(sum(row, arb(0))-y); ROWVEC[('new', k)] = [-t for t in m]+[z]
    deadm = [i for i in Z_DEAD if not m[i].is_zero()]; assert not deadm, deadm
print('ten new stages: smallest |z| %s, largest |z| %s; m is exactly 0 on the dead stages Z; smallest |y_k - c_i| over the support of m\' %s' % (sm(least(zs)), sm(biggest(zs)), sm(least(seps))), flush=True)
for i in range(NX):
    n = len(A); x = VZ[IDX[('x', i)]]; g = comb(LE[i], 'wE', i, n); A.append(g); c.append(x); rsum.append(sum(g, arb(0))-x); ROWVEC[('ev', i)] = unit(n, n+1)
n = len(A); assert n == 47
print('row sums - nodes of the 15 new stages all contain 0 (Lemma A: g 1 + m c = x z): %s, largest %s' % (all(arb(0) in t for t in rsum), sm(biggest(rsum))))
# front 13: the 14 rows of order >= 13 are independent on P_13; dense rows
MF = arb_mat([[mom(row, d, VZ)[0] for d in range(K+1)] for row in LFIN]); det = MF.det(); nonzero(det, 'det of the 14 rows of order >= 13 on P_13')
Bt = MF.transpose().solve(arb_mat([[int(i == j) for j in range(K+1)] for i in range(K+1)]))     # columns: beta with sum_l beta_l L_l = e_d
B = [[sum((Bt[l, d]*rv(row, n)[i] for l, row in enumerate(LFIN)), arb(0)) for i in range(n)] for d in range(K+1)]
print('det of the 14 functionals of order >= 13 on P_13: %s (nonzero: front 13, dense order 14 by Lemma B)' % det.str(5))
marks = [arb(0), arb(1)]+[VZ[IDX[('x', i)]] for i in range(NX)]
dm = [abs(marks[i]-marks[j]) for i in range(7) for j in range(i)]; [nonzero(t, 'two marks equal') for t in dm]
print('marks 0, 1, x_1..x_5 distinct; smallest distance %s; marks: %s' % (sm(least(dm)), ' '.join(t.str(20) for t in marks[2:])))
eqn = [(i+1, j+1) for i in range(n) for j in range(i) if arb(0) in (c[i]-c[j])]; print('pairs of stages whose nodes are not certified distinct (1-based):', eqn)
print('tableau: largest radius %s, dense rows: largest radius %s, max|a| %s %s' % (sm(biggest([t.rad() for r in A for t in r])), sm(biggest([t.rad() for r in B for t in r])), sm(biggest([t for r in A for t in r])), stamp()), flush=True)
# ---------------- comparison with the input of the join (pred28_exact.json) ----------------
PA = [[loadx(t) for t in r] for r in P28['A']]; PB = [[loadx(t) for t in r] for r in P28['B']]; PR = [loadx(t) for t in P28['ratios']]
assert P28['mark_stages'] == [0, 31, 42, 43, 44, 45, 46] and len(PA) == 47
def cmp(U, W, name):
    pr = [(a, b) for ru, rw in zip(U, W) for a, b in zip(ru, rw)]; ins = sum(b.contains(a) for a, b in pr); ovl = sum(a.overlaps(b) for a, b in pr)
    print('   %s: %d entries; mine inside theirs: %d; overlapping: %d; largest distance of midpoints %s; my largest radius %s, theirs %s' % (name, len(pr), ins, ovl, sm(biggest([arb(a.mid())-arb(b.mid()) for a, b in pr])), sm(biggest([a.rad() for a, b in pr])), sm(biggest([b.rad() for a, b in pr]))))
    return ins == len(pr)
print('comparison with realization/certify28/data/pred28_exact.json (as read by cert2.py, loadx):')
okA = cmp(A, PA, 'tableau A (47 rows)'); okB = cmp(B, PB, 'dense rows B_0..B_13'); okM = cmp([marks[2:]], [PR], 'marks x_1..x_5')
print('ALL my enclosures inside the balls that the join used: %s' % (okA and okB and okM))
def enc(t): return [t.mid().str(1250, radius=False), t.rad().str(5, radius=False)]
json.dump({'A': [[enc(t) for t in r] for r in A], 'B': [[enc(t) for t in r] for r in B], 'marks': [enc(t) for t in marks], 'mark_stages': [0, 31, 42, 43, 44, 45, 46], 'c': [enc(t) for t in c]}, open(OUTF, 'w'))
print('written', OUTF, stamp())
