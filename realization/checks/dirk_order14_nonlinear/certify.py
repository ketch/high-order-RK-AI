"""Certificate of CHECK.md, Theorem 1.   python3 certify.py METHOD_FILE [OUT_FILE | control NAME]
METHOD_FILE gives starting values only (and the rational numbers that are kept fixed).  Controls: shift moment node k3 pairing diag"""
import sys, time, itertools
import halves
from halves import *
T0 = time.time(); args = sys.argv[1:]; control = args[2] if len(args) > 2 and args[1] == 'control' else None
assert control in (None, 'shift', 'moment', 'node', 'k3', 'pairing', 'diag')
EPS = Q(Fr(1, 10**40)); unit = lambda e: ONE//10**e; NZ = []; fl = lambda x: Fr(val(x).m, ONE)
def need(name, x):                                                          # certified nonzero
    x = val(x); assert not x.has0(), 'not certified nonzero: '+name; NZ.append((abs(x.m)-x.r, name))
def det(M):
    """enclosure of a determinant (Laplace expansion)"""
    return M[0][0] if len(M) == 1 else sum(((-1)**j*M[0][j]*det([r[:j]+r[j+1:] for r in M[1:]]) for j in range(len(M))), z0)
# ---------- starting values (exact rationals from the decimals) ----------
N = 20; A = [[Fr(0)]*N for _ in range(N)]; b = [Fr(0)]*N
for l in open(args[0]):
    w = l.split()
    if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = Fr(w[3])
    if w[0] == 'b': b[int(w[1])-1] = Fr(w[2])
c = [sum(r) for r in A]; d = [A[i][i] for i in range(N)]; h = [1-x for x in c[::-1]]; e = d[::-1]
NAMES = ['a', 'c7', 'c8', 'c9', 'k10', 'c10', 'xi^', 'th^', 'k3^', 'k4^', 'k6^', 'h6^', 'h7^', 'k8^', 'h8^', 'h9^', 'k10^', 'h10^']
P0 = [c[4], c[6], c[7], c[8], d[9], c[9], h[4], 1+(h[3]-h[4])/e[3], e[2], e[3], e[5], h[5], h[6], e[7], h[7], h[8], e[9], h[9]]
k3, k4 = Q(d[2].limit_denominator(10**6)), Q(d[3].limit_denominator(10**6))
print('file', args[0].split('/')[-1], '| a_33 =', d[2].limit_denominator(10**6), '| a_44 =', d[3].limit_denominator(10**6))
def system(p):
    """2+3 node equations, 12 pairings, 3 tree equations"""
    L, E1 = left(p[:6], k3, k4); R, E2 = right(p[6:]); X = pairings(L, R); rows('L', L); rows('R', R); return E1+E2, X, trees3(L, join(L, R))
def relations(L, R):
    """the 4 relations (coefficients) between X, Y, Z that follow from the linear relations in U(7) at both ends"""
    def rel(U, name):
        V = [pad(f, 7) for f in U+[J(f) for f in U]+[[z0]+f for f in U]]; M = [f[1:] for f in V]          # 6 vectors in span(t..t^7), rank 5
        if name not in PICK:
            best = None
            for q in range(6):
                try: p = cols('tmp', [M[i] for i in range(6) if i != q])
                except AssertionError: PICK.pop('tmp', None); continue
                PICK.pop('tmp'); s = solve([[M[i][k] for i in range(6) if i != q] for k in p], [[-M[q][k]] for k in p]); g = max(abs(x[0].m) for x in s)
                if best is None or g < best[0]: best = (g, q, p)
            PICK[name] = best[1:]
        q, p = PICK[name]; s = [x[0] for x in solve([[M[i][k] for i in range(6) if i != q] for k in p], [[-M[q][k]] for k in p])]; s.insert(q, one); return s
    r, s = rel(L['U'], 'relL'), rel(R['U'], 'relR'); out = []
    for k in range(2):                                                       # sum_l al_l X_kl + be_l Y_kl + ga_l Z_kl = 0
        v = [z0]*12
        for l in range(2): v[2*k+l], v[4+2*k+l], v[8+2*k+l] = r[l], r[2+l], r[4+l]
        out.append(v)
    for l in range(2):                                                       # sum_k (al_k+ga_k) X_kl + be_k Y_kl - ga_k Z_kl = 0
        v = [z0]*12
        for k in range(2): v[2*k+l], v[4+2*k+l], v[8+2*k+l] = s[k]+s[4+k], s[2+k], -s[4+k]
        out.append(v)
    return out
# ---------- choice of 8 pairings and of the two fixed parameters (at the center; verified below) ----------
x0 = [Q(v) for v in P0]; system(x0); L, _ = left(x0[:6], k3, k4); R, _ = right(x0[6:]); Rl = relations(L, R)
OUT = max(itertools.combinations(range(12), 4), key=lambda o: abs(det([[r[j] for j in o] for r in Rl]).m))
if control == 'pairing': OUT = (0, 1, 2, 3); print('CONTROL: the four numbers X are declared superfluous')
USE = [j for j in range(12) if j not in OUT]
def full(p): E, X, Y = system(p); return E+[X[j] for j in USE]+Y
G = [f.g for f in full(variables(x0))]; FIX = [j for j in range(18) if j not in cols('free', G)]; VAR = [j for j in range(18) if j not in FIX]
fixed = {j: Q(P0[j]) for j in FIX}                                          # rational numbers with at most 100 digits
print('fixed parameters (the rational numbers given by the file):', ', '.join('%s = %.12f...' % (NAMES[j], P0[j]) for j in FIX)); nm = ['%s%d%d' % (a, k+1, l+1) for a in 'XYZ' for k in range(2) for l in range(2)]
print('pairings that are equations:', *[nm[j] for j in USE], '| that must follow:', *[nm[j] for j in OUT])
def point(v): v = dict(zip(VAR, v)); return [v[j] if j in v else fixed[j] for j in range(18)]
F = lambda v: full(point(v))
x = newton(F, [x0[j] for j in VAR], 5)
if control == 'shift': print('CONTROL: center shifted by 1e-40'); x[3] = x[3]+EPS
if control == 'moment':
    print('CONTROL: int (1-t)^3 t^4 changed by 1e-40 after Newton\'s method'); old = halves.beta; halves.beta = lambda i, j: old(i, j)+(Fr(1, 10**40) if (i, j) == (3, 4) else 0)
print('16 equations (5 nodes, 8 pairings, 3 for the trees) for 16 unknowns')
X = krawczyk(F, x, unit(90), must=control not in ('shift', 'moment'))
if X is None: sys.exit()
if control is None: X = krawczyk(F, x, unit(230))                             # the same zero (unique in the larger box), smaller enclosure
pt = point(X)
if control == 'node': print('CONTROL: c_9 changed by 1e-40 after the certificate'); pt[3] = pt[3]+EPS
if control == 'k3': print('CONTROL: k3^ changed by 1e-40 after the certificate'); pt[8] = pt[8]+EPS
# ---------- hypotheses at the zero ----------
L, E1 = left(pt[:6], k3, k4); R, E2 = right(pt[6:]); Rl = relations(L, R); need('4 x 4 determinant for the other pairings', det([[r[j] for j in OUT] for r in Rl]))
rows('L', L, True); rows('R', R, True); S = join(L, R); t = S['t']
for nme, H in (('left', L), ('right', R)):
    for k, v in H['info'].items():
        if k[0] in 'cn': need(nme+' '+k, v)
    for i, v in enumerate(H['z']): need('%s z of stage %d' % (nme, i+2), v)
    for i in range(10):
        for j in range(i): need('%s node difference %d, %d' % (nme, i+1, j+1), H['x'][i]-H['x'][j])
    C = H['x']; mv = lambda v: [sum((a*u for a, u in zip(r, v)), z0) for r in H['A']]; cv = lambda v: [a*u for a, u in zip(C, v)]
    assert all((a-u).has0() for a, u in zip(mv([one]*10), C))
    m = [u-v*v*v*Fr(1, 3) for u, v in zip(mv([v*v for v in C]), C)]            # degree 3
    W = [m, cv(m), mv(m), cv(cv(m)), cv(mv(m)), mv(cv(m)), mv(mv(m)), cv(cv(cv(m)))]+[mv(cv(cv(m))), cv(mv(cv(m))), mv(mv(cv(m))), mv(cv(mv(m))), mv(mv(mv(m)))]
    p = cols('F6'+nme, [[w[i] for w in W] for i in range(1, 6)]); need('5 x 5 minor of F_6 (%s) on stages 2..6' % nme, det([[W[q][i] for q in p] for i in range(1, 6)]))
for i in range(10):
    for j in range(10): need('c_%d - c_%d' % (i+1, 20-j), L['x'][i]-S['y'][j])
    need('eta_%d' % (20-i), S['eta'][i])
for i in (4, 6, 7, 8, 9): need('t_%d' % (i+1), t[i])
for i in range(1, 10): need('right part of t, stage %d' % (20-i), S['tr'][i])
KC = [ev(KP, v) for v in L['x']]; need('det[t, ct, K(c)] on stages 5, 7, 8', det([[t[i], L['x'][i]*t[i], KC[i]] for i in (4, 6, 7)]))
assert all(ap(L['nu'][s], KP).has0() for s in (8, 9)) or control                # not needed: K is in U(7)
# ---------- tableau ----------
At = [[z0]*N for _ in range(N)]; AL = L['A']; rhs = [[None]*10 for _ in range(6)]; AZ = []; pw = [powers(v, 6) for v in L['x']]; py = [powers(v, 6) for v in S['y']]
for i in range(10): At[i][:10] = AL[i]
for i in range(10):
    rA = [sum((S['rho'][i][k]*AL[k][j] for k in range(j, 10)), z0) for j in range(10)]; A2 = [R['A'][j][i] for j in range(10)]; AZ.append({j: -rA[j] for j in ZS})
    for q, k in enumerate(S['ks']):
        rhs[q][i] = pair(S['f'][i], J(mon(k)))-sum((rA[j]*pw[j][k] for j in range(10)), z0)-sum((A2[j]*py[j][k]*S['eta'][j] for j in range(10)), z0)-sum((AZ[i][j]*pw[j][k] for j in ZS), z0)
    rhs[5][i] = -sum((rA[j]*t[j] for j in WL), z0)-sum((A2[j]*S['tr'][j] for j in range(10)), z0)
    for j in range(10): At[19-i][19-j] = A2[j]
G = solve(S['V'], rhs); eta = [one]*10+S['eta'][::-1]
for i in range(10):
    for j in ZS: At[19-i][j] = AZ[i][j]
    for q, j in enumerate(WL): At[19-i][j] = G[q][i]
At = [[At[i][j]*eta[j]/eta[i] if i != j else At[i][j] for j in range(N)] for i in range(N)]; bt = S['b1']+eta[10:]; nodes = L['x']+S['y'][::-1]
assert all(exact0(At[i][j]) for i in range(N) for j in range(i+1, N)) and all(exact0(bt[j]) for j in ZS)
NZ.sort(); print('%d numbers certified nonzero; the smallest:' % len(NZ), ', '.join('%s %s' % (n_, lg(v)) for v, n_ in NZ[:6]))
print('smallest node difference', lg(min(v for v, n_ in NZ if 'difference' in n_ or n_[:2] == 'c_')), '| det[t, ct, K(c)]', *[lg(v) for v, n_ in NZ if n_[:3] == 'det'], '| determinant for pairings', *[lg(v) for v, n_ in NZ if n_[:3] == '4 x'])
print('explicit stages:', [i+1 for i in range(N) if exact0(At[i][i])], '| row sums equal nodes:', all((sum(At[i], z0)-nodes[i]).has0() for i in range(N)))
print('t_i:', *['%.4g' % float(fl(v)) for v in t+[u/w for u, w in zip(S['tr'], S['eta'])][::-1]])
print('largest radius of a coefficient: A %s, b %s' % (lg(max(v.r for r in At for v in r)), lg(max(v.r for v in bt))))
print('largest distance from the stored tableau: A %s, b %s' % (lg(max((At[i][j]-Q(A[i][j])).mag() for i in range(N) for j in range(i+1))), lg(max((u-Q(v)).mag() for u, v in zip(bt, b)))))
print('max |a_ij| %s, max |b_i| %s' % (lg(max(v.mag() for r in At for v in r)), lg(max(v.mag() for v in bt))), '| time %.0f s' % (time.time()-T0), flush=True)
if control == 'diag': print('CONTROL: a_13,13 + 1e-40, a_13,12 - 1e-40'); At[12][12] = At[12][12]+EPS; At[12][11] = At[12][11]-EPS
# ---------- sanity test (not part of the proof): all rooted trees with the enclosures ----------
trees = []
def forests(m, top):
    if m == 0: yield 1, [one]*N, 0, True; return
    for i in range(top, -1, -1):
        o, g, v, leaf, cat = trees[i]
        if o <= m:
            for gg, w, nl, ct in forests(m-o, i): yield gg*g, [s*u for s, u in zip(v, w)], nl+(not leaf), ct and cat
bad = [0, 0]; tot = [0, 0]; big = 0; bad15 = n15 = 0; TOPO = 15 if control is None else 13                      # controls: orders 1..13 only, to save time
for o in range(1, TOPO+1):
    new = []                                                                 # order 15: only trees with at least two subtrees at the root
    for gg, w, nl, ct in forests(o-1, len(trees)-1):
        cat = ct and nl <= 1; g = gg*o; er = sum((s*u for s, u in zip(bt, w)), z0)*g-1
        if o == 15:
            n15 += 1; bad15 += not er.has0()
            if n15 == 1000: break
            continue
        tot[cat] += 1; bad[cat] += not er.has0(); big = max(big, er.mag())
        if o < 14: new.append((o, g, [sum((At[i][j]*w[j] for j in range(i+1)), z0) for i in range(N)], o == 1, cat))
    trees += new
print('sanity test, orders 1..%d: %d trees; residuals excluding 0: %d of %d caterpillars, %d of %d other trees; largest |residual| bound %s; order 15: %d of %d trees (two or more subtrees) exclude 0' % (min(TOPO, 14), sum(tot), bad[1], tot[1], bad[0], tot[0], lg(big), bad15, n15))
if control is None: assert bad == [0, 0] and sum(tot) == 53272
if len(args) == 2:
    def dec(v, D=110): n = (v.m*10**D+ONE//2) >> P; s = str(abs(n)).rjust(D+1, '0'); return ('-' if n < 0 else '')+s[:-D]+'.'+s[-D:]
    with open(args[1], 'x') as f:
        f.write('# within 1e-109 of an exact DIRK method with 20 stages and order 14 (certify.py)\n')
        for i in range(N):
            for j in range(i+1): f.write('a %d %d %s\n' % (i+1, j+1, dec(At[i][j])))
        for j in range(N): f.write('b %d %s\n' % (j+1, dec(bt[j])))
print('time %.0f s' % (time.time()-T0))
