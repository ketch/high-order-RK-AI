"""Certificate of CHECK.md, Theorem 1.   python3 certify.py METHOD_FILE [OUT_FILE [DIGITS] | control NAME]
METHOD_FILE gives starting values only.  Fixed rational number: c_2/c_4 = 1/3."""
import sys, time
import halves
from halves import *
from start import start
T0 = time.time(); args = sys.argv[1:]; control = args[2] if len(args) > 2 and args[1] == 'control' else None
EPS = Q(Fr(1, 10**40)); unit = lambda e: ONE//10**e; NZ = []; N = NL+NR
def need(name, x):                                                          # certified nonzero
    x = val(x); assert not x.has0(), 'not certified nonzero: '+name; NZ.append((abs(x.m)-x.r, name))
X0, A0, b0 = start(args[0]); print('file', args[0].split('/')[-1], '| fixed: c_2 = c_4/3 | %d bits' % P)
shift = {}                                                                  # control: equation index -> constant that is subtracted
def F(v): return [f-shift[i] if i in shift else f for i, f in enumerate(system(v))]
x = newton(F, [Q(v) for v in X0], 3)
if control: print('CONTROL', control)
if control == 'shift': x[4] = x[4]+EPS
if control == 'moment': halves.beta[3][4] += Fr(1, 10**40)
if control == 'const': shift = {15: EPS}
if control == 'notes':                                                      # not a negative control: the six equations of the notes (t_1, t_2 at stage 25; sum b(c-c_22)t_i t_j; sum b t_1^2)
    def F(v): L, R, S = build(v); f = system(v); y = 1-R.c[3]; return f[:12]+[S['tr'][0][0], S['tr'][1][0]]+[f[15+i]-y*f[12+i] for i in range(3)]+[f[12]]
if control == 'sixdep':                                                     # sum b t_2^2 = 0 replaced by t_1 = 0 at stage 25, which depends on the others (Lemma D)
    def F(v): L, R, S = build(v); f = system(v); return f[:14]+f[15:]+[S['tr'][0][0]]
if control and control[:2] == 'EQ': shift = {int(control[2:])-1: EPS}; x = newton(F, x, 5)                # only this equation is violated, by 1e-40
print('18 equations for', ' '.join(NAMES)); must = control not in ('shift', 'moment', 'const', 'sixdep')
try: X = krawczyk(F, x, unit(90), must=must)
except ZeroDivisionError as e: print('  Jacobian not certified regular:', e); sys.exit()
if X is None: sys.exit()
X = krawczyk(F, x, unit(230))                                                # same zero (unique in the larger box), smaller enclosure
if control in NAMES: k = NAMES.index(control); X[k] = X[k]+EPS
for i, (n_, v) in enumerate(zip(NAMES, X)): print('  %-5s = %.15f' % (n_, v.m/ONE), end='\n' if i % 4 == 3 or i == 17 else '')
# ---------- the halves and the numbers that must not vanish ----------
L, R, S = build(X); d, k, w0, w0p, w1, w2, w3, s0, c, D_, w, wp, r2, r3, x6, x8, x10, th = X
isz = lambda v: v.m == 0 == v.r
assert all(isz(r[j]) for r, f in L.rows for j in ZL); assert isz(L.A[4][1])  # rows of order >= 6 of the left half are 0 on Z; a_52 = 0
for n_, v in (('c_4', d), ('c_6-c_4/2', k-d*Fr(1, 2)), ('c_8-c_4/2', w0-d*Fr(1, 2)), ('c', c), ('D', D_), ('D+1', D_+1), ('r_2', r2), ('1-2r_2', 1-2*r2), ('r_3-r_2', r3-r2), ('r_3', r3), ('1-r_2', 1-r2),
              ('1-r_3', 1-r3), ('g(r_2,r_3)', R.g), ('1-theta', 1-th), ('left f_5(w2)', ev(L.F['f5'], w2)), ('right nu_12(v0)', ap(R.nu[5], R.P['v0'])), ('right nu_13(v0)', ap(R.nu[6], R.P['v0'])),
              ('c-(1+D)x_6', c-(1+D_)*x6), ('c-(1+D)x_8', c-(1+D_)*x8), ('c-(1+D)x_9', c-(1+D_)*R.c[8]), ('c-(1+D)x_10', c-(1+D_)*x10), ('a_76', L.A[6][5])): need(n_, v)
e = L.F['e']; need('left L1 on B_5', max(e, key=lambda v: abs(v.m)))
for s_, H_ in (('left', L), ('right', R)):
    for i, v in enumerate(H_.zeta): need(s_+' zeta_%d' % (i+6), v)
nodes = L.c+S['y'][::-1]; same = {(4, 5), (6, 7), (21, 22)}
for i in range(N):
    for j in range(i):
        if (j+1, i+1) not in same: need('c_%d-c_%d' % (j+1, i+1), nodes[i]-nodes[j])
for i, v in enumerate(S['eta']): need('eta_%d' % (N-i), v)
def det(M):
    """determinant by elimination (success: certified nonzero)"""
    M = [list(r) for r in M]; n = len(M); r = one
    for a in range(n):
        i = max(range(a, n), key=lambda i: abs(M[i][a].m)); M[a], M[i] = M[i], M[a]; p = M[a][a]; r = r*p
        for i in range(a+1, n): q = M[i][a]/p; M[i] = [u-q*v for u, v in zip(M[i], M[a])]
    return r
t = L.t; cm = lambda v: [a*b for a, b in zip(L.c, v)]; need('det [t1, t2, ct1, ct2] on stages 8..11', det([v[7:11] for v in (t[0], t[1], cm(t[0]), cm(t[1]))]))
# dimension of F_6: defects Ac^(k-1)-c^k/k and words applied to them, k + length <= 6
def defects(H_, words, stages):
    n = len(H_.c); out = []
    for w_, k_ in words:
        v = [sum((H_.A[i][j]*powers(H_.c[j], k_-1)[k_-1] for j in range(i)), z)-powers(H_.c[i], k_)[k_]*Fr(1, k_) for i in range(n)]
        for l in reversed(w_): v = [sum((H_.A[i][j]*v[j] for j in range(i)), z) for i in range(n)] if l == 'A' else [a*b for a, b in zip(H_.c, v)]
        assert len(w_)+k_ <= 6; out.append([v[i-1] for i in stages])
    s = [max(abs(e.m) for e in r) for r in out]; return [[B((e.m << P)//q, (e.r << P)//q+2) for e in r] for r, q in zip(out, s)]         # rows scaled by exact numbers q
WLEFT = [('', 2), ('A', 2), ('CA', 2), ('CCA', 2), ('', 5), ('C', 5), ('A', 5), ('', 6)]; WRIGHT = [('', 2), ('C', 2), ('CC', 2), ('CCC', 2), ('', 5), ('C', 5), ('', 6)]
need('minor of F_6, left', det(defects(L, WLEFT, range(2, 10)))); need('minor of F_6, right', det(defects(R, WRIGHT, range(2, 9))))
print('F_6 has dimension 8 (left half) and 7 (right half)')
# ---------- the relation T_i + sum_j (al_j S_ij + ga_j C_ij) = 0 (Lemma D) ----------
TE = tree_equations(L, R, S); Sij, Cij = ([[TE[o], TE[o+1]], [TE[o+1], TE[o+2]]] for o in (0, 3)); K56 = [56*a for a in KPOL]
co = solve([[v[i] for v in (t[0], t[1], cm(t[0]), cm(t[1]))] for i in range(7, 11)], [[ev(K56, L.c[i])] for i in range(7, 11)]); co = [v[0] for v in co]
for i in (0, 1):
    T = S['tr'][i][0]/S['eta'][0]; rel = T+sum((co[j]*Sij[i][j]+co[2+j]*Cij[i][j] for j in (0, 1)), z); print('  t_%d at stage 25: %s; relation of Lemma D: %s' % (i+1, show(T), show(rel)))
y4 = 1-c; need('p_1 of Lemma D', co[0]+y4*co[2]); need('p_2 of Lemma D', co[1]+y4*co[3])
print('tree equations on the enclosure that exclude 0:', [n_ for n_, v in zip('S11 S12 S22 C11 C12 C22'.split(), TE) if not v.has0()], '| b_25 - 1/56:', show(S['eta'][0]-Fr(1, 56)))
# ---------- tableau ----------
At = [[z]*N for _ in range(N)]; eta = [one]*NL+S['eta'][::-1]; bt = S['b1']+[one]*NR
pw = [powers(v, 6) for v in L.c]; py = [powers(v, 6) for v in S['y']]; rhs = [[None]*NR for _ in range(6)]; AZ = []
for i in range(NL): At[i][:i] = L.A[i][:i]
for i in range(NR):
    rA = [sum((S['rho'][i][l]*L.A[l][j] for l in range(j+1, NL)), z) for j in range(NL)]; A2 = [R.A[j][i] if j > i else z for j in range(NR)]; AZ.append({j: -rA[j] for j in ZL})
    for l in range(6): rhs[l][i] = pair(S['f'][i], mon(l+1))*Fr(1, l+1)-sum((rA[j]*pw[j][l] for j in range(NL)), z)-sum((A2[j]*py[j][l]*S['eta'][j] for j in range(NR)), z)-sum((AZ[i][j]*pw[j][l] for j in ZL), z)
    for j in range(NR): At[N-1-i][N-1-j] = A2[j]
G = solve(S['V'], rhs)
for i in range(NR):
    for j in ZL: At[N-1-i][j] = AZ[i][j]
    for a, j in enumerate(WL): At[N-1-i][j] = G[a][i]
At = [[At[i][j]*eta[j]/eta[i] if j < i else At[i][j] for j in range(N)] for i in range(N)]; bt = [v*e for v, e in zip(bt, eta)]
assert all(isz(At[i][j]) for i in range(N) for j in range(i, N))
NZ.sort(); print('%d numbers certified nonzero; the smallest:' % len(NZ), ', '.join('%s %s' % (n_, lg(v)) for v, n_ in NZ[:9]))
print('largest radius of a coefficient: A %s, b %s' % (lg(max(v.r for r in At for v in r)), lg(max(v.r for v in bt))))
print('largest distance from the stored tableau: A %s, b %s' % (lg(max((At[i][j]-Q(A0[i][j])).mag() for i in range(N) for j in range(i))), lg(max((u-Q(v)).mag() for u, v in zip(bt, b0)))))
print('max |a_ij| %s, max |b_i| %s' % (lg(max(v.mag() for r in At for v in r)), lg(max(v.mag() for v in bt))), '(time %.0f s)' % (time.time()-T0), flush=True)
if len(args) > 1 and control is None:
    DIG = int(args[2]) if len(args) > 2 else 110
    def dec(v, E=DIG): n = (v.m*10**E+ONE//2) >> P; s = str(abs(n)).rjust(E+1, '0'); return ('-' if n < 0 else '')+s[:-E]+'.'+s[-E:]
    with open(args[1], 'x') as f:
        f.write('# within 1e-%d of an exact explicit Runge-Kutta method with 25 stages and order 14 (certify.py)\n' % (DIG-1)); assert max(v.r for r in At+[bt] for v in r) < unit(DIG+1)
        for i in range(N):
            for j in range(i): f.write('a %d %d %s\n' % (i+1, j+1, dec(At[i][j])))
        for j in range(N): f.write('b %d %s\n' % (j+1, dec(bt[j])))
# ---------- consistency test (not part of the proof): all rooted trees with the enclosures, rounded to fewer bits ----------
import ball
BITS = 1000; cut = P-BITS
def low(v): return B(v.m >> cut, (v.r >> cut)+2)                             # enclosure with BITS bits
At = [[low(v) for v in r] for r in At]; bt = [low(v) for v in bt]; ball.P = BITS; ball.ONE = 1 << BITS; one_ = B(1 << BITS)
# class of a tree: the orders >= 2 of the subtrees at its root; on W only subtrees with >= 6 vertices have a defect, so Lemma C uses
# equations (13) to (18) exactly for the classes {6,6}, {6,7}, and a root with one subtree, which has the class {6,6}
trees = []
def forests(m, top):
    if m == 0: yield 1, [one_]*N, (), True, False; return
    for i in range(top, -1, -1):
        o, g, v, cl, cat = trees[i]
        if o <= m:
            for gg, u, c_, ct, q in forests(m-o, i): yield gg*g, [a*b for a, b in zip(v, u)], c_ if o == 1 else c_+(o,), ct and cat, q or (o == 13 and m == 13 and cl == (6, 6))
cnt = {}; big = 0; n15 = b15 = 0
for o in range(1, 16):                                                      # at order 15 only trees with at least two subtrees at the root
    new = []
    for gg, u, cl, ct, q in forests(o-1, len(trees)-1):
        cat = ct and len(cl) <= 1; g = gg*o; e = sum((a*b for a, b in zip(bt, u)), B(0))*g-one_; f = not e.has0()
        if o == 15:
            n15 += 1; b15 += f
            if n15 == 1000: break
            continue
        key = 'caterpillars' if cat else 'trees that use (13)-(18)' if q or tuple(sorted(cl)) in ((6, 6), (6, 7)) else 'other trees'
        for k in (key, 'order %d' % o): p = cnt.setdefault(k, [0, 0]); p[0] += f; p[1] += 1
        big = max(big, e.mag())
        if o < 14: new.append((o, g, [sum((At[i][j]*u[j] for j in range(i)), B(0)) for i in range(N)], cl, cat))
    trees += new
tot = sum(v[1] for k, v in cnt.items() if k[:5] == 'order'); bad = sum(v[0] for k, v in cnt.items() if k[:5] == 'order')
print('trees of orders 1..14: %d; residuals that exclude 0: %d;' % (tot, bad), ', '.join('%d of %d %s' % (*v, k) for k, v in cnt.items() if k[:5] != 'order'), '| by order:', {k: v[0] for k, v in cnt.items() if k[:5] == 'order' and v[0]})
print('largest |residual| bound %s; order 15: %d of %d trees exclude 0' % (lg(big), b15, n15))
if control is None: assert bad == 0 and tot == 53272 and b15 > 0
print('time %.0f s' % (time.time()-T0))
