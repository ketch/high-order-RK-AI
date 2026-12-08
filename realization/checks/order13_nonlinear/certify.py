"""Certificate of CHECK.md, Theorem 1.   python3 certify.py METHOD_FILE [OUT_FILE | control NAME]
METHOD_FILE gives starting values only.  Fixed rational numbers: r_2 = h_2/C = 0.371914, c_2/a = 1/3."""
import sys, time
import halves
from halves import *
from start import start
T0 = time.time(); args = sys.argv[1:]; control = args[2] if len(args) > 2 and args[1] == 'control' else None
EPS = Q(Fr(1, 10**40)); unit = lambda e: ONE//10**e; NZ = []
def need(name, x):                                                          # certified nonzero
    x = val(x); assert not x.has0(), 'not certified nonzero: '+name; NZ.append((abs(x.m)-x.r, name))
X0, al0, A0, b0 = start(args[0]); r2 = Q(Fr(371914, 10**6)); NAMES = "a c6 c8 c9 c10 c11 s C ka v h10 h11 s' h6 h9 r3 theta".split()
print('file', args[0].split('/')[-1], '| fixed: r_2 = 0.371914, c_2 = a/3 | %d bits' % P)
shift = {}                                                                  # control: equation index -> constant that is subtracted
def F(v): return [f-shift[i] if i in shift else f for i, f in enumerate(system(v, r2))]
x = newton(F, [Q(v) for v in X0], 3)
if control: print('CONTROL', control)
if control == 'shift': x[4] = x[4]+EPS
if control == 'moment': halves.beta[3][4] += Fr(1, 10**40)
if control == 'const': shift = {15: EPS}
if control == 'sixE':                                                       # all six equations (E), without (H)
    def F(v):
        L = left_half(v[0]*Fr(1, 3), v[:7]); R = right_half(v[7:13], v[13:], r2); E, H, M = tree_equations(L, R, join(L, R)); return system(v, r2)[:10]+E+[M]
if control in ('E', 'H', 'M'): shift = {dict(E=12, H=15, M=16)[control]: EPS}; x = newton(F, x, 5)      # only this equation is violated, by 1e-40
print('17 equations for', ' '.join(NAMES)); must = control not in ('shift', 'moment', 'const', 'sixE')
try: X = krawczyk(F, x, unit(90), must=must)
except ZeroDivisionError as e: print('  Jacobian not certified regular:', e); sys.exit()
if X is None: sys.exit()
X = krawczyk(F, x, unit(230))                                                # same zero (unique in the larger box), smaller enclosure
if control in ('c10', 'theta', 'h6'): k = NAMES.index(control); X[k] = X[k]+EPS
for n_, v in zip(NAMES, X): print('  %-5s = %.15f' % (n_, v.m/ONE) if abs(v.m) < 10**6*ONE else n_, end='\n' if n_ in ('c9', 'C', 'h11', 'r3', 'theta') else '')
# ---------- the halves and the numbers that must not vanish ----------
L = left_half(X[0]*Fr(1, 3), X[:7]); R = right_half(X[7:13], X[13:], r2); S = join(L, R); a, x6, x8 = X[:3]; C, ka = X[7:9]; h6, h9, r3, th = X[13:]
isz = lambda v: v.m == 0 == v.r
assert all(isz(r[j]) for r, f in L.rows for j in ZL)                         # rows of order >= 5 of the left half are 0 on Z
for n_, v in (('a', a), ('c_6-a/2', x6-a*Fr(1, 2)), ('c_8-a/2', x8-a*Fr(1, 2)), ('C', C), ('C-(1+ka)h_6', C-(1+ka)*h6), ('C-(1+ka)h_9', C-(1+ka)*h9),
              ('r_2', r2), ('1-2r_2', 1-2*r2), ('r_3-r_2', r3-r2), ('r_3', r3), ('1-r_2', 1-r2), ('1-r_3', 1-r3), ('g(r_2,r_3)', R.g), ('1-theta', 1-th), ('t_7', L.t[6])): need(n_, v)
for s_, H_ in (('left', L), ('right', R)):
    e = H_.F['e']; k = max((0, 1), key=lambda i: abs(e[i].m)); need(s_+' nu_10 on <f1,f2>', e[k]); need(s_+' nu_11(f_5)', ap(H_.F['nu'][4], H_.F['f5']))
    for i, v in enumerate(H_.zeta): need(s_+' zeta_%d' % (i+6), v)
nodes = L.c+S['y'][::-1]; same = {(4, 5), (6, 7), (18, 19)}
for i in range(22):
    for j in range(i):
        if (j+1, i+1) not in same: need('c_%d-c_%d' % (j+1, i+1), nodes[i]-nodes[j])
hh = R.c; mr = [sum((R.A[i][j]*hh[j] for j in range(i)), z)-hh[i]*hh[i]*Fr(1, 2) for i in range(11)]; q5 = [sum((R.A[i][j]*powers(hh[j], 4)[4] for j in range(i)), z)-powers(hh[i], 5)[5]*Fr(1, 5) for i in range(11)]
solve([[powers(hh[i], 3)[k]*mr[i] for k in range(4)]+[q5[i]] for i in range(1, 6)], [[z]]*5); print('F_5 of the right half has dimension >= 5 (regular 5 x 5 matrix)')
Np = [one]
for j in WL: Np = sh(Np, L.c[j])
co = [pair([S['g'][k][l] for k in range(6)], Np) for l in range(6)]; need('coefficient of the omitted equation (E)', co[halves.OMIT])
for i, e in enumerate(S['eta']): need('eta_%d' % (22-i), e)
E, H, M = tree_equations(L, R, S); rel = sum((u*v for u, v in zip(co, E)), z)
print('(E), (H), (M) on the enclosure: excluding 0: %s; relation between the six (E): %s, largest term %s' % ([n_ for n_, v in zip(['E%d' % i for i in range(6)]+['H', 'M'], E+[H, M]) if not v.has0()], show(rel), lg(max((u*v).mag() for u, v in zip(co, E)))))
# ---------- tableau ----------
N = 22; At = [[z]*N for _ in range(N)]; eta = [one]*11+S['eta'][::-1]; bt = S['b1']+[one]*11
pw = [powers(c, 7) for c in L.c]; py = [powers(y, 7) for y in S['y']]; rhs = [[None]*11 for _ in range(7)]; AZ = []
for i in range(11): At[i][:i] = L.A[i][:i]
for i in range(11):
    rA = [sum((S['rho'][i][k]*L.A[k][j] for k in range(j+1, 11)), z) for j in range(11)]; A2 = [R.A[j][i] if j > i else z for j in range(11)]; AZ.append({j: -rA[j] for j in ZL})
    for k in range(7): rhs[k][i] = pair(S['f'][i], mon(k+1))*Fr(1, k+1)-sum((rA[j]*pw[j][k] for j in range(11)), z)-sum((A2[j]*py[j][k]*S['eta'][j] for j in range(11)), z)-sum((AZ[i][j]*pw[j][k] for j in ZL), z)
    for j in range(11): At[21-i][21-j] = A2[j]
G = solve(S['V'], rhs)
for i in range(11):
    for j in ZL: At[21-i][j] = AZ[i][j]
    for e, j in enumerate(WL): At[21-i][j] = G[e][i]
At = [[At[i][j]*eta[j]/eta[i] if j < i else At[i][j] for j in range(N)] for i in range(N)]; bt = [v*e for v, e in zip(bt, eta)]
assert all(isz(At[i][j]) for i in range(N) for j in range(i, N))
NZ.sort(); print('%d numbers certified nonzero; the smallest:' % len(NZ), ', '.join('%s %s' % (n_, lg(v)) for v, n_ in NZ[:7]))
print('largest radius of a coefficient: A %s, b %s' % (lg(max(v.r for r in At for v in r)), lg(max(v.r for v in bt))))
print('largest distance from the stored tableau: A %s, b %s' % (lg(max((At[i][j]-Q(A0[i][j])).mag() for i in range(N) for j in range(i))), lg(max((u-Q(v)).mag() for u, v in zip(bt, b0)))))
print('max |a_ij| %s, max |b_i| %s' % (lg(max(v.mag() for r in At for v in r)), lg(max(v.mag() for v in bt))))
# ---------- consistency test (not part of the proof): all rooted trees with the enclosures ----------
trees = []
def forests(m, top):
    if m == 0: yield 1, [one]*N, 0, True; return
    for i in range(top, -1, -1):
        o, g, v, leaf, cat = trees[i]
        if o <= m:
            for gg, w, nl, ct in forests(m-o, i): yield gg*g, [s*t for s, t in zip(v, w)], nl+(not leaf), ct and cat
bad = [0, 0]; tot = [0, 0]; big = 0; per = {}; n14 = b14 = 0
for o in range(1, 15):                                                      # at order 14 only trees with at least two subtrees at the root
    new = []
    for gg, w, nl, ct in forests(o-1, len(trees)-1):
        cat = ct and nl <= 1; g = gg*o; e = sum((s*t for s, t in zip(bt, w)), z)*g-1; f = not e.has0()
        if o == 14:
            n14 += 1; b14 += f
            if n14 == 1000: break
            continue
        tot[cat] += 1; bad[cat] += f; per[o] = per.get(o, 0)+f; big = max(big, e.mag())
        if o < 13: new.append((o, g, [sum((At[i][j]*w[j] for j in range(i)), z) for i in range(N)], o == 1, cat))
    trees += new
print('trees of orders 1..13: %d; residuals excluding 0: %d of %d caterpillars, %d of %d other trees; by order: %s' % (sum(tot), bad[1], tot[1], bad[0], tot[0], {k: v for k, v in per.items() if v}))
print('largest |residual| bound %s; order 14: %d of %d trees exclude 0' % (lg(big), b14, n14))
if control is None: assert bad == [0, 0] and sum(tot) == 20299 and b14 > 0
if len(args) == 2:
    def dec(v, D=110): n = (v.m*10**D+ONE//2) >> P; s = str(abs(n)).rjust(D+1, '0'); return ('-' if n < 0 else '')+s[:-D]+'.'+s[-D:]
    with open(args[1], 'x') as f:
        f.write('# within 1e-109 of an exact explicit Runge-Kutta method with 22 stages and order 13 (certify.py)\n')
        for i in range(N):
            for j in range(i): f.write('a %d %d %s\n' % (i+1, j+1, dec(At[i][j])))
        for j in range(N): f.write('b %d %s\n' % (j+1, dec(bt[j])))
print('time %.0f s' % (time.time()-T0))
