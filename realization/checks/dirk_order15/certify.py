"""Certificate of CHECK.md, Theorem 1.   python3 certify.py METHOD_FILE [OUT_FILE | control NAME]
METHOD_FILE gives starting values only (and the rational numbers that are kept fixed).  Controls: shift moment const sixE node k3 E H diag"""
import sys, time, itertools
import halves
from halves import *
from alltrees import evaluate
T0 = time.time(); args = sys.argv[1:]; control = args[2] if len(args) > 2 and args[1] == 'control' else None
assert control in (None, 'shift', 'moment', 'const', 'sixE', 'node', 'k3', 'E', 'H', 'diag')
EPS = Q(Fr(1, 10**40)); unit = lambda e: ONE//10**e; NZ = []
def need(name, x):                                                          # certified nonzero
    x = val(x); assert not x.has0(), 'not certified nonzero: '+name; NZ.append((abs(x.m)-x.r, name))
# ---------- starting values (exact rationals from the decimals) ----------
N = 23; A = [[Fr(0)]*N for _ in range(N)]; b = [Fr(0)]*N
for l in open(args[0]):
    w = l.split()
    if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = Fr(w[3])
    if w[0] == 'b': b[int(w[1])-1] = Fr(w[2])
c = [sum(r) for r in A]; d = [A[i][i] for i in range(N)]; h = [1-x for x in c[::-1]]; e = d[::-1]
NAMES = 'a c7 c8 c9 k10 c10 k11 c11 xi^ th^ k3^ k4^ k6^ h6^ h7^ k8^ h8^ h9^ k10^ h10^ k11^ h11^'.split()
P0 = [c[4], c[6], c[7], c[8], d[9], c[9], d[10], c[10], h[4], 1+(h[3]-h[4])/e[3], e[2], e[3], e[5], h[5], h[6], e[7], h[7], h[8], e[9], h[9], e[10], h[10]]
k3, k4 = Q(d[2].limit_denominator(10**6)), Q(d[3].limit_denominator(10**6))
print('file', args[0].split('/')[-1], '| a_33 =', d[2].limit_denominator(10**6), '| a_44 =', d[3].limit_denominator(10**6), '| %d bits' % P)
def build(p, matrix=False):
    L, E1 = left(p[:8], k3, k4); R, E2 = right(p[8:]); eq, every = middle(L, R); rows('L', L, matrix); rows('R', R, matrix); S = join(L, R); return L, R, S, E1+E2, eq, every
def system(p):
    """2+3 node equations, 9 pairings, 7 numbers (E), (H)"""
    L, R, S, E, eq, _ = build(p); Et, H = trees(L, R, S); return E+eq, Et, H
# ---------- choice of the two omitted equations of (E) and of the two fixed parameters (at the center; verified below) ----------
x0 = [Q(v) for v in P0]; L, R, S, *_ = build(x0); q = omitted(L, S)
OUT = max(itertools.combinations(range(7), 2), key=lambda o: abs(det([[r[j] for j in o] for r in q]).m)); USE = [j for j in range(7) if j not in OUT]
def full(p): E, Et, H = system(p); return E+[Et[j] for j in USE]+[H]
FIX = [j for j in range(22) if j not in cols('free', [f.g for f in full(variables(x0))])]
VAR = [j for j in range(22) if j not in FIX]; fixed = {j: Q(P0[j]) for j in FIX}
print('fixed parameters (the rational numbers given by the file):', ', '.join('%s = %.12f...' % (NAMES[j], P0[j]) for j in FIX))
print('omitted equations (E): rows of the stages', *[halves.TR[j]+1 for j in OUT], 'of the right half')
shift = {}
def point(v): v = dict(zip(VAR, v)); return [v[j] if j in v else fixed[j] for j in range(22)]
F = lambda v: [f-shift[i] if i in shift else f for i, f in enumerate(full(point(v)))]
x = newton(F, [x0[j] for j in VAR], 5)
if control == 'sixE':
    print('CONTROL: six equations (E), without (H)')
    def full(p): E, Et, H = system(p); return E+[Et[j] for j in range(7) if j != OUT[0]]
if control == 'shift': print('CONTROL: center shifted by 1e-40'); x[3] = x[3]+EPS
if control == 'moment':
    print('CONTROL: int (1-t)^3 t^4 changed by 1e-40 after Newton\'s method'); old = halves.beta; halves.beta = lambda i, j: old(i, j)+(Fr(1, 10**40) if (i, j) == (3, 4) else 0)
if control == 'const': print('CONTROL: (H) - 1e-40 = 0 after Newton\'s method'); shift = {19: EPS}
if control in ('E', 'H'): print('CONTROL: equation %s set to 1e-40, all others kept' % dict(E='R_kT, k = %d,' % (halves.TR[USE[2]]+1), H='(H)')[control]); shift = {dict(E=16, H=19)[control]: EPS}; x = newton(F, x, 5)
print('20 equations (5 nodes, 9 pairings, 5 of (E), (H)) for 20 unknowns')
try: X = krawczyk(F, x, unit(90), must=control not in ('shift', 'moment', 'const', 'sixE'))
except ZeroDivisionError as err: print('  Jacobian not certified regular:', err); sys.exit()
if X is None: sys.exit()
X = krawczyk(F, x, unit(230))                                               # the same zero (unique in the larger box), smaller enclosure
pt = point(X)
if control == 'node': print('CONTROL: c_9 changed by 1e-40 after the certificate'); pt[3] = pt[3]+EPS
if control == 'k3': print('CONTROL: k3^ changed by 1e-40 after the certificate'); pt[10] = pt[10]+EPS
# ---------- hypotheses at the zero ----------
L, R, S, E0, eq, every = build(pt, True); t = S['t']; NL, NR = halves.NL, halves.NR; WL, ZS = halves.WL, halves.ZS
for nme, H in (('left', L), ('right', R)):
    n = len(H['x'])
    for k, v in H['info'].items():
        if k not in ('s7', 's8'): need(nme+' '+k, v)
    for i, v in enumerate(H['z']): need('%s z of stage %d' % (nme, i+2), v)
    for i in range(n):
        for j in range(i): need('%s node difference %d, %d' % (nme, i+1, j+1), H['x'][i]-H['x'][j])
    C = H['x']; mv = lambda v: [sum((a*u for a, u in zip(r, v)), z0) for r in H['A']]; cv = lambda v: [a*u for a, u in zip(C, v)]
    assert all((a-u).has0() for a, u in zip(mv([one]*n), C))
    m = [u-v*v*v*Fr(1, 3) for u, v in zip(mv([v*v for v in C]), C)]            # degree 3; words of length <= 3 in A, C applied to it: degree <= 6
    Wd = [m, cv(m), mv(m), cv(cv(m)), cv(mv(m)), mv(cv(m)), mv(mv(m)), cv(cv(cv(m)))]+[mv(cv(cv(m))), cv(mv(cv(m))), mv(mv(cv(m))), mv(cv(mv(m))), mv(mv(mv(m)))]
    p = cols('F6'+nme, [[w[i] for w in Wd] for i in range(1, 6)]); need('5 x 5 minor of F_6 (%s) on stages 2..6' % nme, det([[Wd[q_][i] for q_ in p] for i in range(1, 6)]))
for i in range(NL):
    for j in range(NR): need('c_%d - c_%d' % (i+1, 23-j), L['x'][i]-S['y'][j])
for i in range(NR): need('eta_%d' % (23-i), S['eta'][i])
need('t_7', t[6]); q = omitted(L, S); need('2 x 2 determinant of the omitted equations (E)', det([[r[j] for j in OUT] for r in q]))
Et, Hh = trees(L, R, S); rel = [sum((u*v for u, v in zip(r, Et)), z0) for r in q]
print('consistency: equations excluding 0: nodes+pairings %d of 14, all numbers of the join %d of 12, (E) %s, (H) %d; the two relations between the (E): %s, largest term %s' % (sum(not v.has0() for v in E0+eq), sum(not v.has0() for v in every),
      [halves.TR[j]+1 for j, v in enumerate(Et) if not v.has0()], not Hh.has0(), ' '.join('contains 0' if v.has0() else 'excludes 0' for v in rel), lg(max((u*v).mag() for r in q for u, v in zip(r, Et)))))
# ---------- tableau ----------
At = [[z0]*N for _ in range(N)]; AL = L['A']; rhs = [[None]*NR for _ in range(7)]; AZ = []; pw = [powers(v, 6) for v in L['x']]; py = [powers(v, 6) for v in S['y']]
for i in range(NL): At[i][:NL] = AL[i]
for i in range(NR):
    rA = [sum((S['rho'][i][k]*AL[k][j] for k in range(j, NL)), z0) for j in range(NL)]; A2 = [R['A'][j][i] for j in range(NR)]; AZ.append({j: -rA[j] for j in ZS})
    for k in range(7): rhs[k][i] = pair(S['f'][i], J(mon(k)))-sum((rA[j]*pw[j][k] for j in range(NL)), z0)-sum((A2[j]*py[j][k]*S['eta'][j] for j in range(NR)), z0)-sum((AZ[i][j]*pw[j][k] for j in ZS), z0)
    for j in range(NR): At[22-i][22-j] = A2[j]
G = solve(S['V'], rhs); eta = [one]*NL+S['eta'][::-1]
for i in range(NR):
    for j in ZS: At[22-i][j] = AZ[i][j]
    for k, j in enumerate(WL): At[22-i][j] = G[k][i]
At = [[At[i][j]*eta[j]/eta[i] if i != j else At[i][j] for j in range(N)] for i in range(N)]; bt = S['b1']+eta[NL:]; nodes = L['x']+S['y'][::-1]
assert all(exact0(At[i][j]) for i in range(N) for j in range(i+1, N)) and all(exact0(bt[j]) for j in ZS)
NZ.sort(); print('%d numbers certified nonzero; the smallest:' % len(NZ), ', '.join('%s %s' % (n_, lg(v)) for v, n_ in NZ[:9]))
print('smallest node difference', lg(min(v for v, n_ in NZ if 'difference' in n_ or n_[:2] == 'c_')), '|', ' | '.join('%s %s' % (n_, lg(v)) for v, n_ in NZ if n_[:3] in ('2 x', 't_7') or 'B(u' in n_ or '3 x 3' in n_))
print('explicit stages:', [i+1 for i in range(N) if exact0(At[i][i])], '| row sums equal nodes:', all((sum(At[i], z0)-nodes[i]).has0() for i in range(N)))
print('largest radius of a coefficient: A %s, b %s' % (lg(max(v.r for r in At for v in r)), lg(max(v.r for v in bt))))
print('largest distance from the stored tableau: A %s, b %s' % (lg(max((At[i][j]-Q(A[i][j])).mag() for i in range(N) for j in range(i+1))), lg(max((u-Q(v)).mag() for u, v in zip(bt, b)))))
print('max |a_ij| %s, max |b_i| %s' % (lg(max(v.mag() for r in At for v in r)), lg(max(v.mag() for v in bt))), '| time %.0f s' % (time.time()-T0), flush=True)
if control == 'diag': print('CONTROL: a_13,13 + 1e-40, a_13,12 - 1e-40'); At[12][12] = At[12][12]+EPS; At[12][11] = At[12][11]-EPS
# ---------- consistency test (not part of the proof): all rooted trees with the enclosures ----------
top = 15 if control in (None, 'E', 'H', 'k3') else 13; r = evaluate(At, bt, P, top, extra=1000 if control is None else 0)
o = [r[k] for k in range(1, top+1)]; tot = [sum(v[i] for v in o) for i in range(4)]
print('trees of orders 1..%d: %d; residuals excluding 0: %d of %d caterpillars, %d of %d other trees; by order: %s; largest |residual| bound %s' % (top, tot[0]+tot[2], tot[1], tot[0], tot[3], tot[2], {k+1: v[1]+v[3] for k, v in enumerate(o) if v[1]+v[3]}, lg(max(v[4] for v in o) << P-640)))
if control is None:
    v = r[16]; print('order 16: %d of %d trees (two or more subtrees) exclude 0; largest |residual| bound %s' % (v[1]+v[3], v[0]+v[2], lg(v[4] << P-640))); assert tot[1] == tot[3] == 0 and tot[0]+tot[2] == 141083
if len(args) == 2:
    def dec(v, D=110): n = (v.m*10**D+ONE//2) >> P; s = str(abs(n)).rjust(D+1, '0'); return ('-' if n < 0 else '')+s[:-D]+'.'+s[-D:]
    with open(args[1], 'x') as f:
        f.write('# within 1e-109 of an exact DIRK method with 23 stages and order 15 (certify.py)\n')
        for i in range(N):
            for j in range(i+1): f.write('a %d %d %s\n' % (i+1, j+1, dec(At[i][j])))
        for j in range(N): f.write('b %d %s\n' % (j+1, dec(bt[j])))
print('time %.0f s' % (time.time()-T0))
