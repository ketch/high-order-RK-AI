"""Certificate of CHECK.md, Theorem 1.    python3 certify.py METHOD_FILE [out=NEW_FILE] [trees=ORDER] [control=NAME]
METHOD_FILE gives starting values and the rational numbers that are kept fixed; nothing else is taken from it (the distance is computed at the end).
trees: consistency test with all rooted trees up to this order (not part of the proof).
Controls: shift, moment, const_T, const_M (changed after Newton's method: no zero may be found); T1, T3, M (one equation = 1e-40, own certificate, trees are tested);
node, k3right, k3left (one number changed by 1e-40 after the certificate); diag (a_13,13 + 1e-40, a_13,12 - 1e-40)."""
import sys, time, itertools
import stages
from stages import *
from trees import residuals
START = time.time(); N = 26; opt = dict(a.split('=') for a in sys.argv[2:]); assert set(opt) <= {'out', 'trees', 'control'}
control = opt.get('control'); assert control in (None, 'shift', 'moment', 'const_T', 'const_M', 'T1', 'T3', 'M', 'node', 'k3right', 'k3left', 'diag'); EPS = Fr(1, 10**40)
say = lambda *a: print(*a, flush=True); unit = lambda e: ONE//10**e; NONZERO = []


def need(name, x):
    """x is certified different from 0"""
    assert x.mig() > 0, 'not certified nonzero: '+name
    NONZERO.append((x.mig(), name))


# ---------------------------------------------------------------- starting values
As = [[Fr(0)]*N for _ in range(N)]; bs = [Fr(0)]*N
for line in open(sys.argv[1]):
    w = line.split()
    if w[0] == 'a': assert int(w[2]) <= int(w[1]); As[int(w[1])-1][int(w[2])-1] = Fr(w[3])
    if w[0] == 'b': bs[int(w[1])-1] = Fr(w[2])
cs = [sum(r) for r in As]; ds = [As[i][i] for i in range(N)]; hs = [1-x for x in cs[::-1]]; es = ds[::-1]
end = lambda x, k: [x[4], 1+(x[3]-x[4])/k[3], k[2], k[3], k[5], x[5], x[6], k[7], x[7]]
Z0 = cs[8:13]+[ds[13], cs[13], cs[15]]+end(hs, es)+[hs[8], es[9], hs[9]]; P0 = end(cs, ds)+[ds[9], ds[10]]
ZN = "c9 c10 c11 c12 c13 k14 c14 y1 xi' th' k3' k4' k6' h6' h7' k8' h8' h9' k10' h10'".split(); PN = 'xi th k3 k4 k6 c6 c7 k8 c8 k10 k11'.split()


def certificate(title, system, start, names, wrong=None, after=None, shift_center=False, radii=(70, 200)):
    """fixes len(start) - (number of equations) numbers, then Newton's method and Krawczyk's test.  wrong: {equation: value} from the beginning; after: the same after Newton's method"""
    x = [num(v) for v in start]; J = [v.g for v in system(variables(x))]; keep = choose(title, J); fix = [i for i in range(len(x)) if i not in keep]; rhs = dict(wrong or {})
    say('%s: %d equations, %d numbers; fixed at the rational values given by the file: %s' % (title, len(J), len(x), ', '.join('%s = %.10f..' % (names[i], float(start[i])) for i in fix)))
    def point(v): q = list(x); [q.__setitem__(i, u) for i, u in zip(keep, v)]; return q
    def F(v): return [f-rhs[i] if i in rhs else f for i, f in enumerate(system(point(v)))]
    v = newton(F, [x[i] for i in keep], 5, say)
    if shift_center: v[0] = v[0]+EPS
    rhs.update(after or {})
    if control == 'moment' and title == 'live system': say('CONTROL: int t^3 (1-t)^4 dt changed by 1e-40'); stages.MOMENT[3, 4] += EPS
    for e in radii:
        verdict, K = krawczyk(F, v, unit(e), say)
        if verdict != 'PASSED': say('certificate refused'); sys.exit(0 if control else 1)
    return point(K)


# ---------------------------------------------------------------- the two certificates
if control: say('CONTROL', control)
Z = certificate('live system', live_system, Z0, ZN, wrong={'T1': {15: EPS}, 'T3': {17: EPS}}.get(control), after={15: EPS} if control == 'const_T' else None, shift_center=control == 'shift')
if control == 'node': Z[1] = Z[1]+EPS
if control == 'k3right': Z[10] = Z[10]+EPS
eq, L, R, S = live_system(Z, True); say('  consistency: equations excluding 0: %d of 18; consequences (Lemma 3, relation for t u_i) excluding 0: %d of %d' % (sum(not v.has0() for v in eq), sum(not v.has0() for v in S['consequence']+L['relation']), len(S['consequence']+L['relation'])))
LIVE = L['c'][:3]+L['t'][1:3]
PZ = certificate('stages 2 to 8', lambda p: zero_weight_system(p, LIVE), P0, PN, wrong={7: EPS} if control == 'M' else None, after={7: EPS} if control == 'const_M' else None)
if control == 'k3left': PZ[2] = PZ[2]+EPS
eq, H = zero_weight_system(PZ, LIVE, True); say('  consistency: equations excluding 0: %d of 8' % sum(not v.has0() for v in eq)); complete_left(H, L, PZ[9], PZ[10])

# ---------------------------------------------------------------- hypotheses
for who, D in (('left', L['nonzero']), ('left', H.nonzero), ('right', R.nonzero)):
    for k, v in D.items(): need(who+': '+k, v)
for who, x in (('left', H.x), ('right', R.x)):
    for i in range(len(x)):
        for j in range(i): need('node difference (%s) %d, %d' % (who, i+1, j+1), x[i]-x[j])
for i in range(14):
    for j in range(12): need('node difference %d, %d' % (i+1, 26-j), H.x[i]-S['y'][j])
for i in range(12): need('eta_%d' % (26-i), S['eta'][i])


def defects(G, deg):
    """words of length <= deg-3 in A, C applied to A c^2 - c^3/3: elements of F_deg"""
    n = len(G.x); mv = lambda v: [total(G.A[i][j]*v[j] for j in range(i+1)) for i in range(n)]; cv = lambda v: [a*b for a, b in zip(G.x, v)]
    assert all((a-b).has0() for a, b in zip(mv([UNIT]*n), G.x)); new = [[a-b*b*b*Fr(1, 3) for a, b in zip(mv([x*x for x in G.x]), G.x)]]; out = list(new)
    for _ in range(deg-3): new = [f(v) for v in new for f in (mv, cv)]; out += new
    return out


def minor(name, G, deg, st):
    V = defects(G, deg); q = choose(name, [[v[i-1] for v in V] for i in st]); need(name, determinant([[V[k][i-1] for k in q] for i in st]))


minor('5 x 5 minor of F_6, left half, stages 2..6', H, 6, range(2, 7)); minor('8 x 8 minor of F_7, left half, stages 2..9', H, 7, range(2, 10)); minor('5 x 5 minor of F_6, right half, stages 2..6', R, 6, range(2, 7))

# ---------------------------------------------------------------- consistency: r_s w(A,C)1 = nu_s(w(J,t)1) for all words of length <= order(s), from the definition
for who, G in (('left', H), ('right', R)):
    n = len(G.x); bad = cnt = 0; level = [([UNIT]*n, [UNIT])]
    for ln in range(9):
        for v, f in level:
            for s in range(n):
                if ln <= G.order[s]: cnt += 1; bad += not (total(a*u for a, u in zip(G.r[s], v))-(f[0] if s == 0 else total(f[q]*G.nu[s][q] for q in range(1, len(f))))).has0()
        level = [q for v, f in level for q in (([total(G.A[i][j]*v[j] for j in range(i+1)) for i in range(n)], integ(f)), ([a*u for a, u in zip(G.x, v)], up(f)))] if ln < 8 else []
    say('consistency: orders and functionals of the rows r_s, %s half: %d of %d exclude 0' % (who, bad, cnt))

# ---------------------------------------------------------------- the tableau (CHECK.md, Section 6)
W = [0]+list(range(8, 14)); ZS = range(1, 8); A = [[ZERO]*N for _ in range(N)]; b = [ZERO]*N; eta = [UNIT]*14+S['eta'][::-1]; pos = lambda i: 25-i
for i in range(14): A[i][:i+1] = H.A[i]
rhs = [[None]*12 for _ in range(7)]; pL = [power(x, 6) for x in H.x]; pR = [power(x, 6) for x in S['y']]
for i in range(12):
    rA = [total(S['rho'][i][a]*H.A[k][j] for a, k in enumerate(W) if k >= j) for j in range(14)]
    for j in ZS: A[pos(i)][j] = -rA[j]
    for j in range(i, 12): A[pos(i)][pos(j)] = R.A[j][i]
    for k in range(7): rhs[k][i] = B([ZERO]*(k+1)+[num(Fr(1, k+1))], S['f'][i])-total(rA[j]*pL[j][k] for j in range(14))-total(R.A[j][i]*pR[j][k]*S['eta'][j] for j in range(i, 12))-total(A[pos(i)][j]*pL[j][k] for j in ZS)
G = solve(S['V'], rhs)
for i in range(12):
    for a, j in enumerate(W): A[pos(i)][j] = G[a][i]
A = [[A[i][j]*eta[j]/eta[i] if j != i and i > 13 else A[i][j] for j in range(N)] for i in range(N)]; x = H.x+S['y'][::-1]
for a, j in enumerate(W): b[j] = S['b'][a]
b[14:] = eta[14:]
assert all(A[i][j].is0() for i in range(N) for j in range(i+1, N)) and all(b[j].is0() for j in ZS)
NONZERO.sort(); say('%d numbers certified nonzero; the smallest:' % len(NONZERO), '; '.join('%s: %s' % (n, sci(v)) for v, n in NONZERO[:8])); nd = [v for v in NONZERO if v[1].startswith('node')]; say('smallest node differences:', '; '.join('%s: %s' % (n[16:], sci(v)) for v, n in nd[:3]), '| smallest eta:', next('%s %s' % (n, sci(v)) for v, n in NONZERO if n.startswith('eta')))
say('minors and other numbers:', '; '.join('%s: %s' % (n, sci(v)) for v, n in NONZERO if not n.startswith(('node', 'eta')) and 'z of' not in n))
say('explicit stages:', [i+1 for i in range(N) if A[i][i].is0()], '| row sums contain the nodes:', all((total(A[i])-x[i]).has0() for i in range(N)), '| nodes: smallest %.4f, largest %.4f' % (min(map(float, x)), max(map(float, x))))
say('largest radius of a coefficient: A %s, b %s | max |a_ij| %s, max |b_i| %s' % (sci(max(v.r for r in A for v in r)), sci(max(v.r for v in b)), sci(max(v.mag() for r in A for v in r)), sci(max(v.mag() for v in b))))
dist = lambda p: max(p, key=lambda q: q[0]); da = dist([((A[i][j]-As[i][j]).mag(), (i+1, j+1)) for i in range(N) for j in range(i+1)]); db = dist([((b[i]-bs[i]).mag(), i+1) for i in range(N)])
say('largest distance from the stored decimals: A %s at %s, b %s at %s | time %.0f s' % (sci(da[0]), da[1], sci(db[0]), db[1], time.time()-START))
if control == 'diag': A[12][12] = A[12][12]+EPS; A[12][11] = A[12][11]-EPS
if 'out' in opt:
    def dec(v, D=120): n = (v.m*10**D+ONE//2) >> P; s = str(abs(n)).rjust(D+1, '0'); return ('-' if n < 0 else '')+s[:-D]+'.'+s[-D:]
    assert max(v.r for r in A for v in r) < unit(125) and max(v.r for v in b) < unit(125)
    with open(opt['out'], 'x') as f:
        f.write('# every coefficient is within 1e-119 of an exact DIRK method with 26 stages and order 16 (certify.py, CHECK.md)\n')
        for i in range(N):
            for j in range(i+1): f.write('a %d %d %s\n' % (i+1, j+1, dec(A[i][j])))
        for j in range(N): f.write('b %d %s\n' % (j+1, dec(b[j])))
if 'trees' in opt:
    top = int(opt['trees']); r = residuals(A, b, top, beyond=1000); up_ = lambda n: sci(n << (P-560))
    say('trees of orders 1..%d: %d; residuals that exclude 0: %d, by order %s; largest bound of |residual| %s' % (top, sum(r[k][0] for k in range(1, top+1)), sum(r[k][1] for k in range(1, top+1)), {k: r[k][1] for k in range(1, top+1) if r[k][1]}, up_(max(r[k][2] for k in range(1, top+1)))))
    say('order %d: %d trees with at least two subtrees at the root, %d exclude 0, largest bound of |residual| %s' % (top+1, r[top+1][0], r[top+1][1], up_(r[top+1][2])))
say('time %.0f s' % (time.time()-START))
