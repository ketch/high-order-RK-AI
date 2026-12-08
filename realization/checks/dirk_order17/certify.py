"""Certificate of CHECK.md, Theorem 1.    python3 certify.py METHOD_FILE [out=NEW_FILE] [trees=ORDER] [control=NAME]
METHOD_FILE gives starting values and the three rational numbers that are kept fixed; nothing else is taken from it (the distance is computed at the end).
trees: consistency test with all rooted trees up to this order (not part of the proof).
Controls.  Changed after Newton's method, so no zero may be found: shift, moment, const_N (N = 0..24, equation N of EN changed), const_M.
Own certificate with one changed equation (= 1e-40), trees are tested: E, H, M.
One number changed by 1e-40 after the certificate: node (c_10), equal (c_17 only), k3right, k3left, mix, diag (a_13,13 + 1e-40, a_13,12 - 1e-40)."""
import sys, time
import stages
from stages import *
from trees import residuals
START = time.time(); N = 29; NL = 14; opt = dict(a.split('=') for a in sys.argv[2:]); assert set(opt) <= {'out', 'trees', 'control'}
control = opt.get('control'); EPS = Fr(1, 10**40); CONST = {'const_%d' % i: i for i in range(25)}
assert control in (None, 'shift', 'moment', 'const_M', 'E', 'H', 'M', 'node', 'equal', 'k3right', 'k3left', 'mix', 'diag') or control in CONST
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
P0 = end(cs, ds)+[ds[9], ds[10]]; PN = "xi th k3 k4 k6 c6 c7 k8 c8 k10 k11".split()


def starting_values():
    """beta, gamma: two of the seven linear equations B(R,s^j) = 0; mix from the entry a_18,17 = (A_R)_13',12' b_17/b_18 and (A_R)_13',12' = z_12'/z_13'"""
    c = [num(x) for x in cs[8:13]]; a, a1 = num(cs[17]), num(cs[18]); q = [num(x) for x in cs[13:16]]; n = lambda be, ga: left_live(c, a, a1, num(be), num(ga), *q)['eq'][1:]
    r0, r1, r2 = n(0, 0), n(1, 0), n(0, 1); S = solve([[r1[i]-r0[i], r2[i]-r0[i]] for i in (0, 1)], [[-r0[i]] for i in (0, 1)]); z = c+[a, a1, S[0][0].mid(), S[1][0].mid()]+q+[num(x) for x in end(hs, es)+[hs[8], es[9], hs[9]]]
    R = live_system(z+[ZERO], True)[2]; return z+[(R.r[11][11]/(As[17][16]*bs[17]/bs[16])-R.r[12][12]).mid()]


def certificate(title, system, start, names, wrong=None, after=None, shift_center=False, radii=(70, 200)):
    """fixes len(start) - (number of equations) numbers, then Newton's method and Krawczyk's test.  wrong: {equation: value} from the beginning; after: the same after Newton's method"""
    x = [num(v) for v in start]; J = [v.g for v in system(variables(x))]; keep = choose(title, J); fix = [i for i in range(len(x)) if i not in keep]; rhs = dict(wrong or {})
    say('%s: %d equations, %d numbers; %s' % (title, len(J), len(x), 'fixed at the rational values given by the file: '+', '.join('%s = %.10f..' % (names[i], float(x[i])) for i in fix) if fix else 'nothing is fixed'))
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
if control: say('CONTROL', control, EN[CONST[control]] if control in CONST else '')
Z = certificate('live system', live_system, starting_values(), ZN, wrong={'E': {19: EPS}, 'H': {24: EPS}}.get(control), after={CONST[control]: EPS} if control in CONST else None, shift_center=control == 'shift')
for k, i in (('node', 1), ('k3right', 14), ('mix', 24)):
    if control == k: Z[i] = Z[i]+EPS
eq, L, R, S = live_system(Z, True); out0 = lambda vs: '%d of %d' % (sum(not v.has0() for v in vs), len(vs))
say('  consistency: equations excluding 0: %s; consequences excluding 0: %s' % (out0(eq), '; '.join('%s: %s' % (k, out0(v)) for k, v in S['consequence'].items())))
LIVE = L['c'][:3]+[L['u10'], L['u11']]
PZ = certificate('stages 2 to 8', lambda p: zero_weight_system(p, LIVE), P0, PN, wrong={7: EPS} if control == 'M' else None, after={7: EPS} if control == 'const_M' else None)
if control == 'k3left': PZ[2] = PZ[2]+EPS
eq, H = zero_weight_system(PZ, LIVE, True); say('  consistency: equations excluding 0: '+out0(eq)); complete_left(H, L, PZ[9], PZ[10])

# ---------------------------------------------------------------- hypotheses
for who, D in (('left', L['nonzero']), ('left', H.nonzero), ('right', R.nonzero)):
    for k, v in D.items(): need(who+': '+k, v)
for i in range(NL):
    for j in range(i): need('node difference (left) %d, %d' % (i+1, j+1), H.x[i]-H.x[j])
for i in range(NR):
    for j in range(i):
        if (i, j) != (12, 11): need('node difference (right) %d, %d' % (N-i, N-j), R.x[i]-R.x[j])
assert (R.x[12].m, R.x[12].r) == (R.x[11].m, R.x[11].r)                        # both are 1 - a
for i in range(NL):
    for j in range(NR): need('node difference (between) %d, %d' % (i+1, N-j), H.x[i]-S['y'][j])
for i in range(NR): need('eta_%d' % (N-i), S['eta'][i])


def defects(G, deg):
    """words of length <= deg-3 in A, C applied to A c^2 - c^3/3: elements of F_deg"""
    n = len(G.x); mv = lambda v: [total(G.A[i][j]*v[j] for j in range(i+1)) for i in range(n)]; cv = lambda v: [a*b for a, b in zip(G.x, v)]
    assert all((a-b).has0() for a, b in zip(mv([UNIT]*n), G.x)); new = [[a-b*b*b*Fr(1, 3) for a, b in zip(mv([x*x for x in G.x]), G.x)]]; out = list(new)
    for _ in range(deg-3): new = [f(v) for v in new for f in (mv, cv)]; out += new
    return out


def minor(name, G, deg, st):
    V = defects(G, deg); q = choose(name, [[v[i-1] for v in V] for i in st]); need(name, determinant([[V[k][i-1] for k in q] for i in st]))


minor('5 x 5 minor of F_6, left half, stages 2..6', H, 6, range(2, 7)); minor('8 x 8 minor of F_7, left half, stages 2..9', H, 7, range(2, 10)); minor("7 x 7 minor of F_7, right half, stages 2'..8'", R, 7, range(2, 9))

# ---------------------------------------------------------------- consistency: r_s w(A,C)1 = nu_s(w(J,t)1) for all words of length <= order(s), from the definition
if control == 'equal': R.x[12] = R.x[12]-EPS; S['y'][12] = S['y'][12]+EPS; R.A[12][0] = R.A[12][0]-EPS
for who, G in (('left', H), ('right', R)):
    n = len(G.x); bad = cnt = 0; level = [([UNIT]*n, [UNIT])]; top = max(G.order[1:])
    for ln in range(top+1):
        for v, f in level:
            for s in range(n):
                if ln <= G.order[s]: cnt += 1; bad += not (total(a*u for a, u in zip(G.r[s], v))-(f[0] if s == 0 else total(f[q]*G.nu[s][q] for q in range(1, len(f))))).has0()
        level = [q for v, f in level for q in (([total(G.A[i][j]*v[j] for j in range(i+1)) for i in range(n)], integ(f)), ([a*u for a, u in zip(G.x, v)], up(f)))] if ln < top else []
    say('consistency: orders and functionals of the rows r_s, %s half: %d of %d exclude 0' % (who, bad, cnt))

# ---------------------------------------------------------------- the tableau (CHECK.md, Section 6)
W = [0]+list(range(8, NL)); ZS = range(1, 8); A = [[ZERO]*N for _ in range(N)]; b = [ZERO]*N; eta = [UNIT]*NL+S['eta'][::-1]; pos = lambda i: N-1-i
for i in range(NL): A[i][:i+1] = H.A[i]
rhs = [[None]*NR for _ in range(7)]; pL = [power(x, 6) for x in H.x]; pR = [power(x, 6) for x in S['y']]
for i in range(NR):
    rA = [total(S['rho'][i][a]*H.A[k][j] for a, k in enumerate(W) if k >= j) for j in range(NL)]
    for j in ZS: A[pos(i)][j] = -rA[j]
    for j in range(i, NR): A[pos(i)][pos(j)] = R.A[j][i]
    for k in range(7): rhs[k][i] = B([ZERO]*(k+1)+[num(Fr(1, k+1))], S['f'][i])-total(rA[j]*pL[j][k] for j in range(NL))-total(R.A[j][i]*pR[j][k]*S['eta'][j] for j in range(i, NR))-total(A[pos(i)][j]*pL[j][k] for j in ZS)
G = solve(S['V'], rhs)
for i in range(NR):
    for a, j in enumerate(W): A[pos(i)][j] = G[a][i]
A = [[A[i][j]*eta[j]/eta[i] if j != i and i >= NL else A[i][j] for j in range(N)] for i in range(N)]; x = H.x+S['y'][::-1]
for a, j in enumerate(W): b[j] = S['b'][a]
b[NL:] = eta[NL:]
assert all(A[i][j].is0() for i in range(N) for j in range(i+1, N)) and all(b[j].is0() for j in ZS)
NONZERO.sort(); say('%d numbers certified nonzero; the smallest:' % len(NONZERO), '; '.join('%s: %s' % (n, sci(v)) for v, n in NONZERO[:8])); nd = [v for v in NONZERO if v[1].startswith('node')]; say('%d node differences, the smallest:' % len(nd), '; '.join('%s: %s' % (n[16:], sci(v)) for v, n in nd[:3]), '| smallest eta:', next('%s %s' % (n, sci(v)) for v, n in NONZERO if n.startswith('eta')), '| smallest z:', next('%s %s' % (n, sci(v)) for v, n in NONZERO if 'z of' in n))
say('minors and other numbers:', '; '.join('%s: %s' % (n, sci(v)) for v, n in NONZERO if not n.startswith(('node', 'eta')) and 'z of' not in n))
say('explicit stages:', [i+1 for i in range(N) if A[i][i].is0()], '| row sums contain the nodes:', all((total(A[i])-x[i]).has0() for i in range(N)), '| nodes: smallest %.4f, largest %.4f' % (min(map(float, x)), max(map(float, x))))
say('largest radius of a coefficient: A %s, b %s | max |a_ij| %s, max |b_i| %s, smallest nonzero |b_i| %s' % (sci(max(v.r for r in A for v in r)), sci(max(v.r for v in b)), sci(max(v.mag() for r in A for v in r)), sci(max(v.mag() for v in b)), sci(min(b[j].mig() for j in range(N) if j not in ZS))))
dist = lambda p: max(p, key=lambda q: q[0]); da = dist([((A[i][j]-As[i][j]).mag(), (i+1, j+1)) for i in range(N) for j in range(i+1)]); db = dist([((b[i]-bs[i]).mag(), i+1) for i in range(N)])
say('largest distance from the stored decimals: A %s at %s, b %s at %s | time %.0f s' % (sci(da[0]), da[1], sci(db[0]), db[1], time.time()-START))
if control == 'diag': A[12][12] = A[12][12]+EPS; A[12][11] = A[12][11]-EPS
if 'out' in opt:
    def dec(v, D=120): n = (v.m*10**D+ONE//2) >> P; s = str(abs(n)).rjust(D+1, '0'); return ('-' if n < 0 else '')+s[:-D]+'.'+s[-D:]
    assert max(v.r for r in A for v in r) < unit(125) and max(v.r for v in b) < unit(125)
    with open(opt['out'], 'x') as f:
        f.write('# every coefficient is within 1e-119 of an exact DIRK method with 29 stages and order 17 (certify.py, CHECK.md)\n')
        for i in range(N):
            for j in range(i+1): f.write('a %d %d %s\n' % (i+1, j+1, dec(A[i][j])))
        for j in range(N): f.write('b %d %s\n' % (j+1, dec(b[j])))
if 'trees' in opt:
    top = int(opt['trees']); r = residuals(A, b, top, beyond=1000); up_ = lambda n: sci(n << (P-560))
    say('trees of orders 1..%d: %d; residuals that exclude 0: %d, by order %s; largest bound of |residual| %s' % (top, sum(r[k][0] for k in range(1, top+1)), sum(r[k][1] for k in range(1, top+1)), {k: r[k][1] for k in range(1, top+1) if r[k][1]}, up_(max(r[k][2] for k in range(1, top+1)))))
    say('order %d: %d trees with at least two subtrees at the root, %d exclude 0, largest bound of |residual| %s' % (top+1, r[top+1][0], r[top+1][1], up_(r[top+1][2])))
say('time %.0f s' % (time.time()-START))
