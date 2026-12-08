"""Certificate of CHECK.md.   python3 certify28.py METHOD_FILE [out NEWFILE | control NAME]
METHOD_FILE gives starting values, the rational numbers r3, x6/c, theta, and the decimals for the comparison; nothing else."""
import sys, time, pickle
import iv, build28
from build28 import *
t0 = time.time(); args = sys.argv[1:]; mode = args[1] if len(args) > 1 else None; name = args[2] if len(args) > 2 else None; control = name if mode == 'control' else None
EPS = Fr(1, 10**40); u10 = lambda e: (1 << P)//10**e; n = 28
A0 = [[Fr(0)]*n for _ in range(n)]; b0 = [Fr(0)]*n; head = []
for l in open(args[0]):
    w = l.split()
    if w[0] == '#' and '=' in l: head.append(l.split('=')[1].split())
    if w[0] == 'a': A0[int(w[1])-1][int(w[2])-1] = Fr(w[3])
    if w[0] == 'b': b0[int(w[1])-1] = Fr(w[2])
c0 = [sum(r) for r in A0]; lin9, hid = [[Fr(s) for s in h] for h in head]; assert len(lin9) == 9 and len(hid) == 6
fixed = {'r3': hid[1], 'x6/c': hid[2], 'theta': hid[5]}; ratio = Fr(1, 3); x, w_, al, w3, w4, a4, c, D_, X = lin9
start = [lin9[0]/c0[3], x, w_, al, w3, w4, a4, c, D_, X, 1-c0[28-12], hid[0], hid[3], hid[4]]; start = [iv(v) for v in start]
print('%d bits; fixed rational numbers: c_2/c_4 = 1/3, r3 = %s, x6/c = %s, theta = %s' % (P, *fixed.values()))
# fixed choices of pivots (indices only)
F = left_functionals(*start[:7]); PICK['z'] = max(range(3), key=lambda i: F['z'][i].mig()); R = right_functionals(*start[7:11], F); PICK['ga'] = max(range(4, 8), key=lambda i: R['ga'][i].mig())
R = right_functionals(*start[7:11], F); PICK['om'] = max(range(3), key=lambda i: R['aom'][i].mig()); print('choices:', PICK)
shift = {}
def Fun(v): return [f-shift[i] if i in shift else f for i, f in enumerate(system(v, fixed))]
x0 = newton(Fun, start, 4)
if control: print('CONTROL', control)
if control == 'shift': x0[1] = (x0[1]+EPS).mid()
if control == 'const': shift = {12: iv(EPS)}                                  # constant in S_12, box not moved
if control == 'moment': beta[3][4] += EPS
if control == 'dependent': Fun = lambda v: (lambda f: f[:12]+[f[11]*2]+f[13:])(system(v, fixed))
if control and control[:2] == 'EQ': shift = {int(control[2:]): iv(EPS)}; x0 = newton(Fun, x0, 5)       # only this equation violated, zero of the shifted system
try: verdict, X1 = krawczyk(Fun, x0, u10(90))
except ZeroDivisionError as e: print('  Jacobian not certified regular:', e); sys.exit()
if verdict != 'PASSED': sys.exit()
verdict, V = krawczyk(Fun, x0, u10(230)); assert verdict == 'PASSED'           # the same zero, since the first box contains only one
if control in NAMES: k = NAMES.index(control); V[k] = V[k]+EPS
for nm, v in zip(NAMES, V): print('  %-6s = %.17f' % (nm, ((v.a+v.b) >> 1)/(1 << P)))
# ---------- numbers that must not vanish ----------
NZ = []
def need(nm, v): v = val(v); assert not v.has0(), 'not certified nonzero: '+nm; NZ.append((v.mig(), nm))
F, R, RH, S = parts(V, fixed, True); LH = left_half(F, ratio, EPS if control == 'thetaL' else 0); d, k, x, y, w = (F[q] for q in 'dkxyw'); c, D_ = R['c'], R['D']; r2, r3 = V[11], iv(fixed['r3'])
need('JJ(qq\')(x)', F['kd']); need('Ju4(x)', ev(J(F['u4']), x)); need('lam_0', F['lam'][0]); need('Q(y)', ev(F['Q'], y)); need('JF5(y)', ev(J(F['F5']), y)); need('F5(w)', ev(F['F5'], w)); need('zeta on t^i base', F['z'][PICK['z']])
need('delta_w3 on B_6', max(F['e'], key=lambda v: v.mig())); need('Jf6(y)', ev(J(F['f6']), y)); need('f6(w4)', ev(F['f6'], F['w4'])); need('(r_11)_5', LH.r11_5); need('n_4', LH.n4); need('1-theta_L', 1-LH.thL); need('a_32', LH.A[2][1])
need('ga coefficient', R['ga'][PICK['ga']]); need('B(om,h3)', R['aom'][PICK['om']]); need('[01]', R['b01'])
for i in (0, 1): need("nu_%d'(v0)" % (12+i), ap(R['nus'][i], R['v0']))
for nm, v in (('c', c), ('D', D_), ('D+1', D_+1), ('r2', r2), ('1-2r2', 1-2*r2), ('r3', r3), ('r3-r2', r3-r2), ('1-r2', 1-r2), ('1-r3', 1-r3), ('6r2r3-4(r2+r3)+3', RH.k), ('1-theta', 1-iv(fixed['theta']))): need(nm, v)
for i in (5, 7, 8, 9): need("c-(1+D)x%d'" % (i+1), c-(1+D_)*RH.c[i])
for s_, H_ in (('left', LH), ('right', RH)):
    for i, v in enumerate(H_.zeta): need('%s zeta_%d' % (s_, i+6), v)
nodes = LH.c+S['y'][::-1]; same = {(4, 5), (6, 7), (8, 9), (11, 12), (24, 25)}; nd = []
for i in range(n):
    for j in range(i):
        if (j+1, i+1) not in same: need('c_%d-c_%d' % (j+1, i+1), nodes[i]-nodes[j]); nd.append(NZ[-1])
for i, v in enumerate(S['eta']): need('eta_%d' % (n-i), v)
assert len(nd) == 378-5; print('smallest difference of nodes:', ten(min(nd)[0]), min(nd)[1], '| all 373 differences except', sorted(same), 'are not 0')
# structural zeros that the proof uses
assert all(exact0(r[j]) for o, r, f in LH.rows if o >= 7 for j in ZL); assert all(exact0(r[1]) for o, r, f in LH.rows if o >= 4); assert sum(o >= 7 for o, r, f in LH.rows) == 4 and sum(o >= 6 for o, r, f in LH.rows) == 7
# ---------- dimensions of F_6, F_7 ----------
def scaled(v): m = max(e.mag() for e in v); return [I((e.a << P)//m, -((-e.b << P)//m)) for e in v]
def minor(H_, deg, size, stages):
    """vectors u(A,C)(Ac^(k-1)-c^k/k), |u|+k <= deg; choice of `size` of them by pivoting on midpoints, then a certified determinant"""
    N = len(H_.c); Am = lambda v: [sum((H_.A[i][j]*v[j] for j in range(i)), Z0) for i in range(N)]; Cm = lambda v: [p*q for p, q in zip(H_.c, v)]; lev = {1: []}; allv = []
    for q in range(2, deg+1):
        p = [pw(ci, q) for ci in H_.c]; dq = [a-e[q]*Fr(1, q) for a, e in zip(Am([e[q-1] for e in p]), p)]; new = [('q%d' % q, dq)]+[('A'+s_, Am(v)) for s_, v in lev[q-1]]+[('C'+s_, Cm(v)) for s_, v in lev[q-1]]
        lev[q] = new; allv += new
    assert all(v[0].has0() for s_, v in allv); rows = [(s_, scaled([v[i-1] for i in stages])) for s_, v in allv if max(v[i-1].mag() for i in stages) > u10(60)]; mid = [[e.mid() for e in v] for s_, v in rows]; chosen = []; cols = []
    for _ in range(size):
        b, i, j = max((mid[i][j].mag(), i, j) for i in range(len(mid)) if i not in chosen for j in range(len(stages)) if j not in cols); chosen.append(i); cols.append(j); pv = mid[i]
        for l in range(len(mid)):
            if l not in chosen: q = (mid[l][j]/pv[j]).mid(); mid[l] = [(a-q*e).mid() for a, e in zip(mid[l], pv)]
    rest = max(e.mag() for l, r in enumerate(mid) if l not in chosen for e in r); return [rows[i][0] for i in chosen], det([[rows[i][1][j] for j in cols] for i in chosen]), [stages[j] for j in cols], rest
for nm, H_, deg, size, st in (('F_6 left', LH, 6, 7, list(range(2, 15))), ('F_7 left', LH, 7, 10, list(range(2, 15))), ("F_6 right", RH, 6, 7, list(range(2, 15)))):
    ws, dt, cols, rest = minor(H_, deg, size, st); need('minor '+nm, dt); print('%s: dimension >= %d; minor %s of %s at the stages %s (remainder of the other vectors, not used: %s)' % (nm, size, show(dt), ' '.join(ws), cols, ten(rest)))
# ---------- tableau ----------
N = 14; At = [[Z0]*n for _ in range(n)]; eta = [ONE]*N+S['eta'][::-1]; A2 = [[RH.A[j][i] if j > i else Z0 for j in range(N)] for i in range(N)]
for i in range(N): At[i][:i] = LH.A[i]
pL = [pw(v, 5) for v in LH.c]; py = [pw(v, 5) for v in S['y']]; rhs = [[None]*N for _ in range(6)]
for i in range(N):
    ro = [Z0]*N
    for a, j in enumerate(WL): ro[j] = S['rho'][i][a]
    rA = [sum((ro[l]*LH.A[l][j] for l in range(j+1, N)), Z0) for j in range(N)]
    for j in ZL: At[n-1-i][j] = -rA[j]
    for j in range(N): At[n-1-i][n-1-j] = A2[i][j]
    # b u_i X v eta = <f_i(1-t) J v^>, v = t^q: rho_i A1 c^q + (A21)_i c^q + (A2)_i (Y^q eta)_right
    for q in range(6): rhs[q][i] = S['mom'][i][q+1]*Fr(1, q+1)-sum((rA[j]*pL[j][q] for j in WL), Z0)-sum((A2[i][j]*py[j][q]*S['eta'][j] for j in range(N)), Z0)
sol = solve(S['V'], rhs)
for i in range(N):
    for a, j in enumerate(WL): At[n-1-i][j] = sol[a][i]
At = [[At[i][j]*eta[j]/eta[i] if j < i else At[i][j] for j in range(n)] for i in range(n)]; assert all(exact0(At[i][j]) for i in range(n) for j in range(i, n))
b = [Z0]*n
for a, j in enumerate(WL): b[j] = S['b1'][a]
for i in range(N): b[n-1-i] = S['eta'][i]
NZ.sort(); print('%d numbers certified nonzero; the smallest: %s' % (len(NZ), ', '.join('%s %s' % (nm, ten(v)) for v, nm in NZ[:10])))
print('theta_L = %.15f, be = %.12f' % (((LH.thL.a+LH.thL.b) >> 1)/(1 << P), F['be'].a/(1 << P)))
print('largest radius of a coefficient: A %s, b %s; max|a_ij| %s, max|b_i| %s' % (ten(max(v.rad() for r in At for v in r)), ten(max(v.rad() for v in b)), ten(max(v.mag() for r in At for v in r)), ten(max(v.mag() for v in b))))
dA = max((At[i][j]-iv(A0[i][j])).mag() for i in range(n) for j in range(i)); db = max((p-iv(q)).mag() for p, q in zip(b, b0)); print('distance from the stored decimals: A <= %s, b <= %s' % (ten(dA), ten(db)))
rs = [sum(At[i], Z0)-nodes[i] for i in range(n)]; print('consistency: row sums minus nodes contain 0: %s (largest bound %s)' % (all(v.has0() for v in rs), ten(max(v.mag() for v in rs))))
e16 = 16*sum((p*pw(q, 15)[15] for p, q in zip(b, nodes)), Z0)-1; print('order 16, bushy tree: 16 b c^15 - 1 =', show(e16), '(excludes 0: %s)' % (not e16.has0()))
pickle.dump(([[(v.a, v.b) for v in r] for r in At], [(v.a, v.b) for v in b], P), open('tmp/tab_%s.pkl' % (control or 'cert').replace('/', '_'), 'wb'))
if mode == 'out':
    E = 130; dec = lambda v: (lambda m: ('-' if m < 0 else '')+str(abs(m)).rjust(E+1, '0')[:-E]+'.'+str(abs(m)).rjust(E+1, '0')[-E:])((((v.a+v.b)//2)*10**E+(1 << (P-1))) >> P); assert max(v.rad() for r in At+[b] for v in r) < u10(E+1)
    with open(name, 'x') as f:
        f.write('# within 1e-%d of an exact explicit Runge-Kutta method with 28 stages and order 15 (certify28.py)\n' % (E-1))
        for i in range(n):
            for j in range(i): f.write('a %d %d %s\n' % (i+1, j+1, dec(At[i][j])))
        for j in range(n): f.write('b %d %s\n' % (j+1, dec(b[j])))
print('time %.0f s' % (time.time()-t0))
