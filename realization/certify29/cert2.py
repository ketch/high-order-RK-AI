"""General certifier for the second part (linear system, opening 5 + new stages + chain) of the two-part constructions, and the join.
Generalizes realization/checks/orders26_27_exact/second.py (fixed choices for 26/27 there) to any stored second part in the json
layout of the searches (fields op, e, K, I, d, marks, x, stages = [order, node, functional]); see NOTES.md for the mathematics.

Unknowns (all coordinates): d, a (scale of the first part), chain nodes x_1..x_I, and for every new stage its node y and all moments
f(1), f(s), ..., f(s^o) of its functional (stored functionals divided by their largest moment, as in the build).
Equations (Lemma A of realization/nonlinear/build/NOTES.md for a linear system): for a new stage of order o, f(J .) and f((s-y) .)
lie in the span L(o-1) of the functionals of the earlier rows of order >= o-1 (opening rows BASE as in second.py, new stages),
written as the residuals of a fit on a fixed square minor (one equation per basis vector of U(o-1) = annihilator of L(o-1));
Lemma D: dim U(o-2) of the multiplication equations are left out (for o-2 >= 7); then psi_0 in L(e), psi_i J in L(e) + <psi_1..psi_(i-1)>.
Slice: the coordinates not chosen by a column-pivoted QR (mpmath) of the Jacobian at the stored zero are fixed at dyadic
rationals (midpoints of the stored decimals). Then Newton (marks at their midpoints) and Krawczyk's test with the marks as balls.
After the test, on the certified box: the Lemma-D minors, the tableau of the second part (every division certified), (H3), and,
if a first part is given, the join of Theorem E, (p+1) b c^p - 1, tree tests by spans [N] and the export of the tableau.

usage: python3 -B cert2.py SECOND.json OPENING.json MARKS.json BITS OUTDIR [BOX1,BOX2,...] [controls]
  MARKS.json: output of pred28.py (fields ratios, A, B, mark_stages) or {"ratios": [[mid, rad], ...]} (then no join)."""
import sys, os, json, time, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checks', 'orders20_23_exact'))
if os.environ.get('RK_LIB'): sys.path.insert(0, os.environ['RK_LIB'])
from ballc import *
from opening import pick
import mpmath
Fr = Fraction; T0 = time.time()
def stamp(): return '[%.0f s]' % (time.time()-T0)
D = json.load(open(sys.argv[1])); O = json.load(open(sys.argv[2])); MK = json.load(open(sys.argv[3])); BITS = int(sys.argv[4]); OUT = sys.argv[5]
BOXES = sys.argv[6].split(',') if len(sys.argv) > 6 else ['1e-100']; CONTROLS = sys.argv[7:] == ['controls']
os.makedirs(OUT, exist_ok=True); setprec(BITS)
e, I_, KD = D['e'], D['I'], D['K']; n0 = KD+1; P_ = KD+e+3; ORD = [s[0] for s in D['stages']]; NST = len(ORD); NG = n0+1-I_
assert D['op'] == 5 and len(D['marks']) == NG-1 and len(D['x']) == I_
def loadx(t):
    """ball [m +- r] from a pair of decimal strings (m, r); keeps the error of parsing m at the working precision (arb_set_fmpq), and 1e-4 relative for the printed r"""
    m, r = R(t[0]), R(t[1]); return blow(m, r*R('1.0001')+m.rad())
RAT = [loadx(t) for t in MK['ratios']]; assert len(RAT) == NG-2; RATB = list(RAT); RATM = [mid(t) for t in RAT]
ratios = list(RATM)                      # the marks in use (midpoints for Newton, balls for Krawczyk and everything after it)
print('order %d: second part with %d new stages of orders %s, e = %d, I = %d, %d marks (0, a, a*ratios); predictor marks known to radius %s' % (P_, NST, ORD, e, I_, NG, small(biggest([t.rad() for t in RAT]))), flush=True)
# exact opening (as second.py; checked by exact_opening.py)
from opening import root_k
KK = root_k(); q_ = lambda l: ev([R(Fr(x)) for x in l], KK) if l else R(0); rt = q_(O['disc'][0]).sqrt(); cv = lambda t: q_(t[0])+rt*q_(t[1])
oA, oc, oz = [[cv(t) for t in r][:i] for i, r in enumerate(O['A'])], [cv(t) for t in O['c']], [cv(t) for t in O['z']]; orow = [(o, [cv(t) for t in f], [cv(t) for t in r]) for o, f, r in O['rows']]
assert [o for o, f, r in orow[-6:]] == [7, 7, 8, 8, 8, 9] and orow[0][0] == 99 and all(o <= 9 for o, f, r in orow[1:])
BASE = {7: [orow[0]]+orow[-6:-1], 8: [orow[0]]+orow[-4:-1], 9: [orow[0], orow[-1]]}
for j in range(10, e+3): BASE[j] = [orow[0]]
assert min(ORD) >= 8
# coordinates
NM = ['d', 'a']+['x%d' % (i+1) for i in range(I_)]
for k, o in enumerate(ORD): NM += ['y%d' % (k+1)]+['f%d[%d]' % (k+1, i) for i in range(o+1)]
def norm_f(f): f = [R(Fr(t)) for t in f]; m = max(f, key=lambda t: float(abs(t).mid().str(17, False))); m = abs(m); return [t/m for t in f]
V0 = [R(Fr(D['d'])), R(Fr(D['marks'][0]))]+[R(Fr(t)) for t in D['x']]
for o, y, f in D['stages']: assert len(f) == o+1; V0 += [R(Fr(y))]+norm_f(f)
V0 = [mid(t) for t in V0]; assert len(V0) == len(NM)
def unpack(v):
    d, a = v[0], v[1]; xs = list(v[2:2+I_]); k = 2+I_; st = []
    for o in ORD: st.append((v[k], list(v[k+1:k+2+o]))); k += o+2
    assert k == len(v); return d, a, xs, st
def psis(d, a, xs):
    """psi_I(p) = int_0^1 prod over the marks m of (1 - t - m) p(t/d) dt on s-monomials; psi_(i-1) = psi_i((s - x_i) .)"""
    N = e+I_+4; w = prod(*[[1-m, R(-1)] for m in [R(0), a]+[a*t for t in ratios]]); f = [sum((c*Fr(1, i+j+1) for j, c in enumerate(w)), R(0))*(1/d)**i for i in range(N)]; out = [f]
    for x in reversed(xs): f = [f[i+1]-x*f[i] for i in range(len(f)-1)]; out.insert(0, f)
    return out
# frozen choices: minors of the fits (ids), monomials left out by Lemma D (DROP)
ids = []; DROP = {}; KER = {}
class Ctr: n = 0
def weights(fs, j, targets):
    m = len(fs); assert m <= j+1; M = [[f[i] if i < len(f) else R(0) for f in fs] for i in range(j+1)]
    if Ctr.n == len(ids): ids.append(sorted(pick(M, m)))
    I = ids[Ctr.n]; Ctr.n += 1; W = solve([M[i] for i in I], [[t[i] for t in targets] for i in I]); rest = [i for i in range(j+1) if i not in I]
    return [[dot([q[l] for q in W], M[i])-t[i] for i in rest] for l, t in enumerate(targets)], rest
def kerbasis(fs, j, key):
    """basis of the annihilator of the functionals fs on P_j: one vector per free monomial (choice frozen under key)"""
    M = [[f[i] if i < len(f) else R(0) for i in range(j+1)] for f in fs]
    if key not in KER: KER[key] = sorted(pick([list(t) for t in zip(*M)], len(fs)))
    I = KER[key]; fr = [i for i in range(j+1) if i not in I]; W = solve([[r[i] for i in I] for r in M], [[-r[i] for i in fr] for r in M]); out = []
    for l, i0 in enumerate(fr):
        p = [R(0)]*(j+1); p[i0] = R(1)
        for i, row in zip(I, W): p[i] = row[l]
        out.append(p)
    return out
def Lrows(st, k, j): return [r[1] for r in BASE[j]]+[st[l][1] for l in range(k) if ORD[l] >= j]
def system(v, info=None):
    Ctr.n = 0; d, a, xs, st = unpack(v); eq = []
    for k, o in enumerate(ORD):
        y, f = st[k]; (r1, r2), rest = weights(Lrows(st, k, o-1), o-1, [nJ(f), ns(f, y)])
        if o-2 >= 7:
            fs2 = Lrows(st, k, o-2); mdim = (o-1)-len(fs2)
            if mdim > 0:
                if k not in DROP:
                    G = [J(g) for g in kerbasis(fs2, o-2, ('g', k))]; C = [[g[i] for g in G] for i in rest]; DROP[k] = sorted(rest[i] for i in pick(C, mdim))
                r2 = [t for i, t in zip(rest, r2) if i not in DROP[k]]
        if info is not None: info.append(('stage %d' % (k+1), o, len(rest), len(r1)+len(r2)))
        eq += r1+r2
    ps = psis(d, a, xs); fs = Lrows(st, NST, e); (q0, q1), rest = weights(fs, e, [ps[0], nJ(ps[1])]); eq += q0+q1
    if info is not None: info.append(('chain 0, 1', e, len(rest), 2*len(rest)))
    for i in range(2, I_+1):
        fs = fs+[ps[i-1]]
        if len(fs) == e+1: break
        (qi,), rest = weights(fs, e, [nJ(ps[i])]); eq += qi
        if info is not None: info.append(('chain %d' % i, e+1, len(rest), len(rest)))
    return eq
info = []; f0 = system(V0, info); NEQ = len(f0)
print('%s equations %d (Lemma D left out %d: %s), coordinates %d; max|F| at the stored zero %s' % (stamp(), NEQ, sum(len(t) for t in DROP.values()), {k+1: t for k, t in DROP.items()}, len(NM), small(biggest(f0))), flush=True)
for t in info: print('   %-10s order %2d  dim U %2d  equations %2d' % t)
# slice: column-pivoted QR of the Jacobian (rows scaled to unit length) in mpmath, 60 digits
setprec(max(600, BITS//4)); _, Jf = jac(system, V0); setprec(BITS)
mpmath.mp.dps = 60; Jm = [[mpmath.mpf(t.mid().str(70, False)) for t in r] for r in Jf]
Jm = [[t/mpmath.sqrt(mpmath.fsum(s*s for s in r)) for t in r] for r in Jm]
cols = [[Jm[i][j] for i in range(NEQ)] for j in range(len(NM))]; nrm = [mpmath.fsum(t*t for t in c) for c in cols]; act = []; Q = []; piv = []
for step in range(NEQ):
    j = max((j for j in range(len(NM)) if j not in act), key=lambda j: nrm[j]); act.append(j); piv.append(mpmath.sqrt(nrm[j])); qv = [t/piv[-1] for t in cols[j]]
    for l in range(len(NM)):
        if l not in act: s = mpmath.fsum(a*b for a, b in zip(qv, cols[l])); cols[l] = [a-s*b for a, b in zip(cols[l], qv)]; nrm[l] = mpmath.fsum(t*t for t in cols[l])
rest_norm = max(nrm[j] for j in range(len(NM)) if j not in act)
print('%s slice by pivoted QR: %d unknowns kept; pivots from %s down to %s; largest remaining column norm %s (the null space: gauge and family)' % (stamp(), len(act), mpmath.nstr(piv[0], 3), mpmath.nstr(piv[-1], 3), mpmath.nstr(mpmath.sqrt(rest_norm), 3)), flush=True)
act = sorted(act)
# fixed coordinates: the stored value rounded to 120 significant digits, an exact decimal rational; enclosed by a ball (arb_set_fmpq), so every
# statement below holds uniformly in that ball and in particular for the exact decimal, which is what box.json records under "fixed"
FIXS = {i: V0[i].str(120, radius=False) for i in range(len(NM)) if i not in act}; FIX = {i: R(Fr(s)) for i, s in FIXS.items()}
for i, t in FIX.items(): V0[i] = t
print('   fixed coordinates (%d): %s' % (len(FIX), ' '.join(NM[i] for i in sorted(FIX))), flush=True)
def expand(w): z = list(V0); [z.__setitem__(i, t) for i, t in zip(act, w)]; return z
F = lambda w: system(expand(w)); nid = len(ids)
w = newton(F, [V0[i] for i in act], 6)
print('%s distance of the Newton zero (marks at midpoints) from the stored zero: %s' % (stamp(), small(biggest([a-V0[i] for a, i in zip(w, act)]))), flush=True)
ratios[:] = RATB
if CONTROLS:
    eps = R('1e-40')
    def attempt(name, f):
        try: f(); print('   CONTROL', name, ': PASSED')
        except ArithmeticError as x: print('   CONTROL', name, ': rejected,', x)
    attempt('unchanged', lambda: krawczyk(F, w, BOXES[0]))
    g = random.Random(3)
    for i in sorted(g.sample(range(len(w)), 4)): attempt('center, unknown %s + 1e-40' % NM[act[i]], lambda: krawczyk(F, w[:i]+[w[i]+eps]+w[i+1:], BOXES[0]))
    for i in sorted(g.sample(range(NEQ), 6))+[NEQ-1]: attempt('1e-40 added to equation %d' % (i+1), lambda: krawczyk(lambda q: [t+eps if k == i else t for k, t in enumerate(F(q))], w, BOXES[0]))
    for i in range(len(RATB)): ratios[i] = RATB[i]+eps; attempt('mark ratio %d + 1e-40' % (i+1), lambda: krawczyk(F, w, BOXES[0])); ratios[i] = RATB[i]
    sys.exit()
for r in BOXES: Vb = krawczyk(F, w, r); print('   ', stamp(), flush=True)
assert len(ids) == nid
Z = expand(Vb); d, a, xs, st = unpack(Z)
def enc(t):
    """(midpoint string, radius) such that [string +- radius] contains the ball t (radius covers the printing, rounded up)"""
    s = t.mid().str(700, False); e = (abs(R(s)-t.mid())+t.rad()).mag()*R('1.001'); return [s, e.mag().str(5, False)]
json.dump({'names': NM, 'active': [NM[i] for i in act], 'fixed': {NM[i]: s for i, s in FIXS.items()},
           'box': [enc(t) for t in Z], 'ratios': MK['ratios'], 'drop': {str(k+1): t for k, t in DROP.items()}},
          open(os.path.join(OUT, 'box.json'), 'w'))
print('certified box written to %s/box.json; largest radius %s' % (OUT, small(biggest([t.rad() for t in Z]))), flush=True)
# Lemma D minors on the box
Ctr.n = 0
for k, o in enumerate(ORD):
    if k in DROP:
        y, f = st[k]; Ctr.n = 0; rest_ = None
        fs1 = Lrows(st, k, o-1); M = [[t[i] if i < len(t) else R(0) for t in fs1] for i in range(o)]
        G = [J(g) for g in kerbasis(Lrows(st, k, o-2), o-2, ('g', k))]; C = [[g[i] for g in G] for i in DROP[k]]
        solve(C, [[R(int(i == l)) for l in range(len(C))] for i in range(len(C))])
        det = C[0][0] if len(C) == 1 else None
        print('   Lemma D at new stage %d (order %d): %d multiplication equation(s) left out (monomials %s); the minor of the coefficients of J g, g in U(%d), is regular%s' % (k+1, o, len(C), DROP[k], o-2, '' if det is None else ' (value %s)' % det.str(6)))
# the second part on the box: stages, rows, chain (every division and every pick certified by ball arithmetic)
Ab, cb, zb = [list(r) for r in oA], list(oc), list(oz); rows = {j: [(o, f, list(r)) for o, f, r in b] for j, b in BASE.items()}; worst = [R(0)]
def combo(use, j, tg):
    M = [[r[1][i] if i < len(r[1]) else R(0) for r in use] for i in range(j+1)]; II = pick(M, len(use)); W = solve1([M[i] for i in II], [tg[i] for i in II])
    res = [dot(W, M[i])-tg[i] for i in range(j+1)]
    if not all(t.has0() for t in res): raise ArithmeticError('an overdetermined combination is inconsistent on the box (a residual excludes 0)')
    worst[0] = biggest([worst[0]]+res); return [dot(W, [r[2][i] if i < len(r[2]) else R(0) for r in use]) for i in range(len(cb))]
def add(o, y, f, use, prev=None):
    g = combo(use, o-1, nJ(f)); p = prev if prev is not None else combo(use, o-1, ns(f, y)); n = len(cb); m = [p[i]/(y-cb[i]) for i in range(n)]
    Ab.append([g[i]+dot(m[i+1:], [Ab[l][i] for l in range(i+1, n)]) for i in range(n)]); zb.append(f[0]+dot(m, zb)); cb.append(y); return (o, f, [-t for t in m]+[R(1)])
for k, o in enumerate(ORD):
    new = add(o, *st[k], rows[o-1])
    for j in rows:
        if j <= o: rows[j].append(new)
Tn = rows[e]; ps = psis(d, a, xs); rho = combo(Tn, e, ps[0]); nT = len(Tn)
for i in range(1, I_+1): new = add(e+1, xs[i-1], ps[i][:e+2], Tn[:e+1], rho); Tn.append(new); rho = new[2]
H = [combo(Tn[:e+1], e, [R(int(i == k)) for i in range(e+1)]) for k in range(e+1)]; n2 = len(cb)
eqn = [(i+1, j+1) for i in range(n2) for j in range(i) if (cb[i]-cb[j]).has0()]
print('second part: %d stages; %d independent rows of order >= %d on P_%d; overdetermined combinations consistent (all balls contain 0, <= %s)' % (n2, e+1, e, e, small(worst[0])))
print('   pairs of equal nodes (all in the opening): %s; smallest distance of other nodes (physical) %s; smallest |z| of the new stages %s' % (eqn, small(least([(cb[i]-cb[j])*d for i in range(n2) for j in range(i) if (i+1, j+1) not in eqn])), small(least(zb[15:]))))
assert all(i <= 15 for i, j in eqn)
g = random.Random(11); w1 = w2 = w3 = R(0)
for _ in range(200):
    l = g.randint(0, e+1); u, co, dg = [mid(t) for t in zb], R(1), 0
    for _ in range(l):
        dg += 1
        if g.random() < .5: u = [dot(Ab[i], u[:i]).mid() if i else R(0) for i in range(n2)]; co = co/dg
        else: u = [(p*q).mid() for p, q in zip(cb, u)]
    for i in range(I_+1):
        t = dot([p*q**i for p, q in zip(rho, cb)], u)-co*ps[I_][l+i]
        if l <= e or i < I_: w1 = biggest([w1, t])
        else: w3 = biggest([w3, t])
    if l <= e: w2 = biggest([w2]+[dot(r, u)-(co if k == l else 0) for k, r in enumerate(H)])
print('   [N] 200 random words: (H1), (H2) %s; coefficient rows %s; control, one letter more: %s' % (small(w1), small(w2), small(w3)))
marks = [R(0), a]+[a*t for t in ratios]; X2 = [1-d*t for t in cb]
for t in rho: chk(t)
for t in X2:
    for m in marks: chk(t-m)
for i in range(NG):
    for j in range(i): chk(marks[i]-marks[j])
print('   (H3): smallest |rho| %s, smallest distance node - mark %s, smallest distance of two marks %s' % (small(least(rho)), small(least([t-m for t in X2 for m in marks])), small(least([marks[i]-marks[j] for i in range(NG) for j in range(i)]))), flush=True)
if 'A' not in MK: print('no first part given: no join.', stamp()); sys.exit()
# Theorem E (as in second.py): quantities are vectors of coefficients of k_1..k_n; polynomials through Lagrange's basis at the marks
PA = [[loadx(t) for t in r] for r in MK['A']]; PB = [[loadx(t) for t in r] for r in MK['B']]; ms = MK['mark_stages']; assert len(PB) == n0 and len(ms) == NG
n1 = len(PA); n = n1+n2
def lcv(qq, V_): V_ = [list(u)+[R(0)]*(n-len(u)) for u in V_]; return [dot(qq, [u[j] for u in V_]) for j in range(n)]
unit = lambda i: [R(int(i == j)) for j in range(n)]; U = [[a*t for t in r] for r in PA]
lag = [comb((1/prod(*[[m-qq] for qq in marks if qq is not m])[0], prod(*[lin(qq) for qq in marks if qq is not m]))) for m in marks]; dlag = [[k*t for k, t in enumerate(l)][1:] for l in lag]
Y0 = lambda t: lcv([a*(t/a)**(k+1)/(k+1) for k in range(n0)], PB); dY0 = lambda t: lcv([(t/a)**k for k in range(n0)], PB); gap = [lcv([R(1), R(-1)], [U[s], Y0(m)]) for s, m in zip(ms, marks)]
Y = lambda t: lcv([R(1)]+[ev(l, t) for l in lag], [Y0(t)]+gap); dY = lambda t: lcv([R(1)]+[ev(l, t) for l in dlag], [dY0(t)]+gap); Fm = [lcv([R(1), R(-1)], [unit(s), dY(m)]) for s, m in zip(ms, marks)]
beta = lambda i, p: dot(p, [Fr(factorial(i)*factorial(k), factorial(i+k+1)) for k in range(len(p))]); JL = [[beta(i, J(l)) for l in lag] for i in range(e+1)]; Gs = {}; AA = [list(r) for r in U]
for s in reversed(range(n2)):
    t = X2[s]; zs = rho[s]/prod(*[[t-m] for m in marks])[0]; later = list(range(s+1, n2))
    w_ = lcv([dot([H[i][s]*(1/d)**i for i in range(e+1)], [JL[i][qq] for i in range(e+1)]) for qq in range(NG)]+[d*Ab[l][s] for l in later], Fm+[Gs[l] for l in later])
    pos = len(AA); u = lcv([R(1), 1/zs], [Y(t), w_]); assert all(qq.is0() for qq in u[pos:]); AA.append(u[:pos]); Gs[s] = lcv([zs, -zs]+[-zs*ev(l, t) for l in lag], [unit(pos), dY(t)]+Fm)
bb = lcv([R(1)]+[ev(J(l), R(1)) for l in lag]+zb, [Y(R(1))]+Fm+[Gs[s] for s in range(n2)]); assert len(bb) == len(AA) == n
print('%s tableau: %d stages (%d + %d), strictly lower triangular; largest radius %s; max|a| %s, max|b| %s' % (stamp(), n, n1, n2, small(biggest([t.rad() for r in AA+[bb] for t in r])), small(biggest([t for r in AA for t in r])), small(biggest(bb))), flush=True)
cc = [sum(r, R(0)) for r in AA]
lowc = [(j+1)*dot(bb, [t**j for t in cc])-1 for j in range(P_)]
if not all(t.has0() for t in lowc): raise ArithmeticError('(j+1) b c^j - 1 excludes 0 for some j < p')
print('   (j+1) b c^j - 1, j = 0..%d: every ball contains 0 (tested; largest %s)' % (P_-1, small(biggest(lowc))))
eP = (P_+1)*dot(bb, [t**P_ for t in cc])-1; print('   %d b c^%d - 1 = %s: %s' % (P_+1, P_, eP.str(12), 'nonzero' if not eP.has0() else 'NOT certified nonzero'), flush=True)
fn = os.path.join(OUT, 'tableau.txt')
with open(fn, 'w') as out:
    out.write('# explicit Runge-Kutta method, %d stages, order %d; midpoints of the certified enclosure (largest radius %s), 150 digits\n' % (n, P_, small(biggest([t.rad() for r in AA+[bb] for t in r]))))
    for i, r in enumerate(AA): out.writelines('a %d %d %s\n' % (i+1, j+1, t.mid().str(150, radius=False)) for j, t in enumerate(r))
    out.writelines('b %d %s\n' % (i+1, t.mid().str(150, radius=False)) for i, t in enumerate(bb))
print('   written', fn)
if os.environ.get('CERT_COMPARE'):
    from opening import compare; print('   largest distance to %s relative to max(1,|a|): %s' % (os.environ['CERT_COMPARE'], small(compare(AA, bb, os.environ['CERT_COMPARE']))))
print('   [N] all rooted trees by spans (midpoints):', flush=True); trees(AA, bb, P_, -300); print(stamp())
