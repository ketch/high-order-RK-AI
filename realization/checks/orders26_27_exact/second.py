"""Orders 26 and 27, second part (e = 12) and join. 155 equations in 155 unknowns (the authors have 12): the stage conditions themselves. No kernel, no triple of stages, no space T_k enters the equations. Adapted from ../orders24_25_exact/second.py.
Unknowns: nodes of the 19 new stages 16' to 34'; all moments of their functionals that are not fixed by the normalization; d, a, chain nodes. Fixed: x1, the nodes of 16', 19', 22', 23', 28', one more (order 26: node of 31', order 27: x3), d (instead of the authors' rho), and eight moments of 17' to 25' (the authors' free constants in other coordinates).
Equations: f(J .) and f((s-y) .) are combinations of the functionals of the earlier rows (132, of which four are left out, one each at 17', 20', 24', 29'; they follow, see CHECK.md); psi_0, psi_1 J, ..., psi_6 J are available one after the other (6+6+5+4+3+2+1).
usage: second.py 26|27 CHAIN.json OPENING.json PRED.pkl DATA.json AUTHORS_TABLEAU.txt STORED.txt BITS OUT.txt [controls]"""
import sys, json, pickle, os, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'orders20_23_exact'))
from ballc import *
from opening import pick, root_k, compare
Fr = Fraction; P_ = int(sys.argv[1]); setprec(int(sys.argv[8])); dat = json.load(open(sys.argv[2])); K = root_k(); au = json.load(open(sys.argv[5])); n0 = P_-14; I_ = 7; NG = n0+1-I_; ORD = [8, 9, 9, 9]+[10]*4+[11]*5+[12]*6; DROP = {1, 4, 8, 13}; NST = 19
def loadx(t): m, r = R(t[0]), R(t[1]); return blow(m, r*R('1.0001')+R('1e-1240')*abs(m))
PA, PB, (ratios,) = [[[loadx(t) for t in r] for r in M] for M in pickle.load(open(sys.argv[4], 'rb'))]; assert len(PB) == n0 and len(PA) == (35 if P_ == 26 else 42) and len(ratios) == NG-2
O = json.load(open(sys.argv[3])); q_ = lambda l: ev([R(Fr(x)) for x in l], K) if l else R(0); rt = q_(O['disc'][0]).sqrt(); cv = lambda t: q_(t[0])+rt*q_(t[1])
oA, oc, oz = [[cv(t) for t in r][:i] for i, r in enumerate(O['A'])], [cv(t) for t in O['c']], [cv(t) for t in O['z']]; orow = [(o, [cv(t) for t in f], [cv(t) for t in r]) for o, f, r in O['rows']]; assert [o for o, f, r in orow[-6:]] == [7, 7, 8, 8, 8, 9] and orow[0][0] == 99
BASE = {7: [orow[0]]+orow[-6:-1], 8: [orow[0]]+orow[-4:-1], 9: [orow[0], orow[-1]], 10: [orow[0]], 11: [orow[0]], 12: [orow[0]]}       # independent rows that span those of order >= j (dimensions: exact_opening.py)
ids, drop = [], {}
class Span: n = 0
def weights(fs, j, targets):
    """weights of the targets in the functionals fs on P_j from a set of monomials that is chosen once and then kept; the other monomials give the residuals"""
    m = len(fs); M = [[f[i] if i < len(f) else R(0) for f in fs] for i in range(j+1)]
    if Span.n == len(ids): ids.append(sorted(pick(M, m)))
    I = ids[Span.n]; Span.n += 1; W = solve([M[i] for i in I], [[t[i] for t in targets] for i in I]); rest = [i for i in range(j+1) if i not in I]; return [[q[l] for q in W] for l in range(len(targets))], [[dot([q[l] for q in W], M[i])-t[i] for i in rest] for l, t in enumerate(targets)], rest
def psis(d, a, xs):
    """functionals on s-monomials: psi_I(p) = int_0^1 prod(1-t-mark) p(t/d) dt, psi_(i-1) = psi_i((s-x_i) .)"""
    N = 14+I_+2; w = prod(*[[1-m, R(-1)] for m in [R(0), a]+[a*t for t in ratios]]); f = [sum((c*Fr(1, i+j+1) for j, c in enumerate(w)), R(0))*(1/d)**i for i in range(N)]; out = [f]
    for x in reversed(xs): f = [f[i+1]-x*f[i] for i in range(len(f)-1)]; out.insert(0, f)
    return out
NM = ['d', 'a']+['x%d' % (i+1) for i in range(I_)]
for k, o in enumerate(ORD): NM += ["y%d" % (k+16)]+['f%d[%d]' % (k+16, i) for i in range(o+1) if i not in au['ix'][k]]
def refs(k): r = list(map(R, dat['stages'][k][2])); m = max_abs(r); return [t/m for t in r]
def max_abs(r):
    m = abs(r[0])
    for t in r:
        if abs(t) > m: m = abs(t)
    return m
REF = [refs(k) for k in range(NST)]
def unpack(v):
    v = list(v); d, a = v[:2]; xs = v[2:2+I_]; v = v[2+I_:]; st = []
    for k, o in enumerate(ORD):
        y = v.pop(0); f = [REF[k][i] if i in au['ix'][k] else v.pop(0) for i in range(o+1)]; st.append((y, f))
    assert not v; return d, a, xs, st
def system(v):
    Span.n = 0; d, a, xs, st = unpack(v); eq = []
    for k, o in enumerate(ORD):
        y, f = st[k]; fs = [r[1] for r in BASE[o-1]]+[st[l][1] for l in range(k) if ORD[l] >= o-1]; W, (r1, r2), rest = weights(fs, o-1, [[f[i+1]/(i+1) for i in range(o)], [f[i+1]-y*f[i] for i in range(o)]])
        if k in DROP:
            if k not in drop: g = [abs(mid(t)) for t in lowest(st, k)[1:]]; drop[k] = max((i for i in rest if i), key=lambda i: float(g[i-1].str(15, radius=False)))
            r2 = [t for i, t in zip(rest, r2) if i != drop[k]]
        eq += r1+r2
    ps = psis(d, a, xs); fs = [BASE[12][0][1]]+[st[l][1] for l in range(13, 19)]; J_ = lambda f: [f[i+1]/(i+1) for i in range(13)]; W, rr, _ = weights(fs, 12, [ps[0], J_(ps[1])]); eq += rr[0]+rr[1]
    for i in range(2, 7): W, rr, _ = weights(fs+ps[1:i], 12, [J_(ps[i])]); eq += rr[0]
    return eq
def lowest(st, k):
    """J f, f = generator of U(o-2) before the stage k; its coefficients on 1, s, ..., s^(o-1)"""
    o = ORD[k]; fs = [r[1] for r in BASE[o-2]]+[st[l][1] for l in range(k) if ORD[l] >= o-2]; assert len(fs) == o-2; M = [[f[i] for i in range(o-1)] for f in fs]; T = list(zip(*M)); I = pick([list(t) for t in T], len(fs)); fr = [i for i in range(o-1) if i not in I]; assert len(fr) == 1; w = solve1([[r[i] for i in I] for r in M], [-r[fr[0]] for r in M]); p = [R(0)]*(o-1); p[fr[0]] = R(1); [p.__setitem__(i, t) for i, t in zip(I, w)]; return J(p)
v = [R(dat['d']), R(dat['marks'][0])]+list(map(R, dat['x']))
for k, o in enumerate(ORD): v += [R(dat['stages'][k][1])]+[REF[k][i] for i in range(o+1) if i not in au['ix'][k]]
v = [mid(t) for t in v]; aV = dict(zip('d a x2 x3 x4 x5 x6 x7'.split(), au['V'])); full = {}
for k, o in enumerate(ORD): full['y%d' % (k+16)] = au['nodes'][k]; full.update({'f%d[%d]' % (k+16, i): t for i, t in enumerate(au['functionals'][k])})
fixed = {'x1': R(dat['x'][0]), 'y16': R(dat['stages'][0][1]), 'y19': R(dat['stages'][3][1]), 'y22': R(dat['stages'][6][1]), 'y23': R(dat['stages'][7][1]), 'y28': R(dat['stages'][12][1])}
if P_ == 26: fixed['y31'] = R(dat['stages'][15][1])
else: fixed['x3'] = R(dat['x'][2])
# the authors' fixed number rho is not one of my unknowns: d is fixed instead, at the midpoint of their enclosure
fixed['d'] = mid(loadx(aV['d']))
# eight more: moments of the stages 17' to 25' (these stages do not depend on the predictor), chosen by a pivoted QR so that the Jacobian of the rest is regular; values: midpoints of the authors' balls
f0 = system(v); _, Jf = jac(system, v); import numpy as np; from scipy.linalg import qr
fl = lambda x: float(x.mid().str(17, radius=False)); JJ = np.array([[fl(t) for t in r] for r in Jf]); JJ /= np.abs(JJ).max(axis=1)[:, None]; cand = [i for i, n in enumerate(NM) if n not in fixed and n[:3] in ('f17', 'f18', 'f20', 'f21', 'f22', 'f24', 'f25')]; must = [i for i, n in enumerate(NM) if n not in fixed and i not in cand]
Q, _ = np.linalg.qr(JJ[:, must]); rem = JJ[:, cand]-Q@(Q.T@JJ[:, cand]); piv = qr(rem, pivoting=True, mode='r')[1][:len(f0)-len(must)]; keep = {cand[i] for i in piv}; extra = [i for i in cand if i not in keep]
for i in extra: fixed[NM[i]] = mid(loadx(full[NM[i]]))
act = [i for i, n in enumerate(NM) if n not in fixed]; print('   order %d: %d equations, %d unknowns, %d fixed (%s); start: max|F| %s' % (P_, len(f0), len(act), len(fixed), ' '.join(fixed), small(biggest(f0))), flush=True); assert len(extra) == 8 and len(act) == len(f0) == 155
def expand(w): z = [fixed.get(n) for n in NM]; [z.__setitem__(i, t) for i, t in zip(act, w)]; return z
F = lambda w: system(expand(w)); nid = len(ids); w = newton(F, [v[i] for i in act], 4); BOX = ('1e-120', '1e-170')
if sys.argv[10:] == ['controls']:
    eps = R('1e-40')
    def attempt(name, f):
        try: f(); print('   CONTROL', name, ': PASSED')
        except ArithmeticError as e: print('   CONTROL', name, ': rejected,', e)
    attempt('unchanged', lambda: krawczyk(F, w, BOX[0]))
    for i in (0, 5, 60, 154): attempt('center, unknown %s + 1e-40' % NM[act[i]], lambda: krawczyk(F, w[:i]+[w[i]+eps]+w[i+1:], BOX[0]))
    for i in (0, 30, 60, 90, 120, 127, 128, 134, 140, 145, 149, 152, 154): attempt('1e-40 added to equation %d' % (i+1), lambda: krawczyk(lambda q: [t+eps if k == i else t for k, t in enumerate(F(q))], w, BOX[0]))
    for i in range(len(ratios)): old = ratios[i]; ratios[i] = old+eps; attempt('mark %d + 1e-40' % (i+3), lambda: krawczyk(F, w, BOX[0])); ratios[i] = blow(old, '1e-75'); attempt('mark %d known only to 1e-75' % (i+3), lambda: krawczyk(F, w, BOX[0])); ratios[i] = old
    sys.exit()
for r in BOX: V = krawczyk(F, w, r)
assert len(ids) == nid; Z = expand(V); d, a, xs, st = unpack(Z); Span.n = 0
for k in DROP: t = lowest(st, k); chk(t[drop[k]]); print("   equation left out at stage %d': multiplication, monomial s^%d; coefficient of J f there: %s (nonzero)" % (k+16, drop[k], t[drop[k]].str(6)))
inb = [(loadx(full[n]), Z[i]) for i, n in enumerate(NM) if n in full]+[(loadx(aV[n]), Z[i]) for i, n in enumerate(NM) if n in aV]; print("   my enclosures against the authors' (nodes, moments, d, a, x): %d of %d inside, %d disjoint, largest distance of the midpoints %s" % (sum(t.inside(s) for s, t in inb), len(inb), sum(not (s-t).has0() for s, t in inb), small(biggest([mid(s)-mid(t) for s, t in inb]))))
# the second part
A, c, z = [list(r) for r in oA], list(oc), list(oz); rows = {j: list(b) for j, b in BASE.items()}; worst = R(0)
def combo(use, j, tg):
    global worst
    M = [[r[1][i] for r in use] for i in range(j+1)]; I = pick(M, len(use)); w = solve1([M[i] for i in I], [tg[i] for i in I]); res = [dot(w, M[i])-tg[i] for i in range(j+1)]; assert all(t.has0() for t in res); worst = biggest([worst]+res); return [sum((q*r[2][i] for q, r in zip(w, use) if i < len(r[2])), R(0)) for i in range(len(c))]
def add(o, y, f, use, prev=None):
    g = combo(use, o-1, [f[i+1]/(i+1) for i in range(o)]); p = prev or combo(use, o-1, [f[i+1]-y*f[i] for i in range(o)]); n = len(c); m = [p[i]/(y-c[i]) for i in range(n)]; A.append([g[i]+sum((m[l]*A[l][i] for l in range(i+1, n)), R(0)) for i in range(n)]); z.append(f[0]+dot(m, z)); c.append(y); return (o, f, [-t for t in m]+[R(1)])
for k, o in enumerate(ORD):
    new = add(o, *st[k], rows[o-1])
    for j in rows:
        if j <= o: rows[j].append(new)
T = rows[12]; assert len(T) == 7; ps = psis(d, a, xs); rho = combo(T, 12, ps[0])
for i in range(1, I_+1): new = add(13, xs[i-1], ps[i][:14], T[:13], rho); T.append(new); rho = new[2]
H = [combo(T[:13], 12, [R(int(i == k)) for i in range(13)]) for k in range(13)]; n2 = len(c); eqn = [(i+1, j+1) for i in range(n2) for j in range(i) if (c[i]-c[j]).has0()]
print('   second part: %d stages, thirteen independent rows of order >= 12 on P_12; every overdetermined system consistent (all balls contain 0, <= %s); equal nodes %s, smallest other distance (physical) %s' % (n2, small(worst), eqn, small(least([(c[i]-c[j])*d for i in range(n2) for j in range(i) if (i+1, j+1) not in eqn]))))
g = random.Random(11); w1 = w2 = w3 = R(0)
for _ in range(200):
    l = g.randint(0, 13); u, co, dg = [mid(t) for t in z], R(1), 0
    for _ in range(l):
        dg += 1
        if g.random() < .5: u = [dot(A[i], u[:i]).mid() if i else R(0) for i in range(n2)]; co = co/dg
        else: u = [(p*q).mid() for p, q in zip(c, u)]
    for i in range(I_+1):
        t = dot([p*q**i for p, q in zip(rho, c)], u)-co*ps[I_][l+i]
        if l <= 12 or i < I_: w1 = biggest([w1, t])
        else: w3 = biggest([w3, t])
    if l <= 12: w2 = biggest([w2]+[dot(r, u)-(co if k == l else 0) for k, r in enumerate(H)])
print('   [N] 200 random words: (H1), (H2) %s; coefficient rows %s; control, one letter more: %s' % (small(w1), small(w2), small(w3)))
# Theorem E, own version: every quantity is a vector of coefficients of k_1..k_n; polynomials are handled through Lagrange's basis at the marks
marks = [R(0), a]+[a*t for t in ratios]; ms = [0, 19 if P_ == 26 else 25]+list(range(len(PA)-NG+2, len(PA))); assert len(ms) == len(marks) == NG; n1 = len(PA); n = n1+n2; X2 = [1-d*t for t in c]
for t in rho: chk(t)
for t in X2:
    for m in marks: chk(t-m)
print('   (H3): smallest |rho| %s, smallest distance node - mark %s, smallest distance of two marks %s' % (small(least(rho)), small(least([t-m for t in X2 for m in marks])), small(least([marks[i]-marks[j] for i in range(NG) for j in range(i)]))))
def lcv(q, V_): V_ = [list(u)+[R(0)]*(n-len(u)) for u in V_]; return [dot(q, [u[j] for u in V_]) for j in range(n)]
unit = lambda i: [R(int(i == j)) for j in range(n)]; U = [[a*t for t in r] for r in PA]; lag = [comb((1/prod(*[[m-q] for q in marks if q is not m])[0], prod(*[lin(q) for q in marks if q is not m]))) for m in marks]; dlag = [[k*t for k, t in enumerate(l)][1:] for l in lag]
Y0 = lambda t: lcv([a*(t/a)**(k+1)/(k+1) for k in range(n0)], PB); dY0 = lambda t: lcv([(t/a)**k for k in range(n0)], PB); gap = [lcv([R(1), R(-1)], [U[s], Y0(m)]) for s, m in zip(ms, marks)]
Y = lambda t: lcv([R(1)]+[ev(l, t) for l in lag], [Y0(t)]+gap); dY = lambda t: lcv([R(1)]+[ev(l, t) for l in dlag], [dY0(t)]+gap); Fm = [lcv([R(1), R(-1)], [unit(s), dY(m)]) for s, m in zip(ms, marks)]
beta = lambda i, p: dot(p, [Fr(factorial(i)*factorial(k), factorial(i+k+1)) for k in range(len(p))]); JL = [[beta(i, J(l)) for l in lag] for i in range(13)]; Gs = {}; AA = [list(r) for r in U]
for s in reversed(range(n2)):
    t = X2[s]; zs = rho[s]/prod(*[[t-m] for m in marks])[0]; later = list(range(s+1, n2)); w_ = lcv([dot([H[i][s]*(1/d)**i for i in range(13)], [JL[i][q] for i in range(13)]) for q in range(NG)]+[d*A[l][s] for l in later], Fm+[Gs[l] for l in later]); pos = len(AA); u = lcv([R(1), 1/zs], [Y(t), w_]); assert all(q.is0() for q in u[pos:]); AA.append(u[:pos]); Gs[s] = lcv([zs, -zs]+[-zs*ev(l, t) for l in lag], [unit(pos), dY(t)]+Fm)
bb = lcv([R(1)]+[ev(J(l), R(1)) for l in lag]+z, [Y(R(1))]+Fm+[Gs[s] for s in range(n2)]); assert len(bb) == len(AA) == {26: 76, 27: 83}[P_]; auA = [[loadx(t) for t in r] for r in au['A']+[au['b']]]; pr = [(p, q) for r, s in zip(AA+[bb], auA) for p, q in zip(r, s)]
print("   tableau: %d stages, strictly lower triangular, largest radius %s; max|a|, |b|: %s, %s\n   against the authors' balls: %d of %d inside, %d disjoint; largest distance relative to max(1, |a|): from their text file %s, from the stored numerical method %s" % (n, small(biggest([t.rad() for r in AA+[bb] for t in r])), small(biggest([t for r in AA for t in r])), small(biggest(bb)), sum(p.inside(q) for p, q in pr), len(pr), sum(not (p-q).has0() for p, q in pr), small(compare(AA, bb, sys.argv[6])), small(compare(AA, bb, sys.argv[7]))))
cc = [sum(r, R(0)) for r in AA]; print('   (j+1) b c^j - 1, j = 0..%d: all contain 0: %s' % (P_-1, all(((j+1)*dot(bb, [t**j for t in cc])-1).has0() for j in range(P_)))); e = (P_+1)*dot(bb, [t**P_ for t in cc])-1; chk(e); print('   %d b c^%d - 1 = %s: nonzero' % (P_+1, P_, e.str(12)))
with open(sys.argv[9], 'w') as out:
    for i, r in enumerate(AA): out.writelines('a %d %d %s\n' % (i+1, j+1, t.mid().str(310, radius=False)) for j, t in enumerate(r))
    out.writelines('b %d %s\n' % (i+1, t.mid().str(310, radius=False)) for i, t in enumerate(bb))
print('   [N] all rooted trees by spans:', flush=True); trees(AA, bb, P_, -300)
