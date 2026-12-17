"""Step 2 on the branch v8 = 1/2, exactly over K24 (exact_half.py): fix x11, h6, c2 rational; interpolate t_19 and
S1 - y S0 as rational functions of (sigma1, sigma2) = (r2 + r3, r2 r3) from evaluations at rational (r2, r3);
t_19 = (linear)/(linear), S1 - y S0 = (total degree <= 3)/(total degree <= 3).  Then sigma1 is linear in sigma2 on
t_19 = 0, and the S-numerator gives a polynomial in sigma2.
python3 step2_exact.py X11 H6 C2"""
import sys, time, pickle, itertools
from fractions import Fraction as Fr
T0 = time.time()
sys.argv = [sys.argv[0], sys.argv[1]]+sys.argv[2:]
X11s, H6s, C2s = sys.argv[1], sys.argv[2], sys.argv[3]
argv_saved = list(sys.argv); sys.argv = [sys.argv[0], X11s]
exec(open('exact_half.py').read())
sys.argv = argv_saved
H6 = T2.const(Fr(H6s)); C2 = T2.const(Fr(C2s))
L = H.left_half(C2, X, X11)
print('left half built', time.time()-T0, flush=True)
def evalpt(r2, r3):
    R = H.right_half(T2.const(r2), T2.const(r3), H6, X); S = H.join(L, R)
    t, s0, s1 = H.nonlinear(L, R, H.Q(0), S)
    return t, s1-(1-X[5])*s0
pts = []
cands = [Fr(n, m) for m in (3, 5, 7, 11, 13) for n in range(1, 2*m) if Fr(n, m) not in (Fr(1), Fr(1, 2))]
import random
combos = list(itertools.combinations(cands, 2)); random.Random(12).shuffle(combos)   # points in general position in (sigma1, sigma2)
for r2, r3 in combos:
    if len(pts) >= 30: break
    if len({(r2+r3, r2*r3)} | {(p[0]+p[1], p[0]*p[1]) for p in pts}) == len(pts): continue
    try: tv, sv = evalpt(r2, r3)
    except ZeroDivisionError: continue
    pts.append((r2, r3, tv, sv))
print(len(pts), 'evaluations', time.time()-T0, flush=True)
def nullspace(rows, n):
    """exact nullspace of a matrix (list of rows, n columns) over the field: list of basis vectors"""
    A = [list(r) for r in rows]; piv = []; r = 0
    for c in range(n):
        k = next((i for i in range(r, len(A)) if not A[i][c] == 0), None)
        if k is None: continue
        A[r], A[k] = A[k], A[r]; p = A[r][c]; A[r] = [x/p for x in A[r]]
        for i in range(len(A)):
            if i != r and not A[i][c] == 0:
                f = A[i][c]; A[i] = [x-f*y for x, y in zip(A[i], A[r])]
        piv.append(c); r += 1
        if r == len(A): break
    free = [c for c in range(n) if c not in piv]; basis = []
    for fc in free:
        v = [T2.const(0)]*n; v[fc] = T2.const(1)
        for i, pc in enumerate(piv): v[pc] = -A[i][fc]
        basis.append(v)
    return basis
def fit(vals, monos, nfit):
    """N, D on monos with v*D - N = 0 at all points; returns N, D, nullspace dimension, and the check"""
    nm = len(monos); rows = []
    for (r2, r3, v) in vals:
        s1, s2 = r2+r3, r2*r3
        mv = [T2.const(s1**i*s2**j) for i, j in monos]
        rows.append([-x for x in mv]+[v*x for x in mv])
    ns = nullspace(rows, 2*nm)
    if not ns: return None, None, 0, False
    vec = ns[0]
    return vec[:nm], vec[nm:], len(ns), True
m1 = [(0, 0), (1, 0), (0, 1)]
Nt, Dt, nst, okt = fit([(p[0], p[1], p[2]) for p in pts], m1, 5)
print('t19 values zero at all points?', all(p[2] == 0 for p in pts)); print('t19 linear-fractional in (s1, s2):', okt, 'nullspace dimension', nst, time.time()-T0, flush=True)
m3 = [(i, j) for i in range(4) for j in range(4) if i+j <= 3]
NS, DS, nss, oks = fit([(p[0], p[1], p[3]) for p in pts], m3, 2*len(m3)-1)
print('S1 - y S0 = (deg <= 3)/(deg <= 3) in (s1, s2):', oks, 'nullspace dimension', nss, time.time()-T0, flush=True)
pickle.dump(dict(Nt=[(str(x.u0.v), str(x.u1.v)) for x in Nt], NS=[(str(x.u0.v), str(x.u1.v)) for x in NS], m3=m3,
                 x11=X11s, h6=H6s, c2=C2s), open('step2_%s_%s.pkl' % (X11s.replace('/', 'o'), H6s.replace('/', 'o')), 'wb'))
# on t19 = 0: Nt0 + Nt1 s1 + Nt2 s2 = 0 -> s1 = -(Nt0 + Nt2 s2)/Nt1; substitute into NS: polynomial in s2 (deg <= 3)
al = -Nt[0]/Nt[1]; be = -Nt[2]/Nt[1]
poly = [T2.const(0)]*4
def padd_(p, q_): return [x+y for x, y in zip(p, q_)]
def pm(p, q_):
    r = [T2.const(0)]*(len(p)+len(q_)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q_): r[i+j] = r[i+j]+x*y
    return r
for c, (i, j) in zip(NS, m3):
    term = [c]
    for _ in range(i): term = pm(term, [al, be])
    term = pm(term, [T2.const(0)]*j+[T2.const(1)])
    term = term+[T2.const(0)]*(4-len(term))
    poly = padd_(poly, term[:4])
while len(poly) > 1 and poly[-1] == 0: poly = poly[:-1]
print('polynomial in sigma2 on t19 = 0: degree', len(poly)-1, time.time()-T0, flush=True)
pickle.dump(dict(al=(str(al.u0.v), str(al.u1.v)), be=(str(be.u0.v), str(be.u1.v)), poly=[(str(x.u0.v), str(x.u1.v)) for x in poly]),
            open('sigma_%s_%s.pkl' % (X11s.replace('/', 'o'), H6s.replace('/', 'o')), 'wb'))
