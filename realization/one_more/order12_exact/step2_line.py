"""Step 2 on the branch v8 = 1/2, exactly over K24 (exact_half.py): fix x11, h6, c2 rational; interpolate t_19 and
S1 - y S0 as rational functions of (sigma1, sigma2) = (r2 + r3, r2 r3) from evaluations at rational (r2, r3);
t_19 = (linear)/(linear), S1 - y S0 = (total degree <= 3)/(total degree <= 3).  Then sigma1 is linear in sigma2 on
t_19 = 0, and the S-numerator gives a polynomial in sigma2.
python3 step2_line.py X11 H6 C2 (fit along the line t19 = 0)"""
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
al = -Nt[0]/Nt[1]; be = -Nt[2]/Nt[1]          # on t19 = 0: sigma1 = al + be sigma2
print('sigma1 = al + be sigma2 on t19 = 0', time.time()-T0, flush=True)
# along the line: r2 rational, r3 = (al - r2)/(1 - be r2), sigma2 = r2 r3; fit S = N(sigma2)/D(sigma2), degrees <= 2
# (degrees <= 3 gave a 2-dimensional nullspace, so the reduced degrees are <= 2)
line = []
for r2 in [Fr(n, m) for m in (7, 9, 11, 13) for n in range(1, 2*m) if n % m]:
    if len(line) >= 12: break
    try:
        r3 = (al-r2)/(1-be*r2)
        R = H.right_half(T2.const(r2), r3, H6, X); S = H.join(L, R)
        t, s0, s1 = H.nonlinear(L, R, H.Q(0), S)
        assert t == 0, 't19 not zero on the line'
        line.append((r2*r3, s1-(1-X[5])*s0))
    except ZeroDivisionError: continue
print(len(line), 'points on the line', time.time()-T0, flush=True)
DEG = 2
rows = [[-(s2**k) for k in range(DEG+1)]+[v*s2**k for k in range(DEG+1)] for s2, v in line]
ns = nullspace(rows, 2*DEG+2)
print('nullspace dimension', len(ns), flush=True)
vec = ns[0]; N = vec[:DEG+1]; D = vec[DEG+1:]
while len(N) > 1 and N[-1] == 0: N = N[:-1]
print('S numerator on the line: degree', len(N)-1, 'in sigma2', time.time()-T0, flush=True)
def ser(x): return (str(x.u0.v), str(x.u1.v))
pickle.dump(dict(al=ser(al), be=ser(be), N=[ser(x) for x in N], D=[ser(x) for x in D], x11=X11s, h6=H6s, c2=C2s),
            open('line_%s_%s.pkl' % (X11s.replace('/', 'o'), H6s.replace('/', 'o')), 'wb'))

# discriminant of N and a numerical look at the real embedding (v6 = 0.1103..)
disc = N[1]*N[1]-4*N[2]*N[0]
import mpmath as mp
mp.mp.dps = 40
rts = mp.polyroots([mp.mpf(int(c.p))/int(c.q) for c in NF.m.coeffs()][::-1], maxsteps=400, extraprec=400)
for th0 in [r for r in rts if abs(mp.im(r)) < 1e-25]:
    def nfval(x): return sum(mp.mpf(int(c.p))/int(c.q)*th0**i for i, c in enumerate(x.v.coeffs()))
    dl = nfval(T2.delta)
    for sg in ((1, -1) if dl > 0 else ()):
        w0 = sg*mp.sqrt(dl)
        val = lambda x: nfval(x.u0)+nfval(x.u1)*w0
        dv = val(disc)
        out = 'v6 = %s a = %s v9 = %s v10 = %s d = %s: disc(sigma2) = %s' % (mp.nstr(th0, 8), mp.nstr(val(A_), 8), mp.nstr(val(V9), 8), mp.nstr(val(V10), 8), mp.nstr(val(D_), 8), mp.nstr(dv, 5))
        if dv > 0:
            for sg2 in (1, -1):
                s2v = (-val(N[1])+sg2*mp.sqrt(dv))/(2*val(N[2])); s1v = val(al)+val(be)*s2v
                dr = s1v**2-4*s2v
                out += ' | sigma2 %s: disc(r) %s' % (mp.nstr(s2v, 6), mp.nstr(dr, 4))
                if dr > 0: out += ' r2, r3 = %s, %s' % (mp.nstr((s1v+mp.sqrt(dr))/2, 6), mp.nstr((s1v-mp.sqrt(dr))/2, 6))
        print(out, flush=True)
pickle.dump(dict(disc=ser(disc)), open('disc_%s_%s.pkl' % (X11s.replace('/', 'o'), H6s.replace('/', 'o')), 'wb'))
from square_test import square_test
print('square test of disc(sigma2) in K24: factor degrees', square_test(NF.m, T2.delta.v, disc.u0.v, disc.u1.v), time.time()-T0, flush=True)
print('disc in K12 (no w-part):', disc.u1 == 0, flush=True)
from square_test import square_test_K12
if disc.u1 == 0:
    print('  K12 square test of disc:', square_test_K12(NF.m, disc.u0.v)[0], flush=True)
    print('  K12 square test of disc*delta:', square_test_K12(NF.m, (disc.u0*T2.delta).v)[0], flush=True)
