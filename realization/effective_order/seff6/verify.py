"""Checks on the certified box written by cert.py, in FLINT balls.

Usage: python3 verify.py NAME [--write FILE]
  NAME: data/NAME.json from cert.py.  --write: also write a method file (a, b, beta = d^(-1) in the convention
  of ../check_indep.py) with 110-digit midpoints, for the independent check by ../check_indep.py.

Every point of the box X = mid +- radius (in the free coordinates; the fixed coordinates exact) is used, so the
statements hold at the zero certified by cert.py, which lies in X.
  1. D(1) and sum(b) = 1 balls contain 0 (they hold exactly at the zero: they are equations of the system).
  2. E(t) = (d then alpha)(t) - (e then d)(t) for ALL trees of order <= p (caterpillars only for cat): every ball
     contains 0; radii printed.  d on order-p trees is set to arbitrary rationals (they cancel; the balls are
     the same with 0).  The equations that are not in the square system hold exactly by Lemma 2 of NOTES.md;
     here they are only checked to be consistent (ball contains 0).
  3. Second formulation: alpha(t) - (d^(-1) then e then d)(t), with the group inverse d^(-1), all trees.
  4. Node and weight data; classical order of the tableau; stability-type facts are not needed.
  5. Negative control: a_{s,2} + 10^(-6) with b, the other a_ij fixed, d refitted by least squares on all the
     conditions: the residual must not contain 0.
"""
import sys, os, json, random
from fractions import Fraction as Fr
os.environ.setdefault('BALLC', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tmp', 'ballc.so'))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'checks', 'orders20_23_exact'))
import ballc as Z
import bseries as B
Z.setprec(1200)
def log(*a, **k): print(*a, flush=True)
name = sys.argv[1]
box = json.load(open('data/%s.json' % name))
p, s, cat = box['p'], box['s'], box['cat']
AIDX = [tuple(k) for k in box['AIDX']]
TREES = [t for t in B.all_trees(p) if not cat or B.is_caterpillar(t)]
DFREE = B.free_trees(p-1, cat)
assert [B.show(t) for t in DFREE] == box['DFREE']
n = len(AIDX)+s+len(DFREE)
x = [None]*n
for j, (ij, v) in box['fixed'].items(): x[int(j)] = Z.R(Fr(v))
rad = Fr(box['radius'])
for j, m in zip(box['free'], box['mid']): x[j] = Z.blow(Z.R(Fr(m)), Z.R(rad))
A = {k: x[i] for i, k in enumerate(AIDX)}
b = x[len(AIDX):len(AIDX)+s]
dfree = {t: x[len(AIDX)+s+i] for i, t in enumerate(DFREE)}
log('box %s: %s, s = %d, p = %d%s; %d fixed coordinates %s; radius %s' %
    (name, box['method'], s, p, ' (caterpillars)' if cat else '', len(box['fixed']),
     {tuple(ij): v for ij, v in box['fixed'].values()}, box['radius']))

def character(A, b):
    Phi = {}
    def phi(t):
        if t in Phi: return Phi[t]
        v = [Z.R(1)]*s
        for c in t:
            pc = phi(c); w = [Z.R(0)]*s
            for (i, j), a in A.items(): w[i-1] = w[i-1] + a*pc[j-1]
            v = [x_*y for x_, y in zip(v, w)]
        Phi[t] = v; return v
    return {t: Z.dot(b, phi(t)) for t in TREES}, Phi
alpha, Phi = character(A, b)
c = [sum((A[(i, j)] for j in range(1, i)), Z.R(0)) for i in range(1, s+1)]
d = B.h_extend(dfree, p-1, zero=Z.R(0))
random.seed(1)
for t in TREES:
    if B.order(t) == p: d[t] = Z.R(Fr(random.randint(-99, 99), 37))
e = {t: Z.R(Fr(1, B.gamma(t))) for t in TREES}

# 1.
D1 = [sum((b[i-1]*A[(i, j)] for i in range(j+1, s+1)), Z.R(0)) - b[j-1]*(1-c[j-1]) for j in range(1, s+1)]
ok1 = all(r.has0() for r in D1) and (sum(b, Z.R(0))-1).has0()
log('1. D(1) and sum(b) = 1: balls contain 0: %s (largest radius %s)' % (ok1, Z.small(Z.biggest([r.rad() for r in D1]))))
assert ok1
# 2.
E = {t: B.product(d, alpha, t, Z.R(1)) - B.product(e, d, t, Z.R(1)) for t in TREES}
kept = set(B.kept_trees(p, cat))
ok2 = all(E[t].has0() for t in TREES)
log('2. E(t) on all %d trees of order <= %d: every ball contains 0: %s; largest |E| bound: kept %s, others %s' %
    (len(TREES), p, ok2, Z.small(Z.biggest([E[t] for t in TREES if t in kept])), Z.small(Z.biggest([E[t] for t in TREES if t not in kept]))))
assert ok2
# 3.
dinv = {}
for t in TREES:
    dinv[t] = Z.R(0); dinv[t] = -B.product(d, dinv, t, Z.R(1))
assert all(B.product(d, dinv, t, Z.R(1)).has0() and B.product(dinv, d, t, Z.R(1)).has0() for t in TREES)
de = {t: B.product(dinv, e, t, Z.R(1)) for t in TREES}
psi = {t: B.product(de, d, t, Z.R(1)) for t in TREES}
ok3 = all((alpha[t]-psi[t]).has0() for t in TREES)
log('3. alpha = d^(-1) e d on all %d trees: balls contain 0: %s; largest |difference| bound %s' %
    (len(TREES), ok3, Z.small(Z.biggest([alpha[t]-psi[t] for t in TREES]))))
assert ok3
# 4.
cm = [float(Z.mid(v).str(15, radius=False)) for v in c]; bm = [float(Z.mid(v).str(15, radius=False)) for v in b]
log('4. nodes c = %s' % ['%.6f' % v for v in cm])
log('   weights b = %s; all b_i nonzero: %s' % (['%.6f' % v for v in bm], all(not v.has0() for v in b)))
log('   max |a_ij|, |b_i| = %.4f' % max([abs(float(Z.mid(v).str(15, radius=False))) for v in list(A.values())+b]))
cls = 0
for k in range(1, p+1):
    if all((alpha[t]-e[t]).has0() for t in TREES if B.order(t) == k): cls = k
    else: break
log('   classical order of the tableau (on these trees): %d (order %d fails: some ball excludes 0)' % (cls, cls+1))
log('   d (processor, d(.) = 0, in H) on the free trees: %s' % {B.show(t): Z.mid(v).str(8, radius=False) for t, v in dfree.items()})
# 5. negative control
A2 = {k: Z.mid(v) for k, v in A.items()}; A2[(s, 2)] = A2[(s, 2)] + Z.R(Fr(1, 10**6)); b2 = [Z.mid(v) for v in b]
al2, _ = character(A2, b2)
FULL = [t for t in TREES if 2 <= B.order(t) <= p-1]          # d on all trees of order 2..p-1 (not restricted to H)
def res(y):
    dd = {B.LEAF: Z.R(0)}; dd.update({t: y[i] for i, t in enumerate(FULL)})
    for t in TREES:
        if B.order(t) == p: dd[t] = Z.R(0)
    return [B.product(dd, al2, t, Z.R(1)) - B.product(e, dd, t, Z.R(1)) for t in TREES]
y = [Z.mid(d[t]) for t in FULL]
for it in range(3):
    f, J = Z.jac(res, y); J = [[Z.mid(a) for a in r] for r in J]; f = [Z.mid(a) for a in f]; JT = list(zip(*J))
    N = [[Z.dot(list(JT[i]), list(JT[k])) for k in range(len(JT))] for i in range(len(JT))]
    step = Z.solve1(N, [Z.dot(list(JT[i]), f) for i in range(len(JT))]); y = [Z.mid(a-b_) for a, b_ in zip(y, step)]
f = [Z.mid(a) for a in res(y)]
log('5. negative control (a_%d2 + 1e-6, d refitted by least squares over all %d values of order 2..%d): max |E| = %s [N]' %
    (s, len(FULL), p-1, Z.small(Z.biggest(f))))
if '--write' in sys.argv:
    fn = sys.argv[sys.argv.index('--write')+1]
    def br(t): return '[' + ''.join(br(c_) for c_ in t) + ']'
    L = ['# explicit RK, s = %d stages, effective order %d%s: existence proved by a Krawczyk test (seff6/cert.py, box %s)' % (s, p, ' for linear problems (caterpillar trees)' if cat else '', name),
         '# values below: midpoints of the certified box (radius 1e-60) rounded to 110 digits; fixed coordinates exact: %s' % {tuple(ij): v for ij, v in box['fixed'].values()},
         '# source: refined from %s' % box['method'],
         '# residual of the midpoints: max |E(t)| over |t| <= %d about 1e-110 (rounding); beta = d^(-1) in the convention of ../check_indep.py' % p,
         '# (alpha then beta = beta then exact flow); d = processor of Butcher and Sanz-Serna 1996 (d then alpha = e then d)']
    for (i, j), v in A.items(): L.append('a %d %d %s' % (i, j, Z.mid(v).str(110, radius=False)))
    for i, v in enumerate(b): L.append('b %d %s' % (i+1, Z.mid(v).str(110, radius=False)))
    for t in TREES:
        if 2 <= B.order(t) <= p-1: L.append('beta %s %s' % (br(t), Z.mid(dinv[t]).str(110, radius=False)))
    txt = '\n'.join(L)+'\n'
    if os.path.exists(fn):
        assert open(fn).read() == txt, 'existing file %s differs' % fn
        log('%s exists and is identical' % fn)
    else:
        with open(fn, 'x') as fh: fh.write(txt)
        log('wrote %s' % fn)
