"""Numerical tests of the lemmas in NOTES.md on real data (float64, SVD ranks).   Run: python3 verify_lemmas.py  (about 6 min; run it on the workstation)
1. Equality cases (5,6), (6,7), (7,9): points read from realization/checks/points (found by the checker); dims of E, F, V, T; leads (a)-(c) at (6,7).
2. Strict growth and dim F_5 >= 5 on stored methods of orders 10 and 11; same for the dual spaces F' when D(1) holds.
2b, 3. Opening classification (NOTES Sec. 4) on stored methods and on 6-stage blocks found from random perturbations.
"""
import numpy as np, glob, os, re
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..', '..')

def rank(M, tol=1e-7):
    M = np.atleast_2d(M); n = np.linalg.norm(M, axis=1); M = M[n > 1e-9]
    if len(M) == 0: return 0
    sv = np.linalg.svd(M/np.linalg.norm(M, axis=1)[:, None], compute_uv=False)
    r = int((sv > tol*sv[0]).sum())
    if r < len(sv) and sv[r] > 0: assert sv[r-1]/sv[r] > 30, ('unclear rank', sv)
    return r
def null(M, tol=1e-7):
    u, s, vt = np.linalg.svd(M); r = int((s > tol*s[0]).sum()); return vt[r:]
def words(A, C, v, kmax):
    """Levels of (vector, coefficient vector of the exact polynomial) for words of length <= kmax applied to v."""
    n = kmax+1; lev = [[(v, np.eye(1, n)[0])]]
    for k in range(kmax):
        new = []
        for x, p in lev[-1]:
            new.append((A@x, np.r_[0, p[:-1]/np.arange(1, n)])); new.append((C@x, np.r_[0, p[:-1]]))
        lev.append(new)
    return lev
def EF(A, C, v, kmax):
    lev = words(A, C, v, kmax); E, F = [], []; X = np.zeros((0, len(v)))
    cp = np.array([np.diag(C)**j*v for j in range(kmax+1)])
    Fr = np.zeros((0, len(v)))
    for k in range(kmax+1):
        X = np.vstack([X]+[x for x, p in lev[k]]); Fr = np.vstack([Fr]+[x-p@cp for x, p in lev[k]])
        E.append(rank(X)); F.append(rank(Fr) if np.abs(Fr).max() > 1e-9 else 0)
    return E, F, X, Fr
def residuals(A, b, p):
    C = np.diag(A.sum(1)); out = []
    for L in words(A, C, np.ones(len(b)), p-1):
        out += [b@x - (q/np.arange(1, p+1)).sum() for x, q in L]
    return np.array(out)
def unpack(x, s):
    A = np.zeros((s, s)); A[np.tril_indices(s, -1)] = x[:s*(s-1)//2]; return A, x[s*(s-1)//2:]
def dual(A, b):
    s = len(b); R = np.eye(s)[::-1]; return R@A.T@R, np.eye(s)-R@np.diag(A.sum(1))@R, R@b

def load(path):
    L = [l.split() for l in open(path) if l.strip() and l[0] != '#']
    if L[0][0] in 'ab':
        s = max(int(t[1]) for t in L if t[0] == 'b'); A = np.zeros((s, s)); b = np.zeros(s)
        for t in L:
            if t[0] == 'a': A[int(t[1])-1, int(t[2])-1] = float(t[3])
            else: b[int(t[1])-1] = float(t[2])
        return A, b
    v = np.array([float(t[0]) for t in L]); s = int((np.sqrt(8*len(v)+1)-1)/2); assert s*(s+1)//2 == len(v); return unpack(v, s)

from numpy.polynomial import polynomial as P
print('1. equality cases')
for p, s, q in ((5, 6, 2), (6, 7, 3), (7, 9, 3)):
    pts = sorted(glob.glob(f'{HERE}/../checks/points/cat{p}_{s}_*.txt')); assert pts
    for A, b in map(load, pts):
        assert len(b) == s and np.abs(residuals(A, b, p)).max() < 1e-9
        c = A.sum(1); C = np.diag(c); E, F, X, Fr = EF(A, C, np.ones(s), p-1); d1 = np.abs(b@A-b*(1-c)).max()
        Ed, Fd, _, _ = EF(*dual(A, b), p-1) if d1 < 1e-9 else (None, None, 0, 0)
        print(f'({p},{s}) D(1) residual {d1:.1e} c_s={c[-1]:.6f} dim E={E} dim F={F} dual E={Ed} dual F={Fd}')
        if (p, s) == (6, 7):
            assert E[3] == 6 and F[3] == 2 and d1 < 1e-9 and Ed[3] == 6 and Fd[3] == 2
            # lead (b): e_7 in E_3 with P = tQ, Q the interior Lobatto polynomial on 4 points (5t^2-5t+1)
            lev = words(A, C, np.ones(s), 3); M = np.array([x for L in lev for x, _ in L]).T; W = np.array([w for L in lev for _, w in L])
            z, res, *_ = np.linalg.lstsq(M, np.eye(s)[:, -1], rcond=1e-9); assert np.abs(M@z-np.eye(s)[:, -1]).max() < 1e-7
            Pol = z@W; print('   P/P3 =', Pol/Pol[3], ' P(1)/b_7 =', Pol.sum()/b[-1]); assert np.allclose(Pol/Pol[3], [0, .2, -1, 1], atol=1e-6)
            # lead (c): R = JP-(t-1)P/4 is represented by the zero vector in S_4
            R = P.polysub(P.polyint(Pol), P.polymul([-1, 1], Pol)/4); Rv = P.polyval(c, R); assert len(P.polytrim(R, 1e-9)) <= 4
            lev = words(A, C, np.ones(s), 4); Fr4 = np.array([x-P.polyval(c, w) for L in lev for x, w in L]); assert rank(np.vstack([Fr4, Rv]), 1e-6) == rank(Fr4, 1e-6)

print('2. stored methods of order >= 10')
files = sorted(glob.glob(ROOT+'/search/solutions/s15_p10*'))[::12]+[ROOT+'/search/solutions/'+n for n in ('s17_p11_zhang_rkresearch.txt', 's18_p11_exact_lob18_k156A.txt', 's18_p11_nsgeo_lob18_k156.txt')]  # s18_p11_exact_lob18_k156A.txt, s18_p11_nsgeo_lob18_k156.txt removed 2026-12-12; see realization/cleanup/METHODS.md
assert len(files) >= 5
for f in files:
    A, b = load(f); p = int(re.search(r'_p(\d+)_', f).group(1)); c = A.sum(1); s = len(b)
    rs = np.abs(residuals(A, b, p)).max(); E, F, *_ = EF(A, np.diag(c), np.ones(s), 5); d1 = np.abs(b@A-b*(1-c)).max()
    Fd = EF(*dual(A, b), 5)[1] if d1 < 1e-9 else None
    print(f'{os.path.basename(f):42s} res {rs:.0e} D(1) {d1:.0e} dim F_0..5 = {F}  dual = {Fd}')
    assert all(F[k] >= k-1 for k in range(1, 6)) and F[5] >= 5 and (Fd is None or Fd[5] >= 5)

def gens(A):
    c = A.sum(1); return np.array([x-np.polynomial.polynomial.polyval(c, w) for L in words(A, np.diag(c), np.ones(6), 4) for x, w in L])
def classify(A, C, v):
    """Type of the first six stages of a datum (A,C,v) with dim F_4 = 3 (NOTES Sec. 4)."""
    A, C, v = A[:6, :6], C[:6, :6], v[:6]; c = np.diag(C)
    F4 = np.array([x-np.polynomial.polynomial.polyval(c, w)*v for L in words(A, C, v, 4) for x, w in L])[:, 1:]
    assert rank(F4, 1e-6) == 3
    W = null(F4, 1e-6); assert len(W) == 2
    m = np.array([[w@(c[1:]**k*v[1:]) for k in range(1, 5)] for w in W]); assert rank(m, 1e-6) == 2
    G1 = np.array([P.polymul([0, 0, 1], P.polymul([-c[4], 1], [-c[4], 1]))[1:], P.polymul(P.polymul([0, 1], [-c[4], 1]), P.polymul([-c[4], 2], [-c[5], 1]))[1:]])
    G1 /= np.linalg.norm(G1, axis=1)[:, None]
    ok = {'G1': np.abs(m@G1.T).max() < 1e-6 and abs(c[3]-c[4]) < 1e-6, 'G2': np.abs(m[:, 2:]).max() < 1e-6, 'G3': np.abs(m[:, 1:3]).max() < 1e-6}
    assert any(ok.values()), (c, m); return [k for k, x in ok.items() if x], c
print('2b. opening type of stored methods with dim F_4 = 3, and of reflected methods with dim F_4 = 3')
for f in files:
    A, b = load(f); C = np.diag(A.sum(1)); s = len(b)
    for name, D in (('method', (A, C, np.ones(s))), ('reflected', dual(A, b))):
        if EF(*D, 4)[1][4] == 3:
            k, cc = classify(*D); print(f'{os.path.basename(f):42s} {name:10s} type {k}, first six nodes {np.round(cc, 6)}')
print('3. openings with dim F_4 = 3 on six stages')
def fun(x):
    A, _ = unpack(np.r_[x[:15], np.zeros(6)], 6); F4 = gens(A); u = np.r_[0, x[15:18], 1, 0]; q = np.r_[0, x[18:21], 0, 1]
    return np.r_[F4@u, F4@q]
rng = np.random.default_rng(5); kinds = {}; nodes = []
# starts: perturbed opening of the 17-stage method (uniformly random starts mostly converge to reducible blocks)
A0, _ = load(ROOT+'/search/solutions/s17_p11_zhang_rkresearch.txt'); x0 = np.r_[A0[:6, :6][np.tril_indices(6, -1)], np.zeros(6)]
for trial in range(60):
    r = least_squares(fun, x0+rng.normal(size=21)*rng.choice([.05, .2, .5]), method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=1500)
    if np.abs(r.fun).max() > 1e-13 or np.abs(r.x).max() > 20: continue
    A, _ = unpack(np.r_[r.x[:15], np.zeros(6)], 6); c = A.sum(1); C = np.diag(c); lev = words(A, C, np.ones(6), 5)
    pos = np.array([x[1:] for L in lev[1:] for x, _ in L])
    try:
        if rank(pos, 1e-5) < 5 or rank(gens(A), 1e-5) != 3: kinds['reducible or smaller F_4'] = kinds.get('reducible or smaller F_4', 0)+1; continue
    except AssertionError: kinds['unclear rank'] = kinds.get('unclear rank', 0)+1; continue
    u = np.r_[0, r.x[15:18], 1, 0]; q = np.r_[0, r.x[18:21], 0, 1]
    m = np.array([[w@c**k for k in range(1, 5)] for w in (u, q)]); m /= np.linalg.norm(m, axis=1)[:, None]
    G1 = np.array([P.polymul([0, 0, 1], P.polymul([-c[4], 1], [-c[4], 1]))[1:], P.polymul(P.polymul([0, 1], [-c[4], 1]), P.polymul([-c[4], 2], [-c[5], 1]))[1:]])
    ok = {'G1': np.abs(m@G1.T).max() < 1e-5 and abs(c[3]-c[4]) < 1e-5, 'G2': np.abs(m[:, 2:]).max() < 1e-5, 'G3': np.abs(m[:, 1:3]).max() < 1e-5}
    key = ','.join(k for k, v in ok.items() if v) or 'NONE'; kinds[key] = kinds.get(key, 0)+1
    nodes.append(c)
    if key == 'NONE': print('   unclassified', c, m, np.abs(r.fun).max())
print('  ', kinds); print('   sample nodes', [list(np.round(v, 3)) for v in nodes[:4]]); assert 'NONE' not in kinds and any(k.startswith('G') for k in kinds)
print('ALL TESTS PASSED')
