"""finish28.py LINEAR_LIST K ZERO_FILE LINE OUT [DIGITS]: refine the nine linear equations, then S = 0 (three of the six hidden parameters), build the tableau."""
import sys, json, numpy as np, core, tab28, tab29, nl28, mpref
from mpmath import mp, mpf, matrix, lu_solve, svd_r
import scipy.linalg as sl
fl, k, fz, ln, out = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), sys.argv[5]; dig = int(sys.argv[6]) if len(sys.argv) > 6 else 110
d = json.loads(open(fl).readlines()[k]); l = open(fz).read().splitlines()[ln]; h = json.loads(l[l.index('['):]); case = d['case']
mp.dps = dig+50; core.set_one(mpf(1)); tab29.TOL[0] = mpf(10)**-25; sq = lambda q: mp.sqrt(q) if q >= 0 else None; u = [mpf(a) for a in d['u']]
z, e = mpref.refine(lambda y: tab28.lin9(y, case), u, None, cols=list(range(9)), verbose=False); print('linear equations', mp.nstr(e, 3), 'moved by', mp.nstr(max(abs(a-b) for a, b in zip(z, u)), 3))
d['z'] = z; L = nl28.Lin(d, sq); h = [mpf(a) for a in h]; S = lambda h: [sum(t) for t in L.terms(h)]; w = [sum(map(abs, t)) for t in L.terms(h)]; eps = mpf(10)**(-mp.dps//3); last = None
for it in range(40):
    s = S(h); n = max(abs(a)/b for a, b in zip(s, w)); print('  S', [mp.nstr(a, 3) for a in s], 'relative', mp.nstr(n, 3), flush=True)
    if n < mpf(10)**(-dig-20) and it: break
    M = matrix(3, 6)
    for j in range(6):
        a = list(h); a[j] += eps; b = list(h); b[j] -= eps; A, B = S(a), S(b)
        for i in range(3): M[i, j] = (A[i]-B[i])/(2*eps)/w[i]
    if it == 0: cols = sorted(sl.qr(np.array(M.tolist(), float), pivoting=True)[2][:3]); print('  unknowns', cols, 'singular values', [mp.nstr(a, 3) for a in svd_r(M, compute_uv=False)])
    N = matrix(3, 3)
    for i in range(3):
        for j in range(3): N[i, j] = M[i, cols[j]]
    x = lu_solve(N, -matrix([a/b for a, b in zip(s, w)])); print('    step', mp.nstr(max(map(abs, x)), 3)); fac = min(mpf(1), mpf('.2')/max(map(abs, x)))
    for i, j in enumerate(cols): h[j] += fac*x[i]
core.CONS.clear(); c = z[6]; LH = tab28.left_half(L.F, mpf(1)/3); RH = tab28.right_half(L.R0, L.oms, L.g14, [h[0], h[1], h[2]*c, h[3]*c, h[4]*c]); T = tab29.join(LH, RH, L.F, h[5], (8, 9, 11, 12, 13)); A, b, cc = mpref.report(LH, RH, T)
for i in (1, 2, 3, 4, 5, 6, 7, 10): assert abs(b[i]) < mpf(10)**(-dig-2), (i, b[i]); b[i] = mpf(0)
mpref.write(out, A, b, ['explicit Runge-Kutta method, 28 stages, order 15 (all rooted trees), numerical', 'case %d ; x w al w3 w4 a4 c D X = ' % case+' '.join(mp.nstr(t, dig) for t in z), 'r2 r3 x6/c x8/c x10/c th = '+' '.join(mp.nstr(t, dig) for t in h)], dig)
