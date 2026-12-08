"""The reduced systems at orders 9, 10, 11 (double precision, short calibration of the recipe; these counts are known).
Start 'S': Simpson opening (orders 1,2,3,4; c_4=c_5).  Start 'G': order 1 only, then general moves from order 2.   python3 recipe_low.py seconds_per_case"""
import sys, time, numpy as np, engine as E
from scipy.optimize import least_squares
class HG(E.Half):
    def __init__(s): s.F = [(1, np.array([1.]))]; s.nodes = [np.nan]
def half(start, moves, th):
    if start == 'S': return E.half(moves, th)
    o = HG()
    for j, _ in moves:
        u, Uj = o.U(j-1), o.U(j); m, r = len(Uj), 2*len(u); x = next(th); d = m-r; assert d >= 1, (j, m, r)
        N = np.eye(m) if r == 0 else np.linalg.svd(np.vstack([E.Jm(u), E.Tm(u, x)])@Uj.T)[2][m-d:]
        w = E.W[0, :j].copy()
        for i in range(1, d): w = w+next(th)*E.W[i, :j]
        g = (N.T@(N@(Uj@w)))@Uj; o.F.append((j, g/np.linalg.norm(g))); o.nodes.append(x)
    return o
class It:
    def __init__(s, y): s.y, s.k = y, 0
    def __iter__(s): return s
    def __next__(s): s.k += 1; return s.y[s.k-1]
CASES = {9: [('S', '4x 4x'), ('G', '2x 3x 3x 4x')], 10: [('S', '4x 5x 5x'), ('G', '2x 3x 3x 4x 4x')], 11: [('S', '4x 5x 5x 5x'), ('S', '4x 5x 5x')]}
for p, hs in CASES.items():
    hs = [(a, E.X(b)) for a, b in hs]; n = sum({'S': 5, 'G': 2}[a]+len(b) for a, b in hs)
    def res(y, full=False):
        it = It(y)
        try: L, R = (half(a, b, it) for a, b in hs)
        except np.linalg.LinAlgError: return np.full(NE, 10.)
        out = []; info = []
        for j in range(1, p-1):
            u, v = L.U(j) , R.U(p-1-j)
            if len(u) and len(v): out.append((E.nb(v)@E.G[:p-1-j, :j]@E.nb(u).T).ravel()); info.append((j, len(u), len(v)))
        return (L, R, info, it.k) if full else np.concatenate(out)
    rng = np.random.default_rng(1); L, R, info, NP = res(rng.uniform(.1, .9, 60), True); NE = sum(a*b for _, a, b in info); t0 = time.time(); R_ = []
    while time.time()-t0 < float(sys.argv[1]):
        s = least_squares(res, rng.uniform(.05, .95, NP)+.2*rng.normal(size=NP), x_scale=.1, max_nfev=120, ftol=1e-15, xtol=1e-15, gtol=1e-15); R_.append((abs(s.fun).max(), s.x))
    ok = [x for m, x in R_ if m < 1e-10]; print('order', p, 'stages', n, 'parameters', NP, '(j, dim U_j, dim Uh) =', info, 'equations', NE, 'starts', len(R_), 'solved', len(ok), 'smallest %.0e' % min(m for m, _ in R_))
    if ok: L, R, _, _ = res(ok[0], True); print('    e.g. nodes L', np.round(L.nodes, 4), 'R (reflected)', np.round(R.nodes, 4), flush=True)
