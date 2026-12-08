"""General reduced system: two halves given by their order sequences (after the Simpson opening 1,2,3,4), residual spaces orthogonal.
A half is a list of moves (order, kind): kind 'x' = the node is a parameter, 'r' = the node is the new root of the determinant.
Parameters of a move: the node (kind 'x') and d-1 numbers, d = dimension of the admissible functionals on U_j.
Equations: <Uh_l, U_j> = 0 for j+l = p-1.     python3 engine.py config seed seconds"""
import sys, time, numpy as np
from math import factorial as f
from scipy.optimize import least_squares
K = 9; W = np.random.default_rng(11).normal(size=(K, K))
H = np.array([[1/(i+j+1) for j in range(1, K+1)] for i in range(1, K+1)]); G = np.array([[f(i)*f(j)/f(i+j+1) for j in range(1, K+1)] for i in range(1, K+1)])
def Jm(U): return np.hstack([np.zeros((len(U), 1)), U/np.arange(2, U.shape[1]+2)])
def Tm(U, x): return np.hstack([np.zeros((len(U), 1)), U]) - x*np.hstack([U, np.zeros((len(U), 1))])
class Half:
    def __init__(s, c): s.F = [(3, np.array([c**(i+1)/(i+1) for i in range(1, 4)])), (4, np.array([c**i for i in range(1, 5)]))]; s.nodes = [c, c]
    def U(s, j):
        M = np.array([g[:j] for o, g in s.F if o >= j]).reshape(-1, j)
        if len(M) >= j: return np.zeros((0, j))
        return np.eye(j) if len(M) == 0 else np.linalg.svd(M/np.linalg.norm(M, axis=1)[:, None])[2][len(M):]
def half(moves, th):
    """returns the Half; th is consumed from the left (iterator)"""
    o = Half(next(th))
    for j, kind in moves:
        u, Uj = o.U(j-1), o.U(j); m, r = len(Uj), 2*len(u)
        if kind == 'r':
            assert r == m; T0, T1 = Tm(u, 0)@Uj.T, (Tm(u, 0)-Tm(u, 1))@Uj.T; JJ = Jm(u)@Uj.T; xs = np.linspace(-.5, 1.5, len(u)+1)
            co = np.polyfit(xs, [np.linalg.det(np.vstack([JJ, T0-y*T1])) for y in xs], len(u)); x = -co[1]/co[0]-sum(o.nodes[-(len(u)-2):]); d = 1
        else: x = next(th); d = m-r
        assert d >= 1, (j, kind, m, r)
        N = np.eye(m) if r == 0 else np.linalg.svd(np.vstack([Jm(u), Tm(u, x)])@Uj.T)[2][m-d:]
        w = W[0, :j].copy()
        for i in range(1, d): w = w+next(th)*W[i, :j]
        g = (N.T@(N@(Uj@w)))@Uj; o.F.append((j, g/np.linalg.norm(g))); o.nodes.append(x)
    return o
def npar(moves):
    n = 1; F = [3, 4]
    for j, k in moves:
        u = max(0, j-1-sum(a >= j-1 for a in F)); m = j-sum(a >= j for a in F); n += 0 if k == 'r' else m-2*u; F.append(j)
    return n
def nb(u): h = H[:u.shape[1], :u.shape[1]]; return np.linalg.solve(np.linalg.cholesky(u@h@u.T), u)
def res(y, cfg):
    p, L, R = cfg[:3]; th = iter(y)
    try: a, b = half(L, th), half(R, th)
    except np.linalg.LinAlgError: return np.full(cfg[3], 10.)
    out = []
    for j in range(1, p-1):
        l = p-1-j
        if max(j, l) > K: continue
        u, v = a.U(j), b.U(l)
        if len(u) and len(v): out.append((nb(v)@G[:l, :j]@nb(u).T).ravel())
    return np.concatenate(out)
X = lambda s: [(int(q[0]), q[1]) for q in s.split()]
A13 = X('4x 5x 5x 6r 6x 6x')
CFG = {'13_22': (13, A13, A13, 9),
       '14_25': (14, X('4x 5x 5x 6r 6x 6x 7x 7x'), X('4x 5x 5x 6r 6x 6x 7x'), 16)}
def rand(moves, rng):
    """nodes uniform in (0,1), other parameters normal"""
    out = [rng.uniform(.05, .95)]; F = [3, 4]
    for j, k in moves:
        u = max(0, j-1-sum(a >= j-1 for a in F)); m = j-sum(a >= j for a in F)
        if k == 'x': out += [rng.uniform(.05, .95)]+list(rng.normal(size=m-2*u-1))
        F.append(j)
    return out
if __name__ == '__main__':
    name, seed, sec = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]); cfg = CFG[name]; rng = np.random.default_rng(seed); t0 = time.time(); best = []; k = 0
    nL, nR = npar(cfg[1]), npar(cfg[2]); print(name, 'stages', 2*(1+4)+len(cfg[1])+len(cfg[2]), 'parameters', nL, '+', nR, 'equations (with redundancy)', cfg[3])
    while time.time()-t0 < sec:
        y0 = np.array(rand(cfg[1], rng)+rand(cfg[2], rng)); assert len(y0) == nL+nR; assert len(res(y0, cfg)) == cfg[3]
        s = least_squares(res, y0, args=(cfg,), x_scale=.1, max_nfev=120, ftol=1e-15, xtol=1e-15, gtol=1e-15); m = abs(s.fun).max(); best.append(m); k += 1
        if m < 1e-10:
            th = iter(s.x); a, b = half(cfg[1], th), half(cfg[2], th); rk = np.linalg.svd(s.jac, compute_uv=False)
            print(k-1, 'residual %.1e' % m, 'L', np.round(a.nodes, 4), 'R', np.round(b.nodes, 4), 'rank of J', int((rk > 1e-7*rk[0]).sum()), flush=True); np.save(f'tmp/{name}_s{seed}_{k-1}.npy', s.x)
    print('starts', k, 'smallest', ['%.1e' % x for x in sorted(best)[:5]])
