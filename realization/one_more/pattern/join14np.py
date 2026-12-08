"""Order 14 with 24 stages (caterpillar conditions), reduced system in double precision.
Each half: orders 1,2,3,4,4,5,5,6,6,7,7 (12 stages with stage 1), Simpson opening; parameters c, x6, x7, x8, s8, x10.
x9 and x11: the new roots of the determinants.  x12: for U_6 of dimension 3 the determinant has only the roots 0, x10, x11, so x12 = x10 (opt 0) or x11 (opt 1),
and the row a of Lemma 'adding a stage' must vanish at the stage with this node: ONE equation per half.
Orthogonality <Uh_7,U_6> = 0: 10 equations.  Together 12 equations, 12 unknowns.    python3 join14np.py seed tries optL optR"""
import sys, time, numpy as np
from scipy.optimize import least_squares
from math import factorial as f
from join13np import Jm, Tm, nul
W = np.random.default_rng(7).normal(size=(4, 7))
class O:
    def __init__(s, c):
        s.nodes = [c, c]; s.F = [(3, np.array([c**(i+1)/(i+1) for i in range(1, 4)])), (4, np.array([c**i for i in range(1, 5)]))]
    def U(s, j):
        M = np.array([g[:j] for o, g in s.F if o >= j]).reshape(-1, j); k = len(M)
        if k == 0: return np.eye(j)
        return np.linalg.svd(M/np.linalg.norm(M, axis=1)[:, None])[2][min(k, j):]      # fixed dimension j-k (independent functionals)
    def adm(s, j, x, dim):
        u = s.U(j-1); M = np.vstack([Jm(u), Tm(u, x)]); return np.linalg.svd(M/np.linalg.norm(M, axis=1)[:, None])[2][j-dim:]
    def add(s, j, x, w, dim):
        N = s.adm(j, x, dim); old = [g[:j] for o, g in s.F if o >= j]
        if old: q = np.linalg.qr(np.array(old).T)[0]; P = np.eye(j)-q@q.T; y = P@N.T; uu, ss, vv = np.linalg.svd(y); k = dim-len(old); w = N.T@(vv[:k].T@((uu[:, :k].T@(P@w[:j]))/ss[:k]))
        else: w = N.T@(N@w[:j])
        s.F.append((j, w/np.linalg.norm(w))); s.nodes.append(x)
    def root(s, j):
        u = s.U(j-1); Uj = s.U(j); JJ = Jm(u); v = s.U(j-2)
        if len(v) == 1 and j == 7:         # syzygy: J((t-x)v+Jv) = (t-x)Jv; drop the direction of tv+Jv orthogonal to v
            v6 = np.append(v[0], 0); q = (Tm(v, 0)+Jm(v))[0]; q = q-(q@v6)/(v6@v6)*v6; a = u@q; a /= np.linalg.norm(a); JJ = np.linalg.svd(a[None])[2][1:]@JJ
        T0, T1 = Tm(u, 0)@Uj.T, (Tm(u, 0)-Tm(u, 1))@Uj.T; xs = np.linspace(-.5, 1.5, len(u)+1)
        co = np.polyfit(xs, [np.linalg.det(np.vstack([JJ@Uj.T, T0-x*T1])) for x in xs], len(u))
        if j == 7: co = co[1:]
        return -co[1]/co[0]-s.nodes[-1]
def half(th, opt):
    c, x6, x7, x8, s8, x10 = th; o = O(c); o.add(4, x6, W[0], 2); o.add(5, x7, W[0], 1); o.add(5, x8, np.cos(s8)*W[0]+np.sin(s8)*W[1], 3)
    x9 = o.root(6); o.add(6, x9, W[0], 1); o.add(6, x10, W[0], 2); x11 = o.root(7); o.add(7, x11, W[0], 1)
    x12 = [x10, x11][opt]; o.add(7, x12, W[0], 2)
    F6 = np.array([g[:6] for k, g in o.F if k >= 6][:3]).T; sh = lambda g, x: -(g[1:]-x*g[:-1])       # -nu((t-x)f) on t^1..t^6
    a11 = np.linalg.lstsq(F6[:, :2], sh(o.F[-2][1], x11), rcond=None)[0]; a12 = np.linalg.lstsq(F6, sh(o.F[-1][1], x12), rcond=None)[0]
    e = a12[2] if opt else a12[1]*(x10-x11)-a12[2]*a11[1]
    return o, e
G = np.array([[f(i)*f(j)/f(i+j+1) for j in range(1, 8)] for i in range(1, 8)]); H = np.array([[1/(i+j+1) for j in range(1, 8)] for i in range(1, 8)])
def nb(u): h = H[:u.shape[1], :u.shape[1]]; return np.linalg.solve(np.linalg.cholesky(u@h@u.T), u)
def res(y, opts):
    try: (a, ea), (b, eb) = half(y[:6], opts[0]), half(y[6:], opts[1]); return np.concatenate([(nb(b.U(7))@G[:, :6]@nb(a.U(6)).T).ravel(), [ea, eb]])
    except np.linalg.LinAlgError: return np.full(12, 10.)
def start(rng): return np.concatenate([np.concatenate([rng.uniform(.05, .95, 4), rng.uniform(0, 3.14, 1), rng.uniform(.05, .95, 1)]) for _ in range(2)])
if __name__ == '__main__':
    seed, tries, opts = int(sys.argv[1]), int(sys.argv[2]), (int(sys.argv[3]), int(sys.argv[4])); rng = np.random.default_rng(seed); t0 = time.time(); R = []
    for k in range(tries):
        y0 = start(rng); s = least_squares(res, y0, args=(opts,), x_scale=.1, max_nfev=150); m = abs(s.fun).max(); R.append(m)
        if m < 1e-9:
            (a, ea), (b, eb) = half(s.x[:6], opts[0]), half(s.x[6:], opts[1]); sv = np.linalg.svd(s.jac, compute_uv=False)
            print(k, 'RESIDUAL %.1e' % m, 'nodes L', np.round(a.nodes, 5), 'R', np.round(b.nodes, 5), 'sing.values of J %.1e..%.1e' % (sv[0], sv[-1]), flush=True)
        if time.time()-t0 > 50: break
    print('opts', opts, 'starts', len(R), 'smallest residuals', ['%.1e' % x for x in sorted(R)[:6]])
