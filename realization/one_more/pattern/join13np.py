"""Double precision, smooth version of join13.py.  Functionals on tP_5 are kept in monomial coordinates; residual: the 3x3 matrix <Uh,U>.
Free functionals are obtained by projecting fixed vectors w1 + s w2 to the admissible space, so everything is smooth in the parameters.
python3 join13np.py seed tries [sym]"""
import sys, numpy as np
from scipy.optimize import least_squares
from math import factorial as f
def Jm(U): return np.hstack([np.zeros((len(U), 1)), U/np.arange(2, U.shape[1]+2)])
def Tm(U, x): return np.hstack([np.zeros((len(U), 1)), U]) - x*np.hstack([U, np.zeros((len(U), 1))])
def nul(M, n):
    if len(M) == 0: return np.eye(n)
    M = M/np.linalg.norm(M, axis=1)[:, None]; u, s, v = np.linalg.svd(M); r = int((s > 1e-9).sum()); return v[r:]
W = np.random.default_rng(7).normal(size=(4, 6))
class O:
    def __init__(s, c):
        s.F = []; s.nodes = [c, c]; s.F.append((3, np.array([c**(i+1)/(i+1) for i in range(1, 4)]))); s.F.append((4, np.array([c**i for i in range(1, 5)])))
        s.U2 = np.array([[-c/2, 1.]])
    def U(s, j):
        return nul(np.array([g[:j] for o, g in s.F if o >= j]).reshape(-1, j), j)
    def adm(s, j, x):
        u = s.U(j-1); return nul(np.vstack([Jm(u), Tm(u, x)]) if len(u) else [], j)
    def add(s, j, x, w):
        """project w to the admissible functionals, orthogonally to the old functionals of order >= j"""
        N = s.adm(j, x); old = [g[:j] for o, g in s.F if o >= j]
        if old:
            q = np.linalg.qr(np.array(old).T)[0]; P = np.eye(j)-q@q.T; w = N.T@np.linalg.lstsq(P@N.T, P@w[:j], rcond=1e-9)[0]
        else: w = N.T@(N@w[:j])
        s.F.append((j, w/np.linalg.norm(w))); s.nodes.append(x)
    def root(s, j):
        """node for which 2 dim U_{j-1} = dim U_j conditions become dependent; generalized eigenvalue other than 0 and the old nodes"""
        u = s.U(j-1); Uj = s.U(j); M0 = np.vstack([Jm(u), Tm(u, 0)])@Uj.T; M1 = np.vstack([Jm(u)*0, Tm(u, 0)-Tm(u, 1)])@Uj.T
        xs = np.linspace(0, 1, len(u)+1); co = np.polyfit(xs, [np.linalg.det(M0-x*M1) for x in xs], len(u))
        return -co[1]/co[0]-sum(s.nodes[-1:])       # roots: 0, last node, new one
def left6(th):
    c, x6, x7, x8, s8, x10, x11, s11 = th; o = O(c)
    o.add(4, x6, W[0]); o.add(5, x7, W[0]); o.add(5, x8, np.cos(s8)*W[0]+np.sin(s8)*W[1])
    x9 = o.root(6); o.add(6, x9, W[0]); o.add(6, x10, W[0]); o.add(6, x11, np.cos(s11)*W[0]+np.sin(s11)*W[1]); return o
G = np.array([[f(i)*f(j)/f(i+j+1) for j in range(1, 7)] for i in range(1, 7)])
ev, Q = np.linalg.eigh(G); 
def basis(o):
    """U_6 normalized with the L2 Gram matrix"""
    u = o.U(6); H = np.array([[1/(i+j+1) for j in range(1, 7)] for i in range(1, 7)]); L = np.linalg.cholesky(u@H@u.T); return np.linalg.solve(L, u)
def res(th):
    try: return (basis(left6(th[8:]))@G@basis(left6(th[:8])).T).ravel()
    except np.linalg.LinAlgError: return np.full(9, 10.)
if __name__ == '__main__':
    seed, tries = int(sys.argv[1]), int(sys.argv[2]); sym = len(sys.argv) > 3; rng = np.random.default_rng(seed)
    print('eigenvalue signs of the form <f(1-t) g(t)> on tP_5:', np.sign(ev).astype(int))
    for k in range(tries):
        t0 = np.concatenate([rng.uniform(.05, .95, 4), rng.uniform(0, 3.14, 1), rng.uniform(.05, .95, 2), rng.uniform(0, 3.14, 1)])
        t1 = np.concatenate([rng.uniform(.05, .95, 4), rng.uniform(0, 3.14, 1), rng.uniform(.05, .95, 2), rng.uniform(0, 3.14, 1)])
        fun = (lambda y: res(np.concatenate([y, y]))) if sym else res
        s = least_squares(fun, t0 if sym else np.concatenate([t0, t1]), method='trf', x_scale=.1, max_nfev=200)
        y = np.concatenate([s.x, s.x]) if sym else s.x
        try: a, b = left6(y[:8]), left6(y[8:])
        except np.linalg.LinAlgError: continue
        print(k, 'max residual %.2e' % abs(s.fun).max(), 'nodes L', np.round(a.nodes, 4), 'R', np.round(b.nodes, 4), flush=True)
