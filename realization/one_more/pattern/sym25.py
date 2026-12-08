"""Order 14 with 25 stages, symmetric: a half with 12 stages (orders 1,2,3,4,4,5,5,6,6,6,7), one middle stage with node 1/2, the reflected half.
B(f,g) = <f(1-t) g(t)>.  On U_6 (dimension 2): S0 = B(f,g), S1 = B(f,tg), S2 = B(f,Jg).  Always S1+S1^T = S0, S2 = S2^T.
The middle stage has the functional nu = B(v,.) , v in U_6; it is admissible with node 1/2 and leaves U_7' orthogonal to the reflected U_6 iff
 det S0 = 0, S1 = S1^T, S2 = 0:  5 equations, 9 parameters.      python3 sym25.py seed seconds"""
import sys, time, numpy as np, engine as E
from scipy.optimize import least_squares
MV = E.X('4x 5x 5x 6r 6x 6x 7x')
def S(o):
    u = E.nb(o.U(6)); B = lambda a, b: a@E.G[:a.shape[1], :b.shape[1]]@b.T; return B(u, u), B(u, E.Tm(u, 0)), B(u, E.Jm(u))
def res(y):
    try: o = E.half(MV, iter(y))
    except np.linalg.LinAlgError: return np.full(5, 10.)
    s0, s1, s2 = S(o); n = np.linalg.norm(s0)
    return np.array([np.linalg.det(s0)/n, s1[0, 1]-s1[1, 0], s2[0, 0], s2[1, 1], s2[0, 1]])/n
if __name__ == '__main__':
    seed, sec = int(sys.argv[1]), float(sys.argv[2]); rng = np.random.default_rng(seed); t0 = time.time(); R = []
    while time.time()-t0 < sec:
        y = np.array(E.rand(MV, rng)); s = least_squares(res, y, x_scale=.1, max_nfev=150, ftol=1e-15, xtol=1e-15, gtol=1e-15); m = abs(s.fun).max(); R.append(m)
        if m < 1e-9:
            o = E.half(MV, iter(s.x)); s0, s1, s2 = S(o); nd = np.array(o.nodes); sv = np.linalg.svd(s.jac, compute_uv=False)
            full = np.concatenate([[0], nd[1:], [.5], 1-nd[1:]]); gap = min(abs(full[a]-full[b]) for a in range(len(full)) for b in range(a))
            sm = [np.linalg.svd(np.array([g[:j] for k, g in o.F if k >= j]))[1][-1] for j in (5, 6, 7)]
            print(len(R)-1, 'res %.0e' % m, 'nodes', np.round(nd, 4), 'S0 eig', ['%.1e' % x for x in np.linalg.eigvalsh(s0)], 'min node gap %.1e' % gap, 'independence', ['%.0e' % x for x in sm], 'J sv %.0e..%.0e' % (sv[0], sv[-1]), flush=True)
            np.save(f'tmp/sym25_s{seed}_{len(R)-1}.npy', s.x)
    print('starts', len(R), 'successes', sum(r < 1e-9 for r in R), 'smallest', ['%.0e' % x for x in sorted(R)[:6]])
