"""Real solutions of the seven join equations in 14 unknowns, double precision: Gauss-Newton with minimal-norm steps."""
import sys, numpy as np, time
import core
def F(z): return np.array(core.joineq(core.left_fun(list(z[:8])), core.right_fun(list(z[8:]))))
def jac(f, z, f0):
    M = np.empty((len(f0), len(z)))
    for k in range(len(z)): h = 1e-7*max(1, abs(z[k])); y = z.copy(); y[k] += h; u = f(y); y[k] -= 2*h; M[:, k] = (u-f(y))/(2*h)
    return M
def sample(r):
    while 1:
        x = r.uniform(.1, .7); Y = r.uniform(-1, 2.5); W = (5*Y-2)/(10*Y-5)
        if abs(W) < 4 and min(abs(Y), abs(W), abs(Y-1), abs(W-1), abs(Y-W)) > .05: break
    return np.array([x, Y, r.uniform(0, 1), r.uniform(0, 1), r.normal(), r.uniform(0, 1), r.normal(), r.normal(), r.uniform(.2, .8), r.normal()*2, r.normal()*2, r.normal(), r.normal(), r.normal()*3])
def run(z, it=60):
    f = F(z); n = np.linalg.norm(f/S)
    for _ in range(it):
        M = jac(F, z, f)/S[:, None]; d = -np.linalg.lstsq(M, f/S, rcond=1e-12)[0]; s = min(1, .5/np.abs(d).max()); ok = 0
        while s > 1e-4:
            y = z+s*d
            try: g = F(y); m = np.linalg.norm(g/S)
            except ZeroDivisionError: m = np.inf
            if m < n*(1-.1*s): ok = 1; break
            s /= 2
        if not ok: break
        z, f, n = y, g, m
        if n < 1e-13: break
    return z, n
S = np.array([1, 1, 1, 1, .1, .01, .1])
if __name__ == '__main__':
    r = np.random.default_rng(int(sys.argv[1])); t0 = time.time(); k = 0
    while time.time()-t0 < float(sys.argv[2]):
        k += 1
        try: z, n = run(sample(r))
        except ZeroDivisionError: continue
        print(k, '%.1e' % n, '%.1f' % (time.time()-t0), np.round(z, 4).tolist() if n < 1e-9 else '', flush=True)
