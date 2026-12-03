"""Run one solver arm on shared starts. Usage: python runpy.py ARM s p k0 k1 [B]
Arms: lm (search.py settings), trf (scipy TRF with bounds |x|<=B), ipopt (CasADi+Ipopt, min 1/2||r||^2, |x|<=B),
      ipopt_eq (CasADi+Ipopt, r(x)=0 as equality constraints, objective 1/2||x||^2).
Output line per start: arm s p k success maxres maxcoef nfev_or_iter seconds status"""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, "/Users/user/Research/Projects/2026_high_order_exact_RK/search")
from rkorder import make_residual
from rkfast import Evaluator

arm, s, p, k0, k1 = sys.argv[1], *map(int, sys.argv[2:6])
B = float(sys.argv[6]) if len(sys.argv) > 6 else 20.0
X0 = np.loadtxt(f"starts_s{s}_p{p}.txt")
ev = Evaluator(s, p)
n = ev.nvar

def report(k, x, it, dt, status):
    r = ev.residual(x)
    mx = np.max(np.abs(r))
    print(f"{arm} {s} {p} {k} {int(mx < 1e-10)} {mx:.3e} {np.max(np.abs(x)):.2e} {it} {dt:.2f} {status}", flush=True)

if arm in ("lm", "trf"):
    f, J, ts = make_residual(s, p, True)
    fun = lambda x: np.asarray(f(x)); jac = lambda x: np.asarray(J(x))
    fun(X0[0]); jac(X0[0])
    for k in range(k0, k1):
        t0 = time.time()
        if arm == "lm":
            res = least_squares(fun, X0[k], jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        else:
            x0 = np.clip(X0[k], -B * 0.999, B * 0.999)
            res = least_squares(fun, x0, jac=jac, method="trf", bounds=(-B, B), xtol=1e-15, ftol=1e-15,
                                gtol=1e-15, max_nfev=4000)
        report(k, res.x, res.nfev, time.time() - t0, res.status)
else:
    import casadi as ca
    xs = ca.SX.sym("x", n)
    # build residual symbolically through the same instruction table (shared subexpressions)
    T = ev.table
    il = ev.il
    Am = [[0] * s for _ in range(s)]
    for q, (i, j) in enumerate(zip(*il)):
        Am[i][j] = xs[q]
    b = [xs[ev.m + i] for i in range(s)]
    P = [None] * T.n
    P[0] = [1] * s
    for eo, ei, so, sl, sr in T.levels:
        for o, u in zip(eo, ei):
            P[o] = [sum((Am[i][j] * P[u][j] for j in range(i)), ca.SX(0)) for i in range(s)]
        for o, l, rr in zip(so, sl, sr):
            P[o] = [P[l][i] * P[rr][i] for i in range(s)]
    r = ca.vertcat(*[ev.w[q] * sum(b[i] * P[t][i] for i in range(s)) - 1 for q, t in enumerate(T.selected)])
    opts = {"print_time": False, "ipopt.print_level": 0, "ipopt.tol": 1e-16, "ipopt.max_iter": 3000,
            "ipopt.acceptable_iter": 0, "ipopt.linear_solver": "mumps"}
    if arm == "ipopt":
        nlp = {"x": xs, "f": 0.5 * ca.dot(r, r)}
        solver = ca.nlpsol("S", "ipopt", nlp, opts)
        kw = dict(lbx=-B, ubx=B)
    elif arm == "ipopt_split":
        from rkorder import all_trees, order as tord
        nlow = sum(1 for t_ in all_trees(p) if tord(t_) < p)
        assert nlow <= n, (nlow, n)
        rl, rh = r[:nlow], r[nlow:]
        nlp = {"x": xs, "f": 0.5 * ca.dot(rh, rh), "g": rl}
        solver = ca.nlpsol("S", "ipopt", nlp, opts)
        kw = dict(lbg=0, ubg=0, lbx=-B, ubx=B)
    elif arm == "ipopt_eq":
        nlp = {"x": xs, "f": 0.5 * ca.dot(xs, xs), "g": r}
        solver = ca.nlpsol("S", "ipopt", nlp, opts)
        kw = dict(lbg=0, ubg=0)
    for k in range(k0, k1):
        t0 = time.time()
        x0 = np.clip(X0[k], -B * 0.999, B * 0.999)
        try:
            sol = solver(x0=x0, **kw)
            st = solver.stats()
            x = np.array(sol["x"]).ravel()
            report(k, x, st.get("iter_count", -1), time.time() - t0, st["return_status"].replace(" ", "_"))
        except Exception as e:
            print(f"{arm} {s} {p} {k} ERROR {e}".replace("\n", " ")[:300], flush=True)
