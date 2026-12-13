"""Numerical search [N] for scale-zero centers in characteristic 0, and the order of tau on the branch through each.

At c = 0 the original rows of lift.py reduce to P = -theta and Q = D (s-2) theta - 2 T theta - (2s-6+beta) a_1.
System A: E = theta = 2s - 6 + beta = 0 (groups 'n1 != 0', 's = 0', the two rational cubics).
System B: E = theta = a_1 = 0 (groups 'n1 = 0, n2 != 0' and 'n1 = n2 = 0').
Newton from random complex starts; every converged center is classified, the guards of the first-pivot chart are
evaluated, and the branch through the center is followed at c = eps*phase (original equations, original tau) to
measure the order of tau and of k - k* in c.

Usage: python3 zero_search.py CODE_DIR SYSTEM(A|B) SEED NSTARTS OUT.jsonl
"""
import sys, json, random
import mpmath as mp
sys.path.insert(0, sys.argv[1])
from follow import model, newton, slope

code, system, seed, nstarts, outpath = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
M = model(code + '/iib_eqs.json')
random.seed(seed)


def zres(x):
    k, X, D = x
    st = M.state(k, X, D, 0)
    third = (2 * st['s'] - 6 + st['beta']) if system == 'A' else st['a'][1]
    return [st['res'][0], st['theta'], third], st


def znewton(x, maxit=60):
    x = [mp.mpc(v) for v in x]
    h = mp.mpf(10) ** (-(mp.mp.dps // 2))
    for it in range(maxit):
        r, _ = zres(x)
        Jm = mp.matrix(3, 3)
        for j in range(3):
            y = list(x); y[j] += h
            r2, _ = zres(y)
            for i in range(3):
                Jm[i, j] = (r2[i] - r[i]) / h
        dx = mp.lu_solve(Jm, -mp.matrix(r))
        x = [x[j] + dx[j] for j in range(3)]
        if max(abs(v) for v in x) > 1e6:
            raise RuntimeError('diverged')
        if max(abs(dx[j]) for j in range(3)) < mp.mpf(10) ** (-int(0.7 * mp.mp.dps)):
            J = Jm
            return x, J
    raise RuntimeError('no convergence')


def guards(x, st):
    k, X, D = x
    T = st['T']; a = st['a']
    delta = 6 * k * X * X - 15 * k * X + 10 * k - 4 * X ** 3 + 9 * X * X - 5 * X
    g = dict(k=k, k1=k - 1, X=X, D=D, T=T, DmT=D - T, DmX=D - X, TmX=T - X, u=st['u'], delta=delta,
             opening=M.ev(M.opening, k, X), n1=a[1], n2=a[2], n6=a[6], s=st['s'])
    return {name: float(abs(v)) for name, v in g.items()}


with open(outpath, 'a') as out:
    for i in range(nstarts):
        x0 = [mp.mpc(random.uniform(-3, 3), random.uniform(-3, 3)) for _ in range(3)]
        try:
            x, J = znewton(x0)
            r, st = zres(x)
            det = mp.det(J)
        except (RuntimeError, ZeroDivisionError) as e:
            continue
        g = guards(x, st)
        rec = dict(system=system, seed=seed, start=i, k=str(x[0]), X=str(x[1]), D=str(x[2]), absdetJ=float(abs(det)),
                   guards=g, s=str(st['s']), beta=str(st['beta']), T=str(st['T']))
        # follow the branch (only if the chart guards are not tiny)
        if min(g[n] for n in ('k', 'k1', 'X', 'D', 'T', 'DmX', 'TmX', 'u', 'delta', 'opening', 'n6')) > 1e-20:
            try:
                ph = mp.expj(0.7)
                pts = []
                xx = x
                for e in (mp.mpf(10) ** -6, mp.mpf(10) ** -7):
                    xx, rr = newton(M, xx, e * ph)
                    s2 = M.state(*xx, e * ph)
                    pts.append((e * ph, xx, M.tau(s2['f'], s2['z'])))
                rec['tau_order'] = float(slope(pts[0][2], pts[1][2], pts[0][0], pts[1][0]))
                rec['k_order'] = float(slope(pts[0][1][0] - x[0], pts[1][1][0] - x[0], pts[0][0], pts[1][0]))
                rec['X_order'] = float(slope(pts[0][1][1] - x[1], pts[1][1][1] - x[1], pts[0][0], pts[1][0]))
                rec['dist_to_center'] = float(max(abs(pts[1][1][j] - x[j]) for j in range(3)))
            except (RuntimeError, ZeroDivisionError) as e:
                rec['follow_error'] = type(e).__name__
        out.write(json.dumps(rec) + '\n')
        out.flush()
