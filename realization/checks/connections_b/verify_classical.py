"""Checker b: verify the classical order-6, 7-stage, depth-6 tableaux.
(1) Newton/least-squares polish in 60-digit arithmetic on ALL 37 rooted-tree conditions of order <= 6
    (tree recursion, exact 1/gamma), keeping the zero pattern of the depth profile.
(2) Levels recomputed from the polished entries (|a_ij| > 1e-30), depth, widths.
(3) Convergence on a nonlinear nonautonomous problem (observed order).
Usage: python3 verify_classical.py file.npy widths"""
import sys, numpy as np, mpmath as mp
from counts import trees
import dsearch as d
fn, prof = sys.argv[1], sys.argv[2]; widths = [int(t) for t in prof.split(',')]
s, lev, pos = d.setup(6, widths); npos = len(pos); nx = npos + s
T = [t for n in range(1, 7) for t in trees(n)]
def size(t): return 1 + sum(size(ch) for ch in t)
def gamma(t):
    g = size(t)
    for ch in t: g *= gamma(ch)
    return g
mp.mp.dps = 60
G = [mp.mpf(1) / gamma(t) for t in T]
def res(x):
    A = [[mp.mpf(0)] * s for _ in range(s)]
    for k, (i, j) in enumerate(pos): A[i][j] = x[k]
    b = x[npos:]; memo = {}
    def phi(t):
        if t in memo: return memo[t]
        v = [mp.mpf(1)] * s
        for ch in t:
            w = phi(ch); Aw = [mp.fsum(A[i][j] * w[j] for j in range(s)) for i in range(s)]
            v = [v[i] * Aw[i] for i in range(s)]
        memo[t] = v; return v
    return [mp.fsum(b[i] * phi(t)[i] for i in range(s)) - g for t, g in zip(T, G)], A, b
sols = np.load(fn)
for n, x0 in enumerate(sols):
    x = [mp.mpf(float(v)) for v in x0]
    for it in range(10):
        r, A, b = res(x); h = mp.mpf('1e-28'); J = mp.zeros(len(T), nx)
        for q in range(nx):
            xp = list(x); xp[q] += h; rp, _, _ = res(xp)
            for i in range(len(T)): J[i, q] = (rp[i] - r[i]) / h
        dx = mp.lu_solve(J.T * J + mp.eye(nx) * mp.mpf('1e-45'), J.T * mp.matrix(r))
        x = [x[q] - dx[q] for q in range(nx)]
    r, A, b = res(x)
    c = [mp.fsum(A[i]) for i in range(s)]
    levs = []
    for i in range(s):
        pr = [j for j in range(i) if abs(A[i][j]) > mp.mpf('1e-30')]
        levs.append(0 if not pr else 1 + max(levs[j] for j in pr))
    print(f"solution {n}: max residual over all {len(T)} trees (60 digits): {mp.nstr(max(abs(v) for v in r), 3)}; "
          f"levels {levs}, depth {1+max(levs)}, max|a_ij| {mp.nstr(max(abs(A[i][j]) for i in range(s) for j in range(s)), 4)}")
    print("   c =", [mp.nstr(v, 10) for v in c]); print("   b =", [mp.nstr(v, 10) for v in b])
    for i in range(1, s): print("   A row", i + 1, [mp.nstr(A[i][j], 12) for j in range(i)])
    if n == 0:
        with open(f"classical_p6_s7_depth6_{prof.replace(',', '_')}.txt", 'w') as f:
            f.write(f"# explicit RK, 7 stages, classical order 6 (all 37 trees), depth 6 (levels {levs}); checker b, realization/checks/connections_b\n")
            f.write(f"# max residual over all trees of order <= 6 at 60 digits: {mp.nstr(max(abs(v) for v in r), 3)}; lines 'a i j value' and 'b i value'\n")
            for i in range(s):
                for j in range(i):
                    if (i, j) in pos: f.write(f"a {i+1} {j+1} {mp.nstr(A[i][j], 50)}\n")
            for i in range(s): f.write(f"b {i+1} {mp.nstr(b[i], 50)}\n")
    # convergence test (double precision): y' = f(t, y), nonlinear, nonautonomous
    Af = np.array([[float(A[i][j]) for j in range(s)] for i in range(s)]); bf = np.array([float(v) for v in b]); cf = Af.sum(1)
    f = lambda t, y: np.array([-y[1] + np.sin(t) * y[0] ** 2, y[0] - 0.3 * y[1] * y[0] + np.cos(2 * t)])
    def run(N):
        y = np.array([1.0, 0.5]); hh = 1.0 / N
        for k in range(N):
            t = k * hh; K = []
            for i in range(s):
                K.append(f(t + cf[i] * hh, y + hh * sum(Af[i, j] * K[j] for j in range(i))))
            y = y + hh * sum(bf[i] * K[i] for i in range(s))
        return y
    ref = run(2560)
    errs = [np.linalg.norm(run(N) - ref) for N in (10, 20, 40, 80)]
    print("   nonlinear test errors", " ".join(f"{e:.2e}" for e in errs), " observed orders", " ".join(f"{np.log2(errs[i]/errs[i+1]):.2f}" for i in range(3)))
