"""Checker b: independent check of the depth-6, 7-stage tableaux found by find_save.py.
(1) Tree-based check: for every rooted tree of order <= 6, b.Phi(tau) - 1/gamma(tau), with Phi computed
    by the tree recursion (not by words); caterpillars and other trees reported separately.
(2) Convergence on a linear nonautonomous system y' = M(t) y (random 3x3 matrices, noncommuting),
    reference by a fine RK4 ... replaced by a high-order reference: same problem with 8x more steps of the classical
    order-8 check is unnecessary; we use Richardson-style observed order between step sizes."""
import sys, numpy as np, mpmath as mp
from counts import trees, is_cat
import dsearch as d
sols = np.load(sys.argv[1]); widths = [int(t) for t in sys.argv[2].split(',')]
s, lev, pos = d.setup(6, widths)
def tableau(x):
    A = np.zeros((s, s)); A[tuple(np.array(pos).T)] = x[:len(pos)]; return A, x[len(pos):]
def phi(t, A, c):          # t = tuple of children; Phi_i(t) = prod over children of (A Phi(child))_i
    v = np.ones(s)
    for ch in t: v = v * (A @ phi(ch, A, c))
    return v
def gamma(t):
    n = size(t); g = n
    for ch in t: g *= gamma(ch)
    return g
def size(t): return 1 + sum(size(ch) for ch in t)
for n, x in enumerate(sols):
    A, b = tableau(x); c = A.sum(1)
    rc, rn = 0.0, []
    for order in range(1, 7):
        for t in trees(order):
            r = b @ phi(t, A, c) - 1.0 / gamma(t)
            if is_cat(t): rc = max(rc, abs(r))
            else: rn.append(abs(r))
    print(f"solution {n}: max caterpillar residual {rc:.1e}; non-caterpillar trees ({len(rn)}): max {max(rn):.2e}, min {min(rn):.2e}")
# (2) convergence on y' = M(t) y
rng = np.random.default_rng(5)
M0, M1, M2 = (rng.normal(size=(3, 3)) for _ in range(3))
M = lambda t: M0 + np.sin(2 * t) * M1 + np.exp(-t) * M2
def step(A, b, t, y, h):
    c = A.sum(1); K = []
    for i in range(s):
        Yi = y + h * sum(A[i, j] * K[j] for j in range(i))
        K.append(M(t + c[i] * h) @ Yi)
    return y + h * sum(b[i] * K[i] for i in range(s))
def solve(A, b, N, T=1.0):
    y = np.array([1.0, 0.0, 0.0]); h = T / N
    for k in range(N): y = step(A, b, k * h, y, h)
    return y
from scipy.integrate import solve_ivp
ref = solve_ivp(lambda t, y: M(t) @ y, (0, 1), [1.0, 0, 0], method='DOP853', rtol=1e-14, atol=1e-16).y[:, -1]
for n, x in enumerate(sols[:2]):
    A, b = tableau(x)
    errs = [np.linalg.norm(solve(A, b, N) - ref) for N in (10, 20, 40, 80)]
    print(f"solution {n}: errors", " ".join(f"{e:.2e}" for e in errs), " observed orders", " ".join(f"{np.log2(errs[i]/errs[i+1]):.2f}" for i in range(3)))
