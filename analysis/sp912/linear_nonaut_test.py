"""Numerical check of FINDINGS 14 (spine conditions = order conditions for linear non-autonomous systems).

Builds a 6-stage explicit RK method (c = A 1) that satisfies b^T 1 = 1 and every spine condition through
order 5 (16 conditions), but violates the only non-spine order-5 condition b^T (Ac)^2 = 1/20 on purpose.
Prediction: order 5 on y' = M(t) y (any dimension), order 4 on a generic nonlinear system.
Manager, 2026-12-04. Quick laptop check (a few seconds).
"""
import itertools
import numpy as np
from scipy.optimize import least_squares
from scipy.integrate import solve_ivp

s = 6
rng = np.random.default_rng(1)
idx = [(i, j) for i in range(s) for j in range(i)]


def unpack(x):
    A = np.zeros((s, s))
    for k, (i, j) in enumerate(idx):
        A[i, j] = x[k]
    return A, x[len(idx):]


def spine_res(A, b):
    """b^T 1 = 1 and b^T w c = exact value for all words w in {A,C} of length <= 3 (orders 2..5)."""
    c = A.sum(1)
    r = [b.sum() - 1.0]
    for L in range(4):
        for w in itertools.product("AC", repeat=L):
            v, poly = c.copy(), np.array([0.0, 1.0])  # vector w c and exact polynomial of t
            for letter in reversed(w):
                if letter == "A":
                    v = A @ v
                    poly = np.concatenate([[0.0], poly / np.arange(1, len(poly) + 1)])
                else:
                    v = c * v
                    poly = np.concatenate([[0.0], poly])
            exact = sum(p / (k + 1) for k, p in enumerate(poly))
            r.append(b @ v - exact)
    return np.array(r)


def full(x):
    A, b = unpack(x)
    c = A.sum(1)
    viol = b @ (A @ c) ** 2 - (1 / 20 + 0.05)  # force b^T (Ac)^2 = 1/20 + 0.05
    return np.concatenate([spine_res(A, b), [viol]])


best = None
for trial in range(50):
    x0 = rng.uniform(-0.5, 0.8, len(idx) + s)
    sol = least_squares(full, x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=20000)
    if np.max(np.abs(sol.fun)) < 1e-13 and np.max(np.abs(sol.x)) < 5:
        best = sol.x
        break
assert best is not None, "no method found"
A, b = unpack(best)
c = A.sum(1)
print("spine residual max", np.max(np.abs(spine_res(A, b))), " b^T(Ac)^2 - 1/20 =", b @ (A @ c) ** 2 - 1 / 20)
print("max|coef|", np.max(np.abs(best)), " c =", np.round(c, 4))


def rk(f, y0, T, n):
    h, y, t = T / n, np.array(y0, float), 0.0
    for _ in range(n):
        K = []
        for i in range(s):
            Y = y + h * sum(A[i, j] * K[j] for j in range(i))
            K.append(f(t + c[i] * h, Y))
        y = y + h * sum(b[i] * K[i] for i in range(s))
        t += h
    return y


d = 5
M0, M1, M2 = (rng.standard_normal((d, d)) * 0.5 for _ in range(3))
lin = lambda t, y: (M0 + np.sin(t) * M1 + np.cos(2 * t) * M2) @ y  # noncommuting, time-dependent
nonlin = lambda t, y: np.array([y[1], -np.sin(y[0]) - 0.3 * y[1] * y[0] ** 2])  # autonomous nonlinear
for name, f, y0 in [("linear non-autonomous", lin, rng.standard_normal(d)), ("nonlinear", nonlin, [1.0, 0.5])]:
    ref = solve_ivp(f, (0, 1), y0, method="DOP853", rtol=1e-14, atol=1e-14).y[:, -1]
    errs = [np.linalg.norm(rk(f, y0, 1.0, n) - ref) for n in (10, 20, 40, 80)]
    rates = [np.log2(errs[k] / errs[k + 1]) for k in range(3)]
    print(f"{name}: errors {['%.2e' % e for e in errs]}  observed orders {['%.2f' % r for r in rates]}")
