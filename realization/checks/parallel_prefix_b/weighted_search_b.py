"""Checker B: random search for weighted generalized tableaux (PREFIX_LEMMA.md, Theorem 2).
Unknowns: strictly lower triangular A (n x n), c (n), eta (n, free: zero entries allowed), beta (n).
Residuals: (beta w(A,C) eta - <omega_a Q_w>) / <omega_a Q_w> for all words |w| <= q-1, and A eta - C eta.
Theorem 2 says: none exists with n < L(q). Expect 0 successes at n = L(q)-1; n = L(q) is a feasibility control.
Usage: python3 weighted_search_b.py q a n starts seed. Success: max |residual| < 1e-10 and max |entry| < 1e4.
Float64 least squares (scipy, trust-region reflective off: method='lm'). Numerical evidence only."""
import sys, itertools, numpy as np
from math import factorial
from scipy.optimize import least_squares
q, a, n, starts, seed = map(int, sys.argv[1:6])
rng = np.random.default_rng(seed)
words = [''.join(w) for r in range(q) for w in itertools.product('AC', repeat=r)]
def target(w):
    c = 1.0; d = 0
    for x in reversed(w):
        if x == 'A': c /= (d + 1)
        d += 1
    return c * factorial(d) / factorial(d + a + 1)   # <omega_a t^d> = d!/(d+a+1)!
tg = np.array([target(w) for w in words])
il = np.tril_indices(n, -1); na = len(il[0])
def unpack(x):
    A = np.zeros((n, n)); A[il] = x[:na]; c = x[na:na + n]; eta = x[na + n:na + 2 * n]; beta = x[na + 2 * n:]
    return A, c, eta, beta
def res(x):
    A, c, eta, beta = unpack(x)
    cols = {'': eta}
    for w in words[1:]:
        y = cols[w[1:]]; cols[w] = A @ y if w[0] == 'A' else c * y
    r1 = np.array([beta @ cols[w] for w in words]) / tg - 1
    return np.concatenate([r1, A @ eta - c * eta])
succ = 0; best = np.inf; nearmiss = 0
for k in range(starts):
    x0 = np.concatenate([rng.normal(0, 0.5, na), rng.uniform(0, 1, n), 1 + rng.normal(0, 0.3, n), rng.normal(1.0 / n, 0.3, n)])
    try:
        sol = least_squares(res, x0, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
    except Exception as e:
        continue
    r = np.max(np.abs(res(sol.x))); mx = np.max(np.abs(sol.x)); best = min(best, r)
    if r < 1e-10 and mx < 1e4: succ += 1
    elif r < 1e-10: nearmiss += 1
print(f"q={q} a={a} n={n} starts={starts}: successes {succ}, residual<1e-10 but max entry >= 1e4: {nearmiss}, best max residual {best:.2e}", flush=True)
