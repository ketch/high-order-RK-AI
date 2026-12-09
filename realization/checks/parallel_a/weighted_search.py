"""Falsification test for Theorem 2 of PREFIX_LEMMA.md (numerical, float64, not a proof).
Search for weighted generalized tableaux (A strictly lower triangular, C = diag(c), eta, beta) of order q with weight
omega_a = (1-t)^a/a!: residuals A eta - C eta and beta w eta - <omega_a Q_w> for all words |w| <= q-1.
Theorem 2 says n >= L(q); with n = L(q)-1 the search must fail; with n = L(q) (or more) it is a control.
Unknowns: A (strict lower), c, eta, beta; scipy least_squares (LM) from random normal starts.
Usage: python3 weighted_search.py q a n starts seed"""
import sys, itertools, math
import numpy as np
from scipy.optimize import least_squares
from fractions import Fraction
q, a, n, starts, seed = map(int, sys.argv[1:6])
words = [w for k in range(q) for w in itertools.product('AC', repeat=k)]
def val(w):
    coef, d = Fraction(1), 0
    for x in reversed(w):
        if x == 'A': coef /= (d + 1)
        d += 1
    return float(coef * Fraction(math.factorial(d), math.factorial(d + a + 1)))
target = np.array([val(w) for w in words])
il = np.tril_indices(n, -1); nA = len(il[0])
def unpack(x):
    A = np.zeros((n, n)); A[il] = x[:nA]
    c = x[nA:nA + n]; eta = x[nA + n:nA + 2 * n]; beta = x[nA + 2 * n:]
    return A, c, eta, beta
def res(x):
    A, c, eta, beta = unpack(x)
    r = [A @ eta - c * eta]
    out = []
    for w in words:
        v = eta.copy()
        for l in reversed(w):
            v = A @ v if l == 'A' else c * v
        out.append(beta @ v)
    r.append(np.array(out) - target)
    return np.concatenate(r)
rng = np.random.default_rng(seed)
best = np.inf; nsucc = 0
for k in range(starts):
    x0 = rng.normal(0, 1, nA + 3 * n)
    try:
        sol = least_squares(res, x0, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=1500)
    except Exception as e:
        continue
    r = np.max(np.abs(sol.fun))
    best = min(best, r)
    if r < 1e-10 and np.max(np.abs(sol.x)) < 1e4: nsucc += 1
print(f"q={q} a={a} n={n} (L(q)={3*q//2-2 if q%2==0 else 3*(q-1)//2}): {len(words)} word conditions, "
      f"{starts} starts, successes (max residual < 1e-10, |x| < 1e4): {nsucc}, smallest max residual {best:.2e}")
