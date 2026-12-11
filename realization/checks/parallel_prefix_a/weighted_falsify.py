"""Checker A (parallel_prefix_a): numerical falsification test of Theorem 2 of PREFIX_LEMMA.md.
Weighted generalized tableau (A strictly lower n x n, c, eta, beta) of order q, weight omega_a = (1-t)^a/a!:
residuals A eta - C eta = 0 and (beta w eta - <omega_a Q_w>) / <omega_a Q_w> for all words |w| <= q-1.
Theorem 2 says n >= L(q); we try n = L(q)-1 (should fail) and n = L(q) (control) from random starts,
scipy least_squares (LM, finite-difference Jacobian).  Evidence only, not a proof.
Usage: python3 weighted_falsify.py q n a starts seed"""
import sys, itertools, time
import numpy as np
from math import factorial
from fractions import Fraction
from scipy.optimize import least_squares

q, n, a, starts, seed = map(int, sys.argv[1:6])
words = [w for k in range(q) for w in itertools.product('AC', repeat=k)]
def target(w):
    coef, d = Fraction(1), 0
    for x in reversed(w):
        if x == 'A': coef /= (d + 1)
        d += 1
    return float(coef * Fraction(factorial(d), factorial(d + a + 1)))
tg = np.array([target(w) for w in words])
il = np.tril_indices(n, -1); nA = len(il[0])
def unpack(x):
    A = np.zeros((n, n)); A[il] = x[:nA]
    return A, x[nA:nA + n], x[nA + n:nA + 2 * n], x[nA + 2 * n:]
def res(x):
    A, c, eta, beta = unpack(x)
    cols = {(): eta}
    for k in range(1, q):
        for w in itertools.product('AC', repeat=k):
            v = cols[w[1:]]; cols[w] = A @ v if w[0] == 'A' else c * v
    r1 = A @ eta - c * eta
    r2 = np.array([beta @ cols[w] for w in words]) / tg - 1.0
    return np.concatenate([r1, r2])
rng = np.random.default_rng(seed)
nun = nA + 3 * n
best, succ, t0 = np.inf, 0, time.time()
for k in range(starts):
    x0 = rng.normal(0, 1, nun)
    x0[nA:nA + n] = rng.uniform(0, 1, n); x0[nA + n:nA + 2 * n] = 1 + 0.3 * rng.normal(size=n)
    try:
        sol = least_squares(res, x0, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300 * nun)
    except Exception as e:
        continue
    r = np.max(np.abs(res(sol.x))); big = np.max(np.abs(sol.x))
    best = min(best, r)
    if r < 1e-10 and big < 1e4: succ += 1
print(f"q={q} n={n} (L(q)={[None,None,None,None,4,6,7,9,10][q]}) a={a}: unknowns {nun}, residuals {n+len(words)}, "
      f"starts {starts}, successes (max res < 1e-10, |x| < 1e4) {succ}, best max residual {best:.2e}, {time.time()-t0:.0f} s",
      flush=True)
