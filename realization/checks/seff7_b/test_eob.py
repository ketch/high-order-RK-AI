"""Tests of eob.py (checker B, seff7). Run: python3 test_eob.py"""
import sys, os, glob
from fractions import Fraction
import numpy as np
import mpmath as mp
from scipy.optimize import least_squares
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eob

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'effective_order', 'methods')

# 1. tree counts
lev = eob.trees_upto(8)
print('tree counts', [len(l) for l in lev])
assert [len(l) for l in lev] == [1, 1, 2, 4, 9, 20, 48, 115]

# 2. e*e = 2^|t| / gamma(t), exactly
e = {t: Fraction(1, eob.gamma(t)) for l in lev[:7] for t in l}
for l in lev[:7]:
    for t in l:
        assert eob.product_exact(e, e, t) == Fraction(2 ** eob.order(t), eob.gamma(t))
print('e*e = e^2 exactly on all trees of order <= 7')

# 3. composition of two RK methods: character of "method 1 then method 2" = alpha1 * alpha2
rng = np.random.default_rng(1)
def alpha_dict(A, b, trees):
    al = {}; Phi = {}
    for l in trees:
        for t in l:
            P = np.ones(len(b))
            for c in t:
                P = P * (A @ Phi[c])
            Phi[t] = P; al[t] = b @ P
    return al
s1, s2 = 3, 4
A1 = np.tril(rng.normal(size=(s1, s1)), -1); b1 = rng.normal(size=s1)
A2 = np.tril(rng.normal(size=(s2, s2)), -1); b2 = rng.normal(size=s2)
A = np.zeros((s1 + s2, s1 + s2)); A[:s1, :s1] = A1; A[s1:, :s1] = b1[None, :]; A[s1:, s1:] = A2
b = np.concatenate([b1, b2])
a1 = alpha_dict(A1, b1, lev[:7]); a2 = alpha_dict(A2, b2, lev[:7]); a12 = alpha_dict(A, b, lev[:7])
err = max(abs(eob.product_exact(a1, a2, t) - a12[t]) for l in lev[:7] for t in l)
print('composition check max error', err)
assert err < 1e-10

# 4. Jacobian vs central differences
S = eob.System(7, 7)
th = rng.normal(size=S.n) * 0.5
J = S.jac(th); Jfd = np.zeros_like(J); h = 1e-6
for k in range(S.n):
    d = np.zeros(S.n); d[k] = h
    Jfd[:, k] = (S.resid(th + d) - S.resid(th - d)) / (2 * h)
print('Jacobian rel. error', np.abs(J - Jfd).max() / np.abs(J).max(), 'm, n =', S.m, S.n)
assert np.abs(J - Jfd).max() / np.abs(J).max() < 1e-7

# 5. high-precision residual at stored methods with the stored beta
mp.mp.dps = 150
def hp_resid(fn, p):
    s, Ad, bd, betad = eob.read_method(fn)
    A = [[mp.mpf(Ad.get((i + 1, j + 1), '0')) for j in range(s)] for i in range(s)]
    bb = [mp.mpf(bd[i + 1]) for i in range(s)]
    trees = eob.trees_upto(p)
    al = {}; Phi = {}
    for l in trees:
        for t in l:
            P = [mp.mpf(1)] * s
            for c in t:
                AP = [mp.fsum(A[i][j] * Phi[c][j] for j in range(s)) for i in range(s)]
                P = [P[i] * AP[i] for i in range(s)]
            Phi[t] = P; al[t] = mp.fsum(bb[i] * P[i] for i in range(s))
    be = {t: mp.mpf(betad.get(t, '0')) for l in trees for t in l}
    be[()] = mp.mpf(0)
    for t in trees[-1]:
        be[t] = mp.mpf(0)
    ee = {t: mp.mpf(1) / eob.gamma(t) for l in trees for t in l}
    return max(abs(eob.gamma(t) * (eob.product_exact(al, be, t) - eob.product_exact(be, ee, t)))
               for l in trees for t in l), s, Ad, bd, betad
for fn, p in [('s8_p7_eff_p7s8A_1.txt', 7), ('s8_p7_eff_p7s8A_9.txt', 7), ('s6_p6_eff_p6test_1.txt', 6),
              ('s6_p6_eff_p6test_5.txt', 6)]:
    r, *_ = hp_resid(os.path.join(ROOT, fn), p)
    print('stored', fn, 'p =', p, 'max gamma*|residual| with stored beta (150 digits):', mp.nstr(r, 3))
    assert r < 1e-80

# 6. Float64: fix (A, b) from a stored method, solve for beta only, compare with the stored beta
def beta_only(fn, p, use_stored_start=True):
    s, Ad, bd, betad = eob.read_method(fn)
    fix = {(i, j): float(Ad.get((i, j), '0')) for i in range(2, s + 1) for j in range(1, i)}
    S = eob.System(s, p, fix=fix)
    A0 = np.zeros((s, s)); b0 = np.array([float(bd[i + 1]) for i in range(s)])
    th0 = S.theta_from(A0, b0, {})
    # b also fixed: optimize beta only
    nb = S.nbeta
    def f(x):
        th = th0.copy(); th[S.nAb:] = x; return S.resid(th)
    def jf(x):
        th = th0.copy(); th[S.nAb:] = x; return S.jac(th)[:, S.nAb:]
    sol = least_squares(f, np.zeros(nb), jac=jf, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15)
    stored = np.array([float(betad.get(t, '0')) for t in S.btrees])
    return np.abs(sol.fun).max(), np.abs(sol.x - stored).max() if betad else None
for fn, p in [('s8_p7_eff_p7s8A_1.txt', 7), ('s6_p6_eff_p6test_1.txt', 6), ('s6_p6_eff_p6test_1.txt', 7)]:
    r, d = beta_only(os.path.join(ROOT, fn), p)
    print('beta-only LM', fn, 'at p =', p, ': residual', '%.2e' % r, ' max|beta - stored beta|',
          'n/a' if d is None else '%.2e' % d)
