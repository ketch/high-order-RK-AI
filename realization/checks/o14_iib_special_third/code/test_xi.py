"""Positive control: Xi from the functional definition (xipsi.py) equals the moment-coordinate formula of
lem:bb-det (rows y, z, Sigma y, Sigma z, Sigma_2 y, Sigma_2 z) at random rational data (exact over Q)."""
import random
from fractions import Fraction
import sympy as sp
from series import NF, LS
import xipsi

TH = [None, 54, -675, 3300, -7425, 7722, -3003]
random.seed(7)
K = NF([0, 1])
P = 10**6
ok = True
for trial in range(3):
    nu = [None] + [Fraction(random.randint(-9, 9), random.randint(1, 5)) for _ in range(6)]
    c = Fraction(random.randint(1, 9), random.randint(1, 7))
    T = Fraction(random.randint(-9, 9), random.randint(1, 5))
    s = Fraction(random.randint(-9, 9), random.randint(1, 5))
    L = lambda q: LS.const(K, K(q), P)
    out = xipsi.compute([None] + [L(x) for x in nu[1:]], L(c), L(T), L(s), L(1), LS(K, P, [], P), want_psi=False)
    xi_f = out['Xi'].coeff(0).to_fractions()[0]
    # moment formula
    w = c * T          # 1 - omega_1
    y = [None] + [c**(j - 1) * nu[j] for j in range(1, 7)]
    y[0] = sum(TH[j] * y[j] for j in range(1, 7))
    z = [None] + [j * w * y[j - 1] - j * y[j] for j in range(1, 7)]
    z[0] = sum(TH[j] * z[j] for j in range(1, 7))
    Sig = lambda v: [j * v[j - 1] for j in range(1, 7)]
    G = [54 * TH[j] + (j + 1) * (TH[j + 1] if j < 6 else 0) for j in range(1, 7)]
    Sig2 = lambda v: [sum(G[j - 1] * v[j] for j in range(1, 7))] + [j * (j - 1) * v[j - 2] for j in range(2, 7)]
    M = [y[1:], z[1:], Sig(y), Sig(z), Sig2(y), Sig2(z)]
    xi_m = sp.Matrix(M).det()
    print('trial', trial, 'functional', xi_f, 'moment formula', xi_m, 'ratio', sp.Rational(xi_f) / xi_m if xi_m else None)
    ok = ok and sp.Rational(xi_f) == xi_m
print('Xi definitions agree' if ok else 'MISMATCH (see ratios)')
