"""Exact checks of the formulas in linear_spine.tex.

1. psi(k) = iterated integral equals the closed form prod_j 1/N_j, N_j = sum_{i>=j} (k_i + 1), for all
   sequences of weight <= 7.
2. Theorem 1 (expansion) and the construction in Theorem 2: for a random rational explicit tableau with
   arbitrary c (not A 1) and the nilpotent system of the proof of Theorem 2 (p = 4, d = 2^4), one RK step,
   computed exactly from the stage equations, equals e_0 + sum_k h^{w(k)} Phi(k)/k! e_k, and the exact flow
   equals e_0 + sum_k h^{w(k)} psi(k)/k! e_k.
3. Corollary: with c = A 1, Phi(k, 0) = Phi(k_1..k_{r-1}, k_r + 1) and the same for psi; the number of
   distinct conditions of weight q is 2^(q-2) (q >= 2).
Run: python3 check_expansion.py | tee check_expansion.log  (about 10 s)
"""
import itertools
from math import factorial, prod
import sympy as sp

t, h = sp.symbols("t h")


def seqs(maxw):
    """All sequences k = (k_1..k_r), r >= 1, k_i >= 0, weight r + sum k <= maxw."""
    out = []
    for r in range(1, maxw + 1):
        for k in itertools.product(range(maxw), repeat=r):
            if r + sum(k) <= maxw:
                out.append(k)
    return out


def weight(k):
    return len(k) + sum(k)


def psi_closed(k):
    r = len(k)
    return sp.Rational(1, prod(sum(k[i] + 1 for i in range(j, r)) for j in range(r)))


def psi_integral(k):
    # int_0^1 t^{k1} J t^{k2} J ... J t^{kr} 1 dt, J = integration from 0
    f = sp.Integer(1)
    for kk in reversed(k[1:]):
        f = sp.integrate(t**kk * f, (t, 0, t))
    return sp.integrate(t**k[0] * f, (t, 0, 1))


bad = [k for k in seqs(7) if psi_closed(k) != psi_integral(k)]
print("1. closed form of psi vs iterated integral, %d sequences of weight <= 7: mismatches %d" % (len(seqs(7)), len(bad)))

# ---- 2. exact one-step check
p, s = 4, 4
S = [()] + seqs(p)
pos = {k: i for i, k in enumerate(S)}
d = len(S)
Mk = []
for kk in range(p):
    Mmat = sp.zeros(d, d)
    for sig in S:
        new = (kk,) + sig
        if new in pos:
            Mmat[pos[new], pos[sig]] = 1
    Mk.append(Mmat)
Mt = lambda tau: sum((tau**kk / factorial(kk) * Mk[kk] for kk in range(p)), sp.zeros(d, d))
import random
random.seed(3)
A = sp.zeros(s, s)
for i in range(s):
    for j in range(i):
        A[i, j] = sp.Rational(random.randint(-9, 9), random.randint(1, 9))
b = sp.Matrix([sp.Rational(random.randint(-9, 9), random.randint(1, 9)) for _ in range(s)])
c = sp.Matrix([sp.Rational(random.randint(0, 9), 9) for _ in range(s)])  # NOT A 1
y0 = sp.zeros(d, 1); y0[pos[()]] = 1
K = []
for i in range(s):
    Yi = y0 + h * sum((A[i, j] * K[j] for j in range(i)), sp.zeros(d, 1))
    K.append(sp.expand(Mt(c[i] * h) * Yi))
y1 = sp.expand(y0 + h * sum((b[i] * K[i] for i in range(s)), sp.zeros(d, 1)))
C = sp.diag(*c)
one = sp.ones(s, 1)


def Phi(k):
    v = one
    for kk in reversed(k[1:]):
        v = A * (C**kk * v)
    return (b.T * C**k[0] * v)[0]


pred = y0 + sp.Matrix([h**weight(k) * Phi(k) / prod(factorial(x) for x in k) if k else 0 for k in S])
print("2a. RK step (c != A1, exact) minus predicted expansion: max |diff| =",
      max(abs(sp.simplify(e)) for e in (y1 - pred)))
# exact flow: Picard iteration terminates (products of weight > p vanish)
y = y0
for _ in range(p + 1):
    tau = sp.symbols("tau")
    integrand = (Mt(tau) * y.subs(h, tau))
    y = y0 + integrand.applyfunc(lambda e: sp.integrate(e, (tau, 0, h)))
predx = y0 + sp.Matrix([h**weight(k) * psi_closed(k) / prod(factorial(x) for x in k) if k else 0 for k in S])
print("2b. exact flow minus predicted expansion: max |diff| =",
      max(abs(sp.simplify(sp.expand(e))) for e in (y - predx)))

# ---- 3. corollary with c = A 1
c2 = A * one
C2 = sp.diag(*c2)


def Phi2(k):
    v = one
    for kk in reversed(k[1:]):
        v = A * (C2**kk * v)
    return (b.T * C2**k[0] * v)[0]


ok = all(Phi2(k + (0,)) == Phi2(k[:-1] + (k[-1] + 1,)) and psi_closed(k + (0,)) == psi_closed(k[:-1] + (k[-1] + 1,))
         for k in seqs(5))
print("3a. with c = A1: Phi and psi agree on (k, 0) and (k_1..k_r + 1) for all k of weight <= 5:", ok)
for q in range(1, 9):
    n_all = sum(1 for k in seqs(q) if weight(k) == q)
    n_spine = sum(1 for k in seqs(q) if weight(k) == q and (len(k) == 1 or k[-1] >= 1))
    print("3b. weight %d: %3d sequences, %3d distinct conditions (spine trees)" % (q, n_all, n_spine))
