"""Own exact test of the fixed functional nu(t^x) = x! 2^(x^2) of RKGen/Lemma3.lean (gL_nu).
1. gL_nu_eval: nu(J^L(t^b F)) = 2^((b+L)^2) (D^b(t^b Q))(4^(b+L)), Q = gL_twist F, random F (exact).
2. gL_lemma3 / gL_l3_dual: the functionals f(0) and f -> nu(J^(m+l)(t^b f)), l + b <= H, restricted to P_i,
   have rank i+1 for every i <= T(H+1) (and rank < i+1 for i = T(H+1)+1: negative control), m, H <= MAX.
3. psi_1(t) = nu(J^(h'-1) t) != 0 for h' >= 1.
Usage: python3 test_lemma3_nu.py MAX"""
import random, sys
from fractions import Fraction as Fr
from math import factorial
import sympy

def nu_mono(x): return factorial(x) * 2 ** (x * x)
def J_pow_mono(L, k):  # J^L t^k = k!/(k+L)! t^(k+L)
    return Fr(factorial(k), factorial(k + L)), k + L
def nu_JL_poly(L, coeffs):  # coeffs: dict power -> coeff
    s = Fr(0)
    for k, c in coeffs.items():
        f, d = J_pow_mono(L, k)
        s += c * f * nu_mono(d)
    return s

random.seed(1)
t = sympy.symbols("t")
for trial in range(30):
    deg = random.randint(0, 6); L = random.randint(0, 5); b = random.randint(0, 5)
    F = {d: Fr(random.randint(-9, 9), random.randint(1, 5)) for d in range(deg + 1)}
    lhs = nu_JL_poly(L, {d + b: c for d, c in F.items()})
    Q = sum(sympy.Rational(c.numerator, c.denominator) * factorial(d) * 2 ** (d * d) * t ** d for d, c in F.items())
    rhs = 2 ** ((b + L) ** 2) * sympy.diff(t ** b * Q, t, b).subs(t, 4 ** (b + L))
    assert sympy.Rational(lhs.numerator, lhs.denominator) == sympy.nsimplify(rhs), (trial, lhs, rhs)
print("gL_nu_eval identity: 30 random cases hold")

MAX = int(sys.argv[1])
def rank_family(m, H, i):
    rows = [[Fr(1)] + [Fr(0)] * i]  # f(0)
    for l in range(H + 1):
        for b in range(H + 1 - l):
            rows.append([nu_JL_poly(m + l, {d + b: Fr(1)}) for d in range(i + 1)])
    return sympy.Matrix(rows).rank()
fails = []
for H in range(0, MAX + 1):
    T = (H + 1) * (H + 2) // 2
    for m in range(0, MAX + 1):
        for i in range(0, T + 1):
            if rank_family(m, H, i) != i + 1:
                fails.append((m, H, i))
        if rank_family(m, H, T + 1) == T + 2:
            fails.append(("negative control passed unexpectedly", m, H))
print("rank i+1 for all i <= T(H+1), m,H <= %d; rank deficient at i = T(H+1)+1; failures:" % MAX, fails)
assert all(nu_JL_poly(h - 1, {1: Fr(1)}) != 0 for h in range(1, 40))
print("psi_1(t) != 0 for h' = 1..39")
