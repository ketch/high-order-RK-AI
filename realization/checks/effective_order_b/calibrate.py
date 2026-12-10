"""Calibration of eob.py: tree counts, e*e = e^2, composition of RK methods,
ranks of L_n, RK4 (effective order exactly 4), Butcher 1969 (exactly 5)."""
import random
import mpmath as mp
from fractions import Fraction
import eob

mp.mp.dps = 60
NMAX = 10

print("T_n:", [len(eob.trees_of_order(n)) for n in range(1, NMAX + 1)])
print("caterpillars:", [sum(eob.is_caterpillar(t) for t in eob.trees_of_order(n)) for n in range(1, NMAX + 1)])

# e*e = e^2
e = eob.exact(8)
e2 = eob.exact(8, 2)
ee = eob.compose(e, e, 8)
print("max |e*e - e^2| order<=8:", max(abs(ee[t] - e2[t]) for t in ee))

# RK composition: method 1 then method 2 equals the concatenated tableau
random.seed(1)
def rnd_method(s):
    A = [[mp.mpf(random.uniform(-1, 1)) if j < i else mp.mpf(0) for j in range(s)] for i in range(s)]
    b = [mp.mpf(random.uniform(-1, 1)) for _ in range(s)]
    return A, b
A1, b1 = rnd_method(3)
A2, b2 = rnd_method(4)
s1, s2 = 3, 4
A = [[mp.mpf(0)] * (s1 + s2) for _ in range(s1 + s2)]
for i in range(s1):
    for j in range(s1):
        A[i][j] = A1[i][j]
for i in range(s2):
    for j in range(s1):
        A[s1 + i][j] = b1[j]
    for j in range(s2):
        A[s1 + i][s1 + j] = A2[i][j]
b = b1 + b2
a1 = eob.rk_char(A1, b1, 8)
a2 = eob.rk_char(A2, b2, 8)
a12 = eob.rk_char(A, b, 8)
c12 = eob.compose(a1, a2, 8)
print("max |alpha1*alpha2 - alpha(concatenation)| order<=8:", max(abs(c12[t] - a12[t]) for t in c12))
c21 = eob.compose(a2, a1, 8)
print("  (wrong order, for contrast):", max(abs(c21[t] - a12[t]) for t in c21))

# ranks of L_n, full and caterpillar, modulo two primes
for cat in (False, True):
    for n in range(3, NMAX + 1):
        rows, cols, M = eob.L_matrix(n, cat)
        r1 = eob.rank_mod(M, 2**61 - 1)
        r2 = eob.rank_mod(M, 10**9 + 7)
        eob.triangular_plan(n, cat)  # asserts triangular square subsystem
        print(("cat " if cat else "full"), "n=%d rows=%d cols=%d rank=%d,%d" % (n, len(rows), len(cols), r1, r2))


def report(name, A, b, pmax, cat=False):
    s = len(b)
    alpha = eob.rk_char(A, b, pmax)
    beta, res = eob.eff_residuals(alpha, pmax, cat)
    print(name)
    for n in range(1, pmax + 1):
        mx = max(abs(v) for (t, v) in res[n])
        mg = max(abs(v * eob.gamma(t)) for (t, v) in res[n])
        print("  order %d: max|F| = %s  max|gamma F| = %s" % (n, mp.nstr(mx, 5), mp.nstr(mg, 5)))
    return beta, res


F = lambda x: mp.mpf(Fraction(x).numerator) / Fraction(x).denominator
rk4A = [[0, 0, 0, 0], [F('1/2'), 0, 0, 0], [0, F('1/2'), 0, 0], [0, 0, 1, 0]]
rk4A = [[mp.mpf(x) for x in r] for r in rk4A]
rk4b = [F('1/6'), F('1/3'), F('1/3'), F('1/6')]
report("RK4", rk4A, rk4b, 6)

# Butcher 1969, lambda = 1/5, mu = 1/2 (LITERATURE.md): stages 0..4 -> 1..5
z = mp.mpf(0)
bA = [[z] * 5 for _ in range(5)]
bA[1][0] = F('1/5')
bA[2][1] = F('2/5')
bA[3][0] = F('3/16'); bA[3][2] = F('5/16')
bA[4][0] = F('1/4'); bA[4][2] = F('-5/4'); bA[4][3] = mp.mpf(2)
bb = [F('1/6'), z, z, F('2/3'), F('1/6')]
beta, res = report("Butcher 1969", bA, bb, 7)
for n in (2, 3, 4):
    for t in eob.trees_of_order(n):
        print("  beta", t, mp.nstr(beta[t], 15), " 1/beta =", mp.nstr(1 / beta[t], 10) if beta[t] else "")
