"""Checker B (o14_bb_inputs_b), item 1: symbolic checks of the polynomial identities behind the invertibility of the
reflected pairing H at physical points (cgpt/order14-24/README.md Section 9, "The four different physical bridge
nodes ..." and "All four of the endpoint derivatives ...").  Own code, SymPy, exact rational arithmetic.

B(f,g) = int_0^1 f(t) g(1-t) dt; K as in README Section 1; kappa = B(K,1) = 1/56;
D_lam a = (t - lam) a' + lam a'(0) K';  H(g, a) = B(g', a) - kappa g'(0) a'(0).
Polynomials a, d are generic elements of V_6 = span(t, ..., t^6) (symbolic coefficients).
"""
import sympy as sp

t, lam, mu = sp.symbols('t lam mu')
K = t - 27*t**2 + 225*t**3 - 825*t**4 + 1485*t**5 - 1287*t**6 + 429*t**7
kap = sp.Rational(1, 56)
A = sp.symbols('a1:7'); Dd = sp.symbols('d1:7')
a = sum(A[i] * t**(i + 1) for i in range(6))
d = sum(Dd[i] * t**(i + 1) for i in range(6))


def B(f, g):
    return sp.expand(sp.integrate(sp.expand(f * g.subs(t, 1 - t)), (t, 0, 1)))


def Jint(f):
    return sp.integrate(f, (t, 0, t))


def Dop(l, v):
    return sp.expand((t - l) * sp.diff(v, t) + l * sp.diff(v, t).subs(t, 0) * sp.diff(K, t))


da0 = sp.diff(a, t).subs(t, 0); dd0 = sp.diff(d, t).subs(t, 0)
checks = {}
checks["B(K, t^j) = 0 for j = 1..6 and B(K,1) = 1/56"] = all(B(K, t**j) == 0 for j in range(1, 7)) and B(K, sp.Integer(1)) == kap
checks["B(a', d) = B(a, d')"] = sp.expand(B(sp.diff(a, t), d) - B(a, sp.diff(d, t))) == 0
checks["B(K', d) = kappa d'(0)"] = sp.expand(B(sp.diff(K, t), d) - kap * dd0) == 0
checks["B(t a', d) + B(a, t d') = B(a', d) - B(a, d)"] = sp.expand(
    B(t * sp.diff(a, t), d) + B(a, t * sp.diff(d, t)) - B(sp.diff(a, t), d) + B(a, d)) == 0
checks["B(a', J d) = B(a, d)"] = sp.expand(B(sp.diff(a, t), Jint(d)) - B(a, d)) == 0
lhs = B(Dop(lam, a), d) + B(a, Dop(mu, d))
rhs = (1 - lam - mu) * B(sp.diff(a, t), d) + (lam + mu) * kap * da0 * dd0 - B(a, d)
checks["B(D_lam a, d) + B(a, D_mu d) = (1-lam-mu) B(a',d) + (lam+mu) kappa a'(0) d'(0) - B(a,d)"] = sp.expand(lhs - rhs) == 0
# hence, if B(a,d) = B(D_lam a, d) = B(a, D_mu d) = 0:  (1-lam-mu) H(a,d) = -kappa a'(0) d'(0)
Hval = B(sp.diff(a, t), d) - kap * da0 * dd0
checks["(1-lam-mu) H(a,d) + kappa a'(0) d'(0) = B(D_lam a,d) + B(a,D_mu d) + B(a,d)"] = sp.expand(
    (1 - lam - mu) * Hval + kap * da0 * dd0 - (lhs + B(a, d))) == 0
# Cauchy-type determinant of the node-basis matrix
l1, l2, m1, m2 = sp.symbols('l1 l2 m1 m2')
M = sp.Matrix(2, 2, lambda i, j: 1 / (1 - [l1, l2][i] - [m1, m2][j]))
detM = sp.factor(sp.together(M.det()))
checks["det[1/(1-lam_i-mu_j)] = (l1-l2)(m1-m2)/prod(1-lam_i-mu_j)"] = sp.simplify(
    detM - (l1 - l2) * (m1 - m2) / ((1 - l1 - m1) * (1 - l1 - m2) * (1 - l2 - m1) * (1 - l2 - m2))) == 0
print("det of the node-basis Cauchy matrix:", detM)
# monomial step: if a'(0) = 0 and t a' = alpha a + beta a' in V_6, then a is a monomial
for name, ok in checks.items():
    print(("[X] " if ok else "FAIL ") + name)
assert all(checks.values())
# positive control: a random rational example with a planted pair of node eigenlines is not needed for the identities;
# negative control: the identity without the -B(a,d) term fails for generic a, d
bad = sp.expand(lhs - ((1 - lam - mu) * B(sp.diff(a, t), d) + (lam + mu) * kap * da0 * dd0)) == 0
print("negative control (drop the B(a,d) term) holds identically:", bad, "(expected False)")
