"""Checker B (o14_bb_inputs_b), item 1: the polynomial steps of the hand exclusions of the opening guard factors in
bb/README.md ("Moments of the scalar identity", "I-beta and II-alpha with nonzero normalized nodes").  Own SymPy code.

Normalized rows (bb/README):  row_j = j(j-1) D T n_{j-2} + j [D s - (j+1)(D+T)] n_{j-1} + [(j+1)(j+2-s) - beta] n_j.
High moments (derived from README Section 3 in src_own.jl / degrees.jl, agreed with the kernel derivation):
  I-beta:  v_j = P_j L(W) - W_j L(P), P_2 = 1, W_2 = 0, P_{j+1} = a P_j, W_{j+1} = a W_j + j, L(v) = 2v_6 - 6v_5 + 5v_4
  II-alpha: v_j = j (a^{j-1} - A), A = a^3 (6a^2 - 15a + 10)
"""
import sympy as sp

a, D, T, s, beta, X, j = sp.symbols('a D T s beta X j')


def row(jj, n):
    return sp.expand(jj * (jj - 1) * D * T * n[jj - 2] + jj * (D * s - (jj + 1) * (D + T)) * n[jj - 1]
                     + ((jj + 1) * (jj + 2 - s) - beta) * n[jj])


P = {2: sp.Integer(1)}; W = {2: sp.Integer(0)}
for k in range(2, 6):
    P[k + 1] = sp.expand(a * P[k]); W[k + 1] = sp.expand(a * W[k] + k)
L = lambda v: sp.expand(2 * v[6] - 6 * v[5] + 5 * v[4])
vIb = {k: sp.expand(P[k] * L(W) - W[k] * L(P)) for k in range(2, 7)}
A = a**3 * (6 * a**2 - 15 * a + 10)
vIIa = {k: sp.expand(k * (a**(k - 1) - A)) for k in range(2, 7)}

out = []
# I-beta, a = 1: the high moments are proportional to j(j-1)
r1 = {k: vIb[k].subs(a, 1) for k in range(2, 7)}
ratio = [sp.nsimplify(r1[k] / (k * (k - 1))) for k in range(2, 7)]
out.append(("I-beta a = 1: v_j / (j(j-1)) for j = 2..6", ratio))
# then row_j / (j(j-1)) = Q(j), a polynomial of degree two in j with leading coefficient (1-D)(1-T)
n = {k: k * (k - 1) for k in range(0, 7)}
Qj = sp.expand(D * T * (j - 2) * (j - 3) - (D + T) * (j + 1) * (j - 2) + D * s * (j - 2) - (j + 1) * s - beta + (j + 1) * (j + 2))
ok = all(sp.expand(row(k, n) - k * (k - 1) * Qj.subs(j, k)) == 0 for k in range(4, 7))
out.append(("I-beta a = 1: row_j = j(j-1) Q(j) for j = 4, 5, 6", ok))
out.append(("I-beta a = 1: leading coefficient of Q in j", sp.factor(sp.Poly(Qj, j).LC())))
# I-beta: L(P) = a^2 (2a^2 - 6a + 5); gcd(L(P), L(W)) = 1
out.append(("I-beta: L(P), L(W)", (sp.factor(L(P)), sp.factor(L(W)), sp.gcd(L(P), L(W)))))
# on 2a^2 - 6a + 5 = 0 the five moments are L(W) P_j = L(W) a^{j-2}: the pure direction n_j ~ X^{j-1}
# pure direction: rows 4, 5, 6 with n_k = X^{k-1}, divided by X^{j-3}, give a quadratic in j
npure = {k: X**(k - 1) for k in range(0, 7)}
qpure = sp.expand(j * (j - 1) * D * T + j * (D * s - (j + 1) * (D + T)) * X + ((j + 1) * (j + 2 - s) - beta) * X**2)
ok = all(sp.expand(row(k, npure) - X**(k - 3) * qpure.subs(j, k)) == 0 for k in range(3, 7))
out.append(("pure direction: row_j = X^(j-3) q(j) for j = 3..6", ok))
out.append(("pure direction: leading coefficient of q in j", sp.factor(sp.Poly(qpure, j).LC())))
# II-alpha: content of the high moments, and on 6a^2 - 15a + 10 = 0 the moments are j a^{j-1}
out.append(("II-alpha: content of the five moments", sp.factor(sp.gcd_list([vIIa[k] for k in range(2, 7)]))))
nd = {k: k * X**(k - 1) for k in range(1, 7)}
# rows 4..6 divided by j X^{j-1}: polynomial of degree <= 2 in j (X = a)
qd = sp.expand((j - 1) * D * T * (j - 2) / X**2 + (D * s - (j + 1) * (D + T)) * (j - 1) / X + ((j + 1) * (j + 2 - s) - beta))
ok = all(sp.simplify(row(k, {**nd, 0: 0}) - k * X**(k - 1) * qd.subs(j, k)) == 0 for k in range(3, 7))
out.append(("II-alpha on 6a^2-15a+10 = 0: row_j = j X^(j-1) q(j) for j = 3..6 (X = a)", ok))
out.append(("II-alpha: degree of q in j", sp.degree(sp.expand(qd * X**2), j)))
for name, val in out:
    print("[X]", name, ":", val)
