"""Own check of the I-beta valuation-two claim in README Section 8 (gcd x^2(x-1)^2 of the three-row minors)."""
import sympy as S, itertools as it
x = S.symbols('x')
P = {2: S.Integer(1)}; D = {2: S.Integer(0)}
for j in range(2, 6):
    P[j+1] = S.expand(x*P[j]); D[j+1] = S.expand(x*D[j] + j)
L = lambda V: 2*V[6] - 6*V[5] + 5*V[4]
LP, LD = L(P), L(D)
print("[X] gcd(L(P),L(D)) =", S.gcd(LP, LD))
n = {j: S.expand(P[j]*LD - D[j]*LP) for j in range(2, 7)}
assert S.expand(L(n)) == 0
M = S.Matrix([[j for j in range(2, 6)], [n[j] for j in range(2, 6)], [n[j+1]/(j+1) for j in range(2, 6)]])
g = 0
for cols in it.combinations(range(4), 3):
    g = S.gcd(g, S.expand(M.extract([0, 1, 2], list(cols)).det()))
print("[X] gcd of three-row minors:", S.factor(g))
print("    at x=0: n_2..n_6 =", [n[j].subs(x, 0) for j in range(2, 7)])
print("    at x=1: n_j/(j(j-1)) =", [n[j].subs(x, 1)/(j*(j-1)) for j in range(2, 7)])
print("    all n_j vanish only where:", S.factor(S.gcd(S.gcd(n[2], n[3]), S.gcd(n[4], S.gcd(n[5], n[6])))))
