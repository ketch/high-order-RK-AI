"""Explicit certificate for the epsilon-product step of case 10 (Butcher 1985, p. 535).

With the moment values (generic (R, S) form, see butcher1985_cases.py) we find polynomials
lam1, lam2 in Q[n, c4, c6, c9, c10, R, S] with
   (F1 F2 - F3 F4 + (n+1) e6 e9 e10 H0 H3) * (n+8)!^2 = lam1 * H1 (n+8)! + lam2 * H2 (n+8)!
and print their denominators (only constants and factors n+k are allowed).
Run: python3 butcher1985_case10_cert.py > butcher1985_case10_cert.log
"""
import sympy as sp
from butcher1985_engine import n, F, Op, I, A, C, shift, evaluate

c4, c6, c9, c10, R, S = sp.symbols('c4 c6 c9 c10 Rg Sg')
D = R * A + S * I
Hs = [A * A * A * A, A * A * A, A * A, A]
H = [sp.expand(evaluate(h * shift(c4) * D)[0] / F) for h in Hs]
ops = [(c10 * I - C) * A * A * A * shift(c4) * D,
       (c10 * I - C) * (c9 * I - C) * A * (c6 * I - C) * shift(c4) * D,
       (c10 * I - C) * (c9 * I - C) * A * A * shift(c4) * D,
       (c10 * I - C) * A * A * (c6 * I - C) * shift(c4) * D]
Fv = [sp.expand(evaluate(o)[0] / F) for o in ops]
e6, e9, e10 = 1 - c6, 1 - c9, 1 - c10
target = sp.expand(Fv[0] * Fv[1] - Fv[2] * Fv[3] + (n + 1) * e6 * e9 * e10 * H[0] * H[3])
# ansatz: lam_i = sum over monomials R^a S^b c4^k (a+b = 1, k <= 3) with coefficients in Q(n)[c6,c9,c10]
mons = [R * c4 ** k for k in range(4)] + [S * c4 ** k for k in range(4)]
X = sp.symbols('x0:16')
lam1 = sum(X[i] * mons[i] for i in range(8))
lam2 = sum(X[8 + i] * mons[i] for i in range(8))
resid = sp.expand(target - lam1 * H[1] - lam2 * H[2])
eqs = sp.Poly(resid, R, S, c4).coeffs()
sol = sp.solve(eqs, X, dict=True)
assert sol, 'no certificate with this ansatz'
sol = sol[0]
free = [x for x in X if x not in sol]
s0 = {x: 0 for x in free}
L1 = sp.factor(lam1.subs(sol).subs(s0)); L2 = sp.factor(lam2.subs(sol).subs(s0))
chk = sp.simplify(sp.expand(target - L1 * H[1] - L2 * H[2]))
print('identity check (should be 0):', chk)
print('lam1 =', L1)
print('lam2 =', L2)
dens = set()
for L in (L1, L2):
    for t in sp.Add.make_args(sp.expand(L)):
        dens.add(sp.factor(sp.denom(sp.together(t))))
print('denominators occurring:', dens)
