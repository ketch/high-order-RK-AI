"""Step 5: small exact lemmas of the valuation-two analysis and of the flag arguments (README Sec. 8)."""
import itertools as it
import sympy as S
from s8lib import b, t, Fpoly, Jt

x, p_, n2, y, z, v_, d_ = S.symbols('x p n2 y z v d')

# (1) I-beta, V in t^2 P (unit opening scale): n_{j+1} = x n_j + p j (j >= 2), 5 n4 - 6 n5 + 2 n6 = 0.
n = {2: n2}
for j in range(2, 6):
    n[j + 1] = S.expand(x * n[j] + p_ * j)
cons = S.expand(5 * n[4] - 6 * n[5] + 2 * n[6])
# check: N(J^2 q) for q = t^2 (t-1)^2 is (n4/12 - n5/10 + n6/30)
q = t**2 * (t - 1)**2
J2q = S.Poly(S.expand(Jt(Jt(q))), t)
assert S.expand(sum(J2q.coeff_monomial(t**j) * n[j] for j in (4, 5, 6)) * 60 - cons) == 0
sol = S.solve(cons, n2)
# n2 is determined unless the coefficient of n2 in cons vanishes
cn2 = S.Poly(cons, n2).coeff_monomial(n2)
print('I-beta: coefficient of n2 in the J^2 q equation:', S.factor(cn2))
nn = {j: S.factor(S.expand(n[j].subs(n2, sol[0]) * cn2)) for j in range(2, 7)}  # scaled by cn2
print('I-beta family n_j (times that coefficient, p = 1):', {j: S.factor(nn[j].subs(p_, 1)) for j in nn})
rows = [[S.Integer(j) for j in range(2, 6)], [nn[j] for j in range(2, 6)],
        [S.expand(nn[j + 1] / (j + 1)) for j in range(2, 6)]]
M = S.Matrix(rows).subs(p_, 1)
mins = [S.expand(M[:, list(cc)].det()) for cc in it.combinations(range(4), 3)]
g = S.Poly(S.gcd_list(mins), x)
print('I-beta: gcd of 3x3 minors =', S.factor(g.as_expr()))
# exceptional x = -4/3 type values where cn2 = 0: list them
print('I-beta: x with zero n2-coefficient:', S.solve(cn2, x))
for xs in S.solve(cn2, x):
    # then n2 free and cons forces p:
    ce = S.expand(cons.subs(x, xs))
    print('  at x =', xs, 'constraint', S.factor(ce))
    # the constraint is then linear in p only; solve it and test the rank of the three rows
    ps = S.solve(ce, p_)
    nx = {j: S.expand(n[j].subs(x, xs).subs(p_, ps[0] if ps else p_)) for j in range(2, 7)}
    Mx = S.Matrix([[S.Integer(j) for j in range(2, 6)], [nx[j] for j in range(2, 6)],
                   [S.expand(nx[j + 1] / (j + 1)) for j in range(2, 6)]])
    print('    p =', ps, 'n_j =', nx, 'rank of the three rows (n2 generic):', Mx.rank(simplify=True))
# (2) II-alpha, V in t^2 P: rows N7 = u(y) - a u(1), thN7 = N7(t u'), N9 = u'(y) - a u'(1) + z u'(0)
a = y**3 * (6 * y**2 - 15 * y + 10)
R = S.Matrix([[y**j - a for j in range(2, 6)], [j * (y**j - a) for j in range(2, 6)],
              [j * y**(j - 1) - a * j for j in range(2, 6)]])
mins = [S.factor(R[:, list(cc)].det()) for cc in it.combinations(range(4), 3)]
g2 = S.Poly(S.gcd_list([S.expand(mm) for mm in mins]), y)
print('II-alpha (rows N7, th N7, N9 on t^2..t^5): gcd of 3x3 minors =', S.factor(g2.as_expr()))
# README's version: span of y^j - a, j y^j, j
R2 = S.Matrix([[y**j - a for j in range(2, 6)], [j * y**j for j in range(2, 6)], [S.Integer(j) for j in range(2, 6)]])
g3 = S.Poly(S.gcd_list([S.expand(R2[:, list(cc)].det()) for cc in it.combinations(range(4), 3)]), y)
print("II-alpha README rows y^j-a, j y^j, j: gcd of minors =", S.factor(g3.as_expr()))
# (3) m = 2: t F' not in S_F, (t^2 - t) F' in S_F (units k = 1); m = 1: V = <F, tF'>
for m in (1, 2):
    F = Fpoly(m)
    SF = [F, S.expand(t * F), Jt(F)]
    def inspan(P, basis):
        cs = S.symbols('a0:%d' % len(basis))
        e = S.Poly(S.expand(P - sum(ci * bi for ci, bi in zip(cs, basis))), t)
        sol = S.solve(e.coeffs(), cs, dict=True)
        return sol
    w = S.expand((t**2 - t) * S.diff(F, t))
    print('m', m, '(t^2-t)F\' in S_F:', bool(inspan(w, SF)))
    s2 = inspan(S.expand(t * S.diff(F, t)), SF)
    print('m', m, "tF' in S_F for generic b:", s2)
# (4) m = 2 II-beta with every member vanishing through 10: need A+B = 0; shown by the two facts above.
print('done')
