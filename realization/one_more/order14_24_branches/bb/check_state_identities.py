"""Consistency of the state relations of gen_bb2.py with README Sec. 3 (table of identities for
I-beta and II-alpha, Hankel minors for I-alpha): parametrize the moments allowed by gen_bb2's
relations and substitute into README's identities.  [X] (exact symbolic check)."""
import sympy as S
c, X, Y, H, nu, lam = S.symbols('c X Y H nu lam')
tab = {'Ib': ([-20, 44, -26, -27, 29], [-87, 125, 116, -188, 32, 2]),
       'IIa': ([-675, 1440, -800, -864, 900], [-4725, 7200, 6480, -11160, 2000, 216])}
def ids(n, st):
    a, b, cc, d, e = n[2], n[3], n[4], n[5], n[6]
    m3 = [cc**3, b*cc*d, b**2*e, a*d**2, a*cc*e]
    m4 = [cc**2*d**2, cc**3*e, b*d**3, b*cc*d*e, b**2*e**2, a*d**2*e]
    return [S.factor(S.expand(sum(x*y for x, y in zip(tab[st][0], m3)))),
            S.factor(S.expand(sum(x*y for x, y in zip(tab[st][1], m4))))]
# I-beta: h_j = n_{j+1} - X n_j = j H c^(j+1) (j=2..5), cut 2 n6 - 6 c n5 + 5 c^2 n4 = 0
n = {2: nu}
for j in range(2, 6):
    n[j + 1] = S.expand(X*n[j] + j*H*c**(j + 1))
sol = S.solve(2*n[6] - 6*c*n[5] + 5*c**2*n[4], nu)
assert len(sol) == 1
n = {j: S.simplify(v.subs(nu, sol[0])) for j, v in n.items()}
print('I-beta identities on gen_bb2 parametrization:', ids(n, 'Ib'))
# II-alpha: n_{j+1}/(j+1) = lam (Y^j - a c^j), a = (Y/c)^3 (6 (Y/c)^2 - 15 Y/c + 10)
a = (Y/c)**3*(6*(Y/c)**2 - 15*Y/c + 10)
n = {j + 1: (j + 1)*lam*(Y**j - a*c**j) for j in range(1, 6)}
# gen_bb2 relations hold:
m = {j: n[j + 1]/(j + 1) for j in range(1, 6)}
assert all(S.simplify(m[j + 2] - (c + Y)*m[j + 1] + c*Y*m[j]) == 0 for j in (1, 2, 3))
assert S.simplify(6*m[5] - 15*c*m[4] + 10*c**2*m[3]) == 0
print('II-alpha identities on gen_bb2 parametrization:', [S.simplify(v) for v in ids(n, 'IIa')])
# I-alpha: m_j = n_j/(j(j-1)) = lam c^j for j=3..6; Hankel minors
m = [lam*c**j for j in range(3, 7)]
print('I-alpha Hankel minors:', [S.expand(m[1]**2 - m[0]*m[2]), S.expand(m[2]**2 - m[1]*m[3]), S.expand(m[0]*m[3] - m[1]*m[2])])
