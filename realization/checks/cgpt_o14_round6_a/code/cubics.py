"""Own check of the I-beta and II-alpha opening cubics used by eigenlines.assignments(extra=True).

README Section 3: monomials c^3, bcd, b^2e, ad^2, ace in the moments (a,b,c,d,e) = (v2..v6), coefficients
(-20,44,-26,-27,29) for I-beta and (-675,1440,-800,-864,900) for II-alpha.  We verify that the cubic vanishes
on the parametrized opening moments, also after the physical rescaling v_j -> s^j v_j.
"""
import sympy as sp
x, H, lam, k, s = sp.symbols('x H lam k s')
mon = lambda a, b, c, d, e: [c**3, b*c*d, b*b*e, a*d*d, a*c*e]
def cubic(co, v):
    return sp.expand(sum(ci*m for ci, m in zip(co, mon(*v))))
# I-beta: v_{j+1} = x v_j + j H (j=2..5), 2 v6 - 6 v5 + 5 v4 = 0
v2, Hs = sp.symbols('v2 Hs')
v = {2: v2}
for j in range(2, 6):
    v[j+1] = sp.expand(x*v[j] + j*Hs)
Lin = sp.expand(2*v[6] - 6*v[5] + 5*v[4])
PL, DL = Lin.coeff(v2), Lin.coeff(Hs)
assert sp.expand(PL*v2 + DL*Hs - Lin) == 0
sol = {v2: lam*DL, Hs: -lam*PL}
vb = [sp.expand(v[j].subs(sol)*s**j) for j in range(2, 7)]
assert sp.expand(sp.Poly(2*vb[4]/s**6 - 6*vb[3]/s**5 + 5*vb[2]/s**4, x).as_expr()) == 0
print('I-beta cubic on opening moments:', cubic((-20, 44, -26, -27, 29), vb))
print('I-beta gcd(L(P),L(D)):', sp.gcd(PL, DL))
# II-alpha: v_j = j (k^{j-1} - a), a = k^3 (6k^2 - 15k + 10)
a = k**3*(6*k**2 - 15*k + 10)
va = [sp.expand(lam*j*(k**(j-1) - a)*s**j) for j in range(2, 7)]
print('II-alpha cubic on opening moments:', cubic((-675, 1440, -800, -864, 900), va))
# negative control: perturb one coefficient
print('control (I-beta, first coefficient -19):', sp.factor(cubic((-19, 44, -26, -27, 29), vb)) != 0)
