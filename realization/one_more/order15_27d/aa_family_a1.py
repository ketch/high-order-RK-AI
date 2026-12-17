"""A-A pairs with a != 0 under (H), both ends in the family of Section 4 (affine parametrization of aa_family.py):
o' orthogonal to Jo, tJo, J^2 o;  a_1 = g a_0, a_2 = g a_1 (g = c_14);  z s s' Qd Qd' a_0 - 1 = 0.
Writes tmp/aafam1_c<char>.ms.  usage: python3 aa_family_a1.py"""
import sympy as sp
tau, s, tau2, s2, z, g, t, r = sp.symbols('tau s tau2 s2 z g t r')
def ends(ta, sc):
    Cub = 1 + sp.Rational(35, 36) * ta + sp.Rational(59, 192) * ta**2 + sp.Rational(1, 32) * ta**3
    Qd = sp.Rational(11, 36) + sp.Rational(5, 24) * ta + sp.Rational(1, 32) * ta**2
    u = [-Cub, (3 * ta + 8) * Qd, (-3 * ta - 6) * Qd, ta * Qd, Qd]
    return [sp.expand(u[j] * sc**(4 - j)) for j in range(5)], Qd
vL, QL = ends(tau, s); vR, QR = ends(tau2, s2)
V = sum(vL[j] * t**(j + 1) for j in range(5)); Vp = sum(vR[j] * t**(j + 1) for j in range(5))
J = lambda f: sp.integrate(f.subs(t, r), (r, 0, t))
B = lambda f, h: sp.expand(sp.integrate(sp.expand(f * h.subs(t, 1 - t)), (t, 0, 1)))
o = sp.expand(J(V)); op = sp.expand(J(Vp))
a = [B(sp.expand(t**k * o), op) for k in range(3)]
polys = [B(sp.expand(h), op) for h in (J(o), t * J(o), J(J(o)))] + [a[1] - g * a[0], a[2] - g * a[1], z * s * s2 * QL * QR * a[0] - 1]
out = [sp.expand(sp.fraction(sp.together(p))[0]) for p in polys]
body = [str(p).replace('**', '^').replace(' ', '') for p in out]
assert all('(' not in b for b in body)
for ch in (0, 31, 37, 43, 47, 65521):
    open('tmp/aafam1_c%d.ms' % ch, 'w').write('tau,s,tau2,s2,g,z\n%d\n' % ch + ',\n'.join(body) + '\n')
