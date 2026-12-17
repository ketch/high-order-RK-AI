"""A-A pairs with a = 0 under (H), both ends in the family of the mod-31 pair (fam.cpp, pattern 4:2 5:b 5:c 6:c 6:0 7:d, b != 2),
whose unit-scale v0 lie on the rational plane cubic of planecurve.py [M fit, H in char 0]:
  v5 = 1, v4 = tau, v2 = 3 tau + 8, v3 = -3 tau - 6, v1 = -Cub(tau)/Qd(tau).
Actual v0 at scale s: coefficients u_j s^-j (projectively u_j s^(5-j)).  Equations: the six bilinear conditions
 B(h, J v0') = 0 for h in <Jo, tJo, J^2 o, o, to, t^2 o>, o = J v0 (NOTES.md, Section 1), plus z s s' Qd(tau) Qd(tau') - 1 = 0.
Writes msolve input tmp/aafam_c<char>.ms.  usage: python3 aa_family.py CHAR"""
import sys, sympy as sp
char = int(sys.argv[1])
tau, s, tau2, s2, z, t, r = sp.symbols('tau s tau2 s2 z t r')
def ends(ta, sc):
    Cub = 1 + sp.Rational(35, 36) * ta + sp.Rational(59, 192) * ta**2 + sp.Rational(1, 32) * ta**3
    Qd = sp.Rational(11, 36) + sp.Rational(5, 24) * ta + sp.Rational(1, 32) * ta**2
    u = [-Cub, (3 * ta + 8) * Qd, (-3 * ta - 6) * Qd, ta * Qd, Qd]
    return [sp.expand(u[j] * sc**(4 - j)) for j in range(5)], Qd      # coefficient of t^(j+1): u_j s^(5-(j+1))
vL, QL = ends(tau, s); vR, QR = ends(tau2, s2)
V = sum(vL[j] * t**(j + 1) for j in range(5)); Vp = sum(vR[j] * t**(j + 1) for j in range(5))
J = lambda f: sp.integrate(f.subs(t, r), (r, 0, t))
B = lambda f, g: sp.expand(sp.integrate(sp.expand(f * g.subs(t, 1 - t)), (t, 0, 1)))
o = sp.expand(J(V)); op = sp.expand(J(Vp))
H = [J(o), t * J(o), J(J(o)), o, t * o, t**2 * o]
polys = [B(sp.expand(h), op) for h in H] + [sp.expand(z * s * s2 * QL * QR - 1)]
out = []
for p in polys:
    n, d = sp.fraction(sp.together(p)); out.append(sp.expand(n))
body = [str(p).replace('**', '^').replace(' ', '') for p in out]
for b in body: assert '(' not in b
open('tmp/aafam_c%d.ms' % char, 'w').write('tau,s,tau2,s2,z\n%d\n' % char + ',\n'.join(body) + '\n')
# control: the self pair mod 31, tau = 12 (unit v4/v5 of the tableau's v0 at scale 26), s = 26
if True:
    q = 31; sub = {tau: 12, s: 26, tau2: 12, s2: 26}
    print('control mod 31:', [sp.Rational(sp.expand(p.subs(sub))) for p in polys[:6]])
