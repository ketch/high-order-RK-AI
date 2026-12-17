"""Left end in the family of the mod-31 pair (aa_family.py), right end an ARBITRARY v0' (chart v5' = CH, coefficients w1..w5),
a = 0 and (H): the six bilinear equations, plus z s Qd(tau) - 1.  Writes tmp/afany_<chart>_c0.ms.  usage: python3 a_family_any.py CHART(1..5)"""
import sys, sympy as sp
ch = int(sys.argv[1])
tau, s, z, t, r = sp.symbols('tau s z t r'); w = sp.symbols('w1:6')
Cub = 1 + sp.Rational(35, 36) * tau + sp.Rational(59, 192) * tau**2 + sp.Rational(1, 32) * tau**3
Qd = sp.Rational(11, 36) + sp.Rational(5, 24) * tau + sp.Rational(1, 32) * tau**2
u = [-Cub, (3 * tau + 8) * Qd, (-3 * tau - 6) * Qd, tau * Qd, Qd]
V = sum(sp.expand(u[j] * s**(4 - j)) * t**(j + 1) for j in range(5))
wl = list(w); wl[ch - 1] = 1
for k in range(ch, 5): pass
Vp = sum(wl[j] * t**(j + 1) for j in range(5))
if ch > 1: Vp = Vp.subs({w[j]: 0 for j in range(ch - 1)})      # chart: w_1..w_(ch-1) = 0, w_ch = 1
J = lambda f: sp.integrate(f.subs(t, r), (r, 0, t))
B = lambda f, g: sp.expand(sp.integrate(sp.expand(f * g.subs(t, 1 - t)), (t, 0, 1)))
o = sp.expand(J(V)); op = sp.expand(J(Vp))
H = [J(o), t * J(o), J(J(o)), o, t * o, t**2 * o]
polys = [B(sp.expand(h), op) for h in H] + [sp.expand(z * s * Qd - 1)]
out = [sp.expand(sp.fraction(sp.together(p))[0]) for p in polys]
vs = ['tau', 's', 'z'] + [str(w[j]) for j in range(ch, 5)]
body = [str(p).replace('**', '^').replace(' ', '') for p in out]
for b in body: assert '(' not in b
open('tmp/afany_%d_c0.ms' % ch, 'w').write(','.join(vs) + '\n0\n' + ',\n'.join(body) + '\n')
