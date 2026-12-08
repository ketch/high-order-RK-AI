"""Exact identities for the left half with 15 stages (NOTES.md, Section 3), x = 1, Y and W free."""
from sympy import *
t, Y, W, c = symbols('t Y W c')
J = lambda f: (lambda F: expand(F-F.subs(t, 0)))(integrate(expand(f), t))
g = -(1-Y)*(1-W)/(Y*W); c9 = together(1/(1-g)); q = t**2*(t-1)**2; P4 = (1+g)*t-1; P5 = (t-Y)*(t-W); F4, F5 = expand(q*P4), expand(q*P5)
print('P4, P5 in Pi_g:', simplify(P4.subs(t, 1)+g*P4.subs(t, 0)), simplify(P5.subs(t, 1)+g*P5.subs(t, 0)))
a, b = J(F5), J(F4); M = Matrix([[a.subs(t, 1), a.subs(t, Y)], [b.subs(t, 1), b.subs(t, Y)]]); s = M.LUsolve(Matrix([a.subs(t, W), b.subs(t, W)])); al, be = (factor(together(e)) for e in s)
print('zeta((t-c9)F4\') =', simplify((W-c9)*F4.subs(t, W)-be*(Y-c9)*F4.subs(t, Y)), '  for all Y, W (so c10 = c9)')
I = lambda f, u: J(f).subs(t, u); zeta = lambda f: I(f, W)-al*I(f, 1)-be*I(f, Y); D = lambda f: diff(f, t)
nu9 = lambda f: D(f).subs(t, 1)+g*D(f).subs(t, 0)
# zeta((t-c9) f) = p1 I_1(f) + p2 f(1) + p3 nu9(f) on tP_4
mons = [t**k for k in range(1, 6)]; Mx = Matrix([[I(m, 1), m.subs(t, 1), nu9(m)] for m in mons]); r = Matrix([together(zeta((t-c9)*m)) for m in mons]); sol = Mx[:3, :].LUsolve(r[:3, :])
print('consistency on tP_4:', [simplify(e) for e in (Mx*sol-r)]); print('entry at stage 9 (coefficient of nu_9) =', factor(together(sol[2])))
u = diff(t**3*(t-1)**3, t, 2); v = symbols('v'); print('stage 9:', simplify(nu9(J(u))), simplify(nu9((t-c9)*u)), ' nu9(u) =', factor(simplify(nu9(u))))
