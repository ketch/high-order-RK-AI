"""Exact check (check A) that every Radau IIA / IA weight at a root of K_1 / K_0 is nonzero, and that the rules on
R1+{1}, {0}+R0 are exact to degree 6 (exact reduction modulo the minimal polynomial)."""
import sympy as sp
t, r = sp.symbols('t r')
K1 = 35*t**3 - 45*t**2 + 15*t - 1          # K_1/4
K0 = -35*t**3 + 60*t**2 - 30*t + 4          # K_0/4
for name, K, e in [('Radau IIA', K1, 1), ('Radau IA', K0, 0)]:
    om = sp.expand(K*(t - e))
    # N(r) = < (om(t) - om(r)) / (t - r) >, weight at a root r = N(r) / om'(r)
    q = sp.cancel((om - om.subs(t, r))/(t - r))
    N = sp.expand(sp.integrate(q, (t, 0, 1)))
    print(name, ": res(K(r), N(r)) =", sp.resultant(K.subs(t, r), N, r), "(nonzero => all weights at roots of K nonzero)")
    print("   res(K(r), om'(r)) =", sp.resultant(K.subs(t, r), sp.diff(om, t).subs(t, r), r), "(nonzero => simple nodes)")
    print("   weight at endpoint", e, "=", sp.integrate(sp.cancel(om/(t - e)), (t, 0, 1))/sp.diff(om, t).subs(t, e))
    # exactness: for m <= 6, t^m = Q*om + R with deg R <= 3, rule exact iff <Q om> = 0 (Q of degree <= 2): om orth P_2
    print("   om orthogonal to P_2:", [sp.integrate(om*t**a, (t, 0, 1)) for a in range(3)], " <om t^3> =", sp.integrate(om*t**3, (t, 0, 1)))
