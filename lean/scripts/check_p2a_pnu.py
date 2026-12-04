#!/usr/bin/env python3
"""Independent check of P_nu (blueprint nodes 34-36, imprecision 3).

1. P_nu is orthogonal to 1,t,t^2 for t(1-t)^nu (symbolic nu, beta integrals), and equals the
   monic orthogonal cubic (computed independently by solving the 3x3 Hankel system) times
   (nu+5)(nu+6)(nu+7).
2. Sign certificate at 0, 2/(nu+5), 4/(nu+5), 1 (symbolic), positivity for nu >= 0.
3. Numerical roots for nu = 0..60: three simple roots in (0,1).
4. The positivity uses in thm:A (Step 2(e), Step 5): the quantities are polynomials in x with
   rational coefficients that have NO real root (so only real-embeddability of x matters).
5. The weight J^*((1-t)^n q) lies in (1-t)^{n+1} P_2 (so thm:A Step 2(e) uses P_{n+1}).
"""
import sympy as sp
t, x, nu = sp.symbols('t x nu')
fails = 0
def chk(name, ok):
    global fails
    if not ok:
        fails += 1; print("FAIL", name)

P = (nu+5)*(nu+6)*(nu+7)*x**3 - 12*(nu+5)*(nu+6)*x**2 + 36*(nu+5)*x - 24
def beta(a):  # int_0^1 t^a (1-t)^nu dt / (nu!)  = a!/((nu+1)...(nu+a+1))
    return sp.factorial(a) / sp.prod([nu + i for i in range(1, a + 2)])
coef = [sp.Poly(P, x).coeff_monomial(x**j) for j in range(4)]
for i in range(3):
    s = sum(coef[j] * beta(1 + i + j) for j in range(4))   # weight t(1-t)^nu: moment index 1+i+j
    chk(f"orth i={i}", sp.simplify(s) == 0)
print("1a. int t^i P_nu(t) t(1-t)^nu dt = 0, i=0,1,2 (nu symbolic)")
# independent monic orthogonal cubic: solve H alpha = -col
H = sp.Matrix(3, 3, lambda i, j: beta(1 + i + j))
rhs = -sp.Matrix([beta(1 + i + 3) for i in range(3)])
al = H.LUsolve(rhs)
pi = x**3 + sum(sp.simplify(al[j]) * x**j for j in range(3))
chk("monic cubic", sp.simplify(sp.expand(pi * (nu+5)*(nu+6)*(nu+7) - P)) == 0)
print("1b. P_nu = (nu+5)(nu+6)(nu+7) * (monic orthogonal cubic of t(1-t)^nu), solved independently")
# also for a = 0 (weight (1-t)^nu) P_nu is NOT orthogonal: shows the weight is t(1-t)^nu, not (1-t)^nu
s0 = sp.simplify(sum(coef[j] * beta(j) for j in range(4)))
print("    (control) int P_nu (1-t)^nu dt / nu! =", sp.factor(s0), "(nonzero: the weight must be t(1-t)^nu)")

# 2. sign certificate
vals = {
    "(nu+5)^2 P(0)": sp.factor(sp.expand((nu+5)**2 * P.subs(x, 0))),
    "(nu+5)^2 P(2/(nu+5))": sp.factor(sp.expand(sp.simplify((nu+5)**2 * P.subs(x, 2/(nu+5))))),
    "(nu+5)^2 P(4/(nu+5))": sp.factor(sp.expand(sp.simplify((nu+5)**2 * P.subs(x, 4/(nu+5))))),
    "P(1)": sp.factor(sp.expand(P.subs(x, 1))),
}
for k, v in vals.items(): print("2.", k, "=", v)
claimed = [-24*(nu+5)**2, 8*(nu+3)*(nu+4), -8*(nu+1)*(nu+9), (nu+1)*(nu+2)*(nu+3)]
for (k, v), c in zip(vals.items(), claimed):
    chk("cert " + k, sp.expand(v - c) == 0)
print("   blueprint values confirmed; signs -,+,-,+ for nu > -1; 4/(nu+5) < 1 iff nu > -1")

# 3. numeric roots
import numpy as np
for n in range(61):
    r = np.roots([float(c.subs(nu, n)) for c in reversed(coef)])
    ok = all(abs(z.imag) < 1e-12 and 0 < z.real < 1 for z in r) and len(set(np.round(r.real, 9))) == 3
    chk(f"roots nu={n}", ok)
print("3. nu = 0..60: three distinct real roots in (0,1)")

# 4. positivity quantities of thm:A as polynomials in x; no real roots for n = 0..6
def J(f): return sp.integrate(f, (t, 0, t))
def L(n, f): return sp.integrate(sp.expand((1 - t)**n / sp.factorial(n) * f), (t, 0, 1))
for n in range(7):
    h = t*(t - x)*(t - x/2)
    Jh = sp.expand(J(h))
    chk("Jh form", sp.expand(Jh - t**2*(t - x)**2/4) == 0)
    H2 = L(n + 2, Jh); H3 = L(n + 3, Jh)      # H'_j = L_n(J^j Jh) = L_{n+j}(Jh)
    I = [L(n, t**j * Jh) for j in range(3)]
    Gam = sp.expand(I[0]*I[2] - I[1]**2)
    h5 = t*(t - x)*(2*t - x)
    chk("Jh5", sp.expand(J(h5) - t**2*(t - x)**2/2) == 0)
    R4 = sp.integrate(sp.expand((1 - t)**(n + 4) * h5), (t, 0, 1))
    for name, G in [("H'_2", H2), ("H'_3", H3), ("Gamma", Gam), ("R4", R4)]:
        Gp = sp.Poly(sp.expand(G), x)
        nreal = len(sp.real_roots(Gp))
        chk(f"{name} n={n} has no real root", nreal == 0 and Gp.LC() > 0)
print("4. H'_2, H'_3, Gamma (Step 2(e)) and int(1-t)^{n+4}h (Step 5, R4): positive polynomials in x, no real root, n<=6")

# 5. J^*((1-t)^n q) in (1-t)^{n+1} P_2
import random
random.seed(1)
for n in range(5):
    for trial in range(3):
        q = sum(random.randint(-5, 5) * t**i for i in range(3))
        w = sp.expand((1 - t)**n * q)
        Jsw = sp.expand(sp.integrate(w, (t, 0, 1)) - J(w))
        qq, rr = sp.div(sp.Poly(Jsw, t), sp.Poly((1 - t)**(n + 1), t))
        chk("Jstar", rr.is_zero and qq.degree() <= 2 and (q == 0 or not qq.is_zero))
print("5. J^*((1-t)^n q) = (1-t)^{n+1} q', deg q' <= deg q, q' != 0 (n<=4)")
print("FAILURES:", fails)
