"""Positive and negative controls for the lemmas of order7/NOTES.md Section 4 on known methods (check A)."""
import mpmath as mp, sympy as sp
from rknlin import *
base = '../../rkn/'
t = sp.Symbol('t')
def kernel(x0, deg):
    cs = sp.symbols(f'k0:{deg+1}'); K = sum(cs[i]*t**i for i in range(deg+1))
    sol = sp.solve([sp.integrate(K*t**a, (t, 0, 1)) - x0**a for a in range(deg+1)], cs)
    return sp.Poly(sp.expand(K.subs(sol)), t)
def ev(P, x):
    return sum(mp.mpf(sp.Rational(co).p)/sp.Rational(co).q * x**k for (k,), co in P.terms())
def pr(*a): print(*a)

# ---- 1. END-only analog at (p, n) = (5, 4): s4_p5_fulllm_11_38 (c_1 != 0, c_4 = 1 to ~1e-15)
A, c, d, b = load(base + 'methods/s4_p5_fulllm_11_38.txt'); n = 4
E, F, Eh, Fh, nu, rho, bhat = spaces(A, c, d, b)
pr("(5,4) s4_p5: c =", [mp.nstr(x, 20) for x in c], " 1 - c_4 =", mp.nstr(1-c[3], 3), " b_4 =", mp.nstr(b[0,3], 3))
v = nu(0)(mp.matrix([1]*n)); u = nu(1)(mp.matrix([1]*n))
pr("   v =", [mp.nstr(x, 5) for x in v], "  u - (c1/3) v =", [mp.nstr(x, 3) for x in (u - c[0]/3*v)])
K2 = kernel(1, 2); pr("   K^(2)_1 =", K2.as_expr(), " roots", [sp.N(r, 15) for r in sp.solve(K2.as_expr(), t)])
x = mp.matrix([d[0,3]*ev(K2, c[k]) for k in range(n)]); e4 = mp.matrix([0, 0, 0, 1])
r = e4 - x
pr("   e_4 - d_4 K(C)1 =", [mp.nstr(y, 5) for y in r], "; in span{v}? ratio entries 2..4 / v:", [mp.nstr(y, 3) for y in r[1:]],
   "-> relation d_4 K(c_k) + alpha v_k = delta_k4 holds with alpha =", mp.nstr(r[0]/v[0], 8))
pr("   aggregated weights: d =", [mp.nstr(y, 10) for y in d], "(analog of 'weight 0 at c_1': d_1 = 0)")
for j in range(n):
    pr(f"   column {j+1}: rho0 = {mp.nstr(rho(0)[0,j],3)}, rho1 = {mp.nstr(rho(1)[0,j],3)}, rho2 = {mp.nstr(rho(2)[0,j],3)}")
pr("   (negative control) 3c_1 =", mp.nstr(3*c[0], 6), "vs first stage outside S1, c_2 =", mp.nstr(c[1], 6),
   ": the step c_k0 = 3c_1 needs F_3 = F_2 (here d_3 = 2), and indeed fails")

# ---- 2. negative controls: the cubic kernel relation at order 6 (q14) and at 7 stages (Hairer 1977 Table 6)
K1 = kernel(1, 3)
for f, tol in [('methods/s5_p6_exact_q14.txt', mp.mpf('1e-40')), ('methods_known/hairer1977_o7_s7_table6.txt', mp.mpf('1e-15'))]:
    A, c, d, b = load(base + f); n = len(c)
    E, F, Eh, Fh, nu, rho, bhat = spaces(A, c, d, b)
    en = mp.matrix([0]*(n-1) + [1])
    x = en - mp.matrix([d[0,n-1]*ev(K1, c[k]) for k in range(n)])
    pr(f"{f}: e_n in E_3? {in_span(en, E(3), n, tol)};  e_n - d_n K_1(C)1 in F_3? {in_span(x, F(3), n, tol)};  dim E_3 = {rank(E(3), n, tol)[0]}, dh_3 = {rank(Fh(3), n, tol)[0]}")

# ---- 3. negative control for the column lemma's second form at 7 stages: Hairer Table 6, j = 6 (node x4, alone), only
#        stage 7 (node 1) follows; the lemma says rho_0, rho_1, rho_2 cannot all vanish at column 6.
A, c, d, b = load(base + 'methods_known/hairer1977_o7_s7_table6.txt'); n = 7
E, F, Eh, Fh, nu, rho, bhat = spaces(A, c, d, b)
for j in [4, 5]:
    pr(f"Hairer o7s7 column {j+1} (c = {mp.nstr(c[j],8)}): rho0 = {mp.nstr(rho(0)[0,j],3)}, rho1 = {mp.nstr(rho(1)[0,j],3)}, rho2 = {mp.nstr(rho(2)[0,j],3)}, d_j = {mp.nstr(d[0,j],5)}")
pr("   rho_2 in span{rho_1}?", in_span(rho(2).T, [rho(1).T], n, mp.mpf('1e-15')), "(holds in END-only (7,6) by dh_3 = dh_4; here dh_4 = 3)")
