"""Check A of realization/rkn/order7/NOTES.md, Section 4: exact identities, kernels, resultants.
Independent code (sympy, exact rationals). Run: python3 identities.py"""
import sympy as sp
t, s, x = sp.symbols('t s x')
ip = lambda f, g: sp.integrate(sp.expand(f*g), (t, 0, 1))   # <f g>

# monic shifted Legendre polynomials on [0,1] by Gram-Schmidt
L = []
for n in range(6):
    q = t**n
    for Lk in L:
        q -= ip(q, Lk)/ip(Lk, Lk)*Lk
    L.append(sp.expand(q))
L3, L4 = L[3], L[4]
print("L3 =", L3); print("L4 =", L4)

def kernel(x0):
    cs = sp.symbols('k0:4'); K = sum(cs[i]*t**i for i in range(4))
    sol = sp.solve([ip(K, t**a) - x0**a for a in range(4)], cs)
    return sp.expand(K.subs(sol))
K1, K0 = kernel(1), kernel(0)
print("K1 =", K1, " claimed:", sp.expand(K1 - 4*(35*t**3-45*t**2+15*t-1)) == 0)
print("K0 =", K0, " claimed:", sp.expand(K0 + 4*(35*t**3-60*t**2+30*t-4)) == 0)
print("K1(1) =", K1.subs(t,1), " K1(0) =", K1.subs(t,0), " K1(3) =", K1.subs(t,3), " K0(0) =", K0.subs(t,0))

# R1 = roots of K1 are the interior nodes of 4-point Radau IIA (Radau IIA nodes: roots of P3(2t-1)-P4(2t-1)... use the
# characterization: nodes of the 4-point rule with node 1 exact to degree 6 are roots of (t-1)*K1)
# check: the rule with nodes R1 + {1} is exact to degree 6
for nm, K, extra in [("R1", K1, 1), ("R0", K0, 0)]:
    roots = sp.Poly(K, t).nroots(n=40)
    print(nm, "roots:", [sp.N(r, 20) for r in roots], " all real in (0,1):", all(abs(sp.im(r)) < 1e-30 and 0 < sp.re(r) < 1 for r in roots))
    print("   isolating intervals (exact):", sp.Poly(K, t).intervals())
    print("   discriminant != 0:", sp.discriminant(K, t) != 0)
    nodes = [sp.re(r) for r in roots] + [extra]
    W = sp.Matrix([[nd**a for nd in nodes] for a in range(4)])
    w = W.LUsolve(sp.Matrix([sp.Rational(1, a+1) for a in range(4)]))
    errs = [abs(sum(w[i]*nodes[i]**a for i in range(4)) - sp.Rational(1, a+1)) for a in range(9)]
    print("   weights:", [sp.N(v, 20) for v in w], " exactness errors deg 0..8:", [sp.N(e, 3) for e in errs])

# p_m = (J*)^2 t^m, J* f = int_t^1 f
Js = lambda f: sp.integrate(f.subs(t, s), (s, t, 1))
p = [sp.expand(Js(Js(t**m))) for m in range(4)]
print("p0 - (1-t)^2/2 =", sp.factor(p[0] - (1-t)**2/2))
print("p1 =", sp.factor(p[1]), "; p2 =", sp.factor(p[2]))
print("p0 - p1 - (1-t)^3/6 =", sp.simplify(p[0]-p[1]-(1-t)**3/6))
print("p1 - p2 - (1-t)^3(1+t)/12 =", sp.simplify(p[1]-p[2]-(1-t)**3*(1+t)/12))
# column lemma first form: x p0(c) - p1(c) = (1-c)^2 (3x - 2 - c)/6
print("x p0 - p1 - (1-t)^2(3x-2-t)/6 =", sp.simplify(x*p[0]-p[1]-(1-t)**2*(3*x-2-t)/6))
# second form: (1-x)X = (p0-p1)(c) d, x(1-x)X = (p1-p2)(c) d -> x = (p1-p2)/(p0-p1) = (1+c)/2
print("(p1-p2)/(p0-p1) =", sp.factor((p[1]-p[2])/(p[0]-p[1])))
# Lemma 1 row identity: z = d(I-C) has row polynomial 1-t; (J*)^2(1-t) - (1-t)^3/6 = 0
print("(J*)^2(1-t) - (1-t)^3/6 =", sp.simplify(Js(Js(1-t)) - (1-t)**3/6))

# beta with (L4 + beta L3)(0) = 0 and the factorization
beta = sp.solve((L4 + s*L3).subs(t, 0), s)[0]
print("beta =", beta, "; L4 + beta L3 + t K0/140 =", sp.expand(L4 + beta*L3 + t*K0/140))
# t^4 - P orthogonal to P_2 with P in P_3  <=> t^4 - P in span{L3, L4} + ...: check dim of monic deg-4 polys orth to P_2 is 1-param
cs = sp.symbols('q0:4'); P = sum(cs[i]*t**i for i in range(4))
sol = sp.solve([ip(t**4 - P, t**a) for a in range(3)], cs[:3], dict=True)[0]
print("t^4 - P orth P_2, free q3: t^4-P =", sp.collect(sp.expand(t**4 - P.subs(sol)), cs[3]),
      " = L4 + beta L3 with beta = -q3 - ...:", sp.simplify(sp.expand(t**4 - P.subs(sol) - L4) / L3))

# resultants
def res(f, g):
    return sp.resultant(sp.Poly(f, t), sp.Poly(g, t))
k1 = sp.expand(K1/4); k0 = sp.expand(-K0/4)
print("res(K1/4(t), K1/4(3t)) =", res(k1, k1.subs(t, 3*t)))
print("res(K1(t), K1(3t)) =", res(K1, K1.subs(t, 3*t)))
print("res(K1/4(t), K1/4((1+t)/2)) =", res(k1, k1.subs(t, (1+t)/2)), " scaled by 8:", res(k1, sp.expand(8*k1.subs(t, (1+t)/2))))
print("res(K0/4(t), K0/4(2t)) =", res(k0, k0.subs(t, 2*t)))
print("res(K0/4(t), K0/4(3t-2)) =", res(k0, k0.subs(t, 3*t-2)))
# direct root checks (numerical, 40 digits) of the same relations, as a second view
R1 = [sp.re(r) for r in sp.Poly(K1, t).nroots(n=40)]; R0 = [sp.re(r) for r in sp.Poly(K0, t).nroots(n=40)]
print("min |3r - r'| (R1):", min(abs(3*a-b) for a in R1 for b in R1))
print("min |2r - 1 - r'| (R1):", min(abs(2*a-1-b) for a in R1 for b in R1))
print("min |2r - r'| (R0):", min(abs(2*a-b) for a in R0 for b in R0))
print("min |3r - 2 - r'| (R0):", min(abs(3*a-2-b) for a in R0 for b in R0))
# positive control for the resultant code: a pair that does satisfy a relation must give 0
print("control res(t^2-1/4, (2t)^2 - 1) =", res(t**2 - sp.Rational(1,4), (2*t)**2 - 1), "(expect 0)")
print("control res(K1, K1(t)) =", res(K1, K1), "(expect 0)")
