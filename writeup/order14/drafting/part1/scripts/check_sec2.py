# Exact checks (sympy, over Q) of the formulas and numbers in sections/sec2_setting.tex.
# Run: python3 check_sec2.py   (laptop, about 20 s). Each line prints a claim and its result.
from itertools import combinations
from sympy import (symbols, integrate, expand, factorial, Matrix, Poly, cancel, factor,
                   factor_list, legendre, Rational, solve, gcd, groebner, rem, diff)

t, k, w, chi, a, b, c6, d = symbols('t k w chi a b c6 d')
ang = lambda f: integrate(expand(f), (t, 0, 1))
B = lambda f, g: integrate(expand(f * g.subs(t, 1 - t)), (t, 0, 1))
J = lambda f: integrate(f, (t, 0, t))
def cm(polys, deg):
    return Matrix([[Poly(expand(p), t).coeff_monomial(t**i) for i in range(1, deg + 1)] for p in polys])
def minors(M, r):
    return [expand(M.extract(list(R), list(C)).det())
            for R in combinations(range(M.rows), r) for C in combinations(range(M.cols), r)]

# Pairing
print("B(t^i,t^j) = i!j!/(i+j+1)! for i,j<=7:",
      all(B(t**i, t**j) == factorial(i) * factorial(j) / factorial(i + j + 1) for i in range(8) for j in range(8)))
f1 = 1 + 2*t - 3*t**3; g1 = 2 - t + 5*t**2
print("B(Jf,g)=B(f,Jg), B(tf,g)=B(f,(1-t)g), symmetry (example):",
      B(J(f1), g1) - B(f1, J(g1)) == 0, B(t*f1, g1) - B(f1, (1 - t)*g1) == 0, B(f1, g1) == B(g1, f1))
print("J^2 f - tJf + J(tf) = 0 (example):", expand(J(J(f1)) - t*J(f1) + J(t*f1)) == 0)

# K
K = t - 27*t**2 + 225*t**3 - 825*t**4 + 1485*t**5 - 1287*t**6 + 429*t**7
print("B(K,t^j)=0, j=1..6:", [B(K, t**j) for j in range(1, 7)])
print("K(1), K'(0), <K>:", K.subs(t, 1), diff(K, t).subs(t, 0), ang(K))
cs = symbols('c1:8'); fK = sum(cs[i] * t**(i + 1) for i in range(7))
MK = Matrix([[diff(B(fK, t**j), cc) for cc in cs] for j in range(1, 7)])
print("rank of the six conditions on V_7:", MK.rank())
Q = cancel(K / t); print("K/t symmetric under t->1-t:", expand(Q - Q.subs(t, 1 - t)) == 0)
L7 = legendre(7, 2*t - 1)
print("shifted Legendre: <L7 t^a>=0 (a<=6), L7(1):", all(ang(L7 * t**i) == 0 for i in range(7)), L7.subs(t, 1))

# Openings (scaled, c4=c5=1)
fs = symbols('f1:6'); f4 = sum(fs[i] * t**(i + 1) for i in range(4))
ev = lambda f, x: f.subs(t, x); dv = lambda f, x: diff(f, t).subs(t, x)
s = solve([ev(f4, 1), dv(f4, 1) + (1/c6 - 1) * dv(f4, 0), dv(f4, 1) + d * dv(f4, 0)], fs[:3], dict=True)
print("opening I kernel on V_4:", factor(f4.subs(s[0])))
s = solve([ev(f4, 1), dv(f4, 1) + (1/k - 1) * dv(f4, 0), ev(f4, k)], fs[:3], dict=True)
print("opening II kernel on V_4:", factor(f4.subs(s[0])))
al, be, aa = symbols('al be aa')
eqs = Poly(expand(ev(J(f4), k) - aa * ev(J(f4), 1) - al * ev(f4, 1)
                  - be * (dv(f4, 1) + (1/k - 1) * dv(f4, 0))), *fs[:4]).coeffs()
print("opening II: coefficient of f(1) in N_7:", factor(solve(eqs, [aa, al, be], dict=True)[0][aa]))

# State gamma
Q2 = lambda v: [v, t*v, t**2*v, J(v), t*J(v), J(J(v))]
qI = t**2 * (t - 1)**2; qII = t * (t - 1) * (t - Rational(1, 2)) * (t - k)
print("rank Q_2(q_I):", cm(Q2(qI), 7).rank())
print("det Q_2(q_II):", factor(cm(Q2(qII), 6).det()))
print("t(t-1)q_I - ((6t-3)Jq_I - 6J^2q_I):", expand(t*(t - 1)*qI - ((6*t - 3)*J(qI) - 6*J(J(qI)))))
five = lambda q: [J(J(q)), t*J(J(q)), J(J(J(q))), (t - w)*J(q), t*(t - w)*J(q)]
gI = 0
for m in minors(cm(five(qI), 8), 5): gI = gcd(gI, m)
print("opening I: five polynomials have rank <= 4 iff", factor(gI), "= 0")
G = groebner([m for m in minors(cm(five(qII), 8), 5) if m != 0], w, k, order='lex')
print("opening II: Groebner basis of the rank<=4 condition:", [factor(g) for g in G.exprs])
P = [J(qII), (t - chi)*qII, J(J(qII)), t*J(qII), t*(t - chi)*qII]
G = groebner([m for m in minors(cm(P, 7), 5) if m != 0], chi, k, order='lex')
print("II: Jq,(t-chi)q,J^2q,tJq,t(t-chi)q dependent iff:", [factor(g) for g in G.exprs])
y = symbols('y'); quart = 8*y**4 - 48*y**3 + 109*y**2 - 105*y + 35
k1 = (-24*y**4 + 104*y**3 - 147*y**2 + 70*y) / 35
k2 = (-24*y**5 + 96*y**4 - 119*y**3 + 21*y**2 + 35*y) / 70   # form printed in N5, Sec. 5
print("P4: the two forms of k agree modulo the quartic:", rem(expand(70*(k1 - k2)), quart, y) == 0,
      " quartic factorization over Q:", factor_list(quart))

# d_4 = 4 (scaled, c7 = 1)
qD = t*(t - 1)*(5*t**2 - 5*t + 1); f0 = J(qD)
print("f0 = J q_D =", factor(f0))
V = [J(qD), (t - chi)*qD]
G = groebner([m for m in minors(cm([V[0], V[1], J(V[0]), J(V[1]), t*V[0], t*V[1]], 7), 5) if m != 0], chi)
print("d4: dim(V+JV+tV) < 5 iff", [factor(g) for g in G.exprs])
g4 = 0
for m in minors(cm([(t - w)*f0, t*(t - w)*f0, (t - w)*J(f0), J(J(f0))], 8), 4): g4 = gcd(g4, m)
print("d4, A2: gcd of 4x4 minors (1 = rank four for every w):", g4)
G = groebner([m for m in minors(cm([J(f0), t*J(f0), J(J(f0)), (t - a)*(t - b)*f0], 8), 4) if m != 0], a, b, order='lex')
print("d4, A1: rank <= 3 iff", G.exprs)

# P4: N_9 = integral over [0,chi] must vanish on U_6(9) = V + JV + tV, V = <Jq, (t-chi)q>
qII = t*(t - 1)*(t - Rational(1, 2))*(t - k)
V = [J(qII), (t - chi)*qII]
gens = V + [J(v) for v in V] + [t*v for v in V]
eqs = [expand(integrate(g, (t, 0, chi))) for g in gens]
G = groebner(eqs + [chi*k*(k - 1)*symbols('u') - 1], symbols('u'), k, chi, order='lex')
print("P4 equations (u eliminates chi*k*(k-1)=0):", [factor(g) for g in G.exprs if not g.has(symbols('u'))])
k3 = (21 - 49*y + 36*y**2 - 8*y**3) / 7
print("P4: 7k = 21-49y+36y^2-8y^3 agrees with 35k = -24y^4+... modulo the quartic:",
      rem(expand(35*(k3 - k1)), quart, y) == 0)
