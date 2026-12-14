"""Quick local checks of formulas and numbers used in sections/sec5_aa_curves.tex (part 3 drafter).
Run: python3 quick_checks.py   (SymPy; a few seconds)."""
import sympy as sp
from math import factorial
t = sp.symbols('t')
B = lambda i, j: sp.Rational(factorial(i)*factorial(j), factorial(i+j+1))   # pair(t^i, t^j)
K = [1, -27, 225, -825, 1485, -1287, 429]                                     # K_1..K_7
Kp = sum(K[j-1]*t**j for j in range(1, 8))
# K pairs to zero with t^1..t^6, K'(0)=1, K(1)=1
assert all(sum(K[i-1]*B(i, j) for i in range(1, 8)) == 0 for j in range(1, 7))
assert sp.diff(Kp, t).subs(t, 0) == 1 and Kp.subs(t, 1) == 1
G = sp.Matrix(6, 6, lambda i, j: B(i+1, j+1))
row = list(G.inv()[0, :])
assert row == [-336, 7560, -50400, 138600, -166320, 72072]
assert row == [-56*(7-j)*K[j-1] for j in range(1, 7)]
print("K and first row of inverse Gram: ok", row)
# universal divisibility of the cofactors of Q_2(v)
v = sp.symbols('v1:6')
vp = sum(v[i-1]*t**i for i in range(1, 6))
J = lambda p: sp.integrate(p, (t, 0, t))
cols = [vp, t*vp, t**2*vp, J(vp), t*J(vp), J(J(vp))]
Mx = sp.Matrix(7, 6, lambda r, c: sp.Poly(cols[c], t).coeff_monomial(t**(r+1)))
cof = [(-1)**i*Mx.extract([r for r in range(7) if r != i], list(range(6))).det() for i in range(7)]
def ordv(p, x):
    p = sp.Poly(sp.expand(p), x)
    return min(m[0] for m in p.monoms())
o1 = [ordv(c, v[0]) for c in cof]; o5 = [ordv(c, v[4]) for c in cof]
print("v1-orders of cofactors", o1, "v5-orders", o5)
assert all(o1[i] >= [0, 1, 2, 2, 2, 2, 2][i] for i in range(7))
assert all(o5[i] >= [1, 1, 1, 1, 1, 1, 0][i] for i in range(7))
assert all(sp.Poly(c, *v).is_homogeneous and sp.Poly(c, *v).total_degree() == 6 for c in cof)
# isobaric/homogeneity of the binary sextic discriminant: sum e_i = 10, sum i e_i = 30
a = sp.symbols('a0:7'); z = sp.symbols('z')
disc = sp.Poly(sp.discriminant(sum(a[i]*z**i for i in range(7)), z), *a)
assert all(sum(m) == 10 and sum(i*m[i] for i in range(7)) == 30 for m in disc.monoms())
print("sextic discriminant: degree 10, weight 30 in every monomial: ok")
# Newton-polygon identity 10 h6 + 2 sum_{j=1}^5 (6-j) r_j = 2 sum_{i=1}^5 h_i, r_j = h_{6-j}-h_{7-j}
h = sp.symbols('h0:7')
r = {j: h[6-j]-h[7-j] for j in range(1, 7)}
assert sp.expand(10*h[6] + 2*sum((6-j)*r[j] for j in range(1, 6)) - 2*sum(h[1:6])) == 0
print("hull identity: ok")
# u_1 = -56 (6 Phi - rho Phi')
D = sp.symbols('D0:7'); rho = sp.symbols('rho')
Phi = sum(K[i]*D[i]*rho**i for i in range(7))
psi = [D[j-1]*rho**(j-1) for j in range(1, 7)]
u1 = sum(row[j]*psi[j] for j in range(6))
assert sp.expand(u1 + 56*(6*Phi - rho*sp.diff(Phi, rho))) == 0
print("u_1 identity: ok")
# Jacobian of (C, Phi, Phi_c) at Phi_c = 0
Ck, Cx, Pk, Px, Pc, Pck, Pcx, Pcc = sp.symbols('Ck Cx Pk Px Pc Pck Pcx Pcc')
Jm = sp.Matrix([[Ck, Cx, 0], [Pk, Px, Pc], [Pck, Pcx, Pcc]])
assert sp.expand(Jm.det().subs(Pc, 0) - (Ck*Px - Cx*Pk)*Pcc) == 0
print("Jacobian identity: ok")
# numbers
assert 45*123 == 5535 and 2711+600+16+480+1728 == 5535 and 2711+600+16 == 3327
assert 40*69+125*69+125*4 == 11885 and 40*69+125*138 == 20010 and 40*4+125*2+125*4 == 910
assert 69*(40+125) == 11385 and 35*(5*2+3) == 455
# round-four endpoint table: (e, d, q, l, r, mixed, regular)
T = [(1,1,0,0,0,0,0),(1,1,1,0,0,0,0),(1,1,0,0,0,0,0),(1,2,1,0,0,0,0),(1,1,0,12,23,0,12),(1,2,0,6,14,0,12),
     (1,1,4,42,24,4,24),(1,2,2,16,24,4,32),(1,2,2,10,24,4,20),(1,3,4,19,24,12,57),(1,5,6,34,24,30,120),
     (2,2,22,48,48,22,48),(1,2,6,26,44,12,52),(1,4,9,27,24,36,96),(1,1,4,25,24,4,24),(1,2,14,24,24,28,48),
     (2,2,16,72,108,16,72),(1,2,10,48,48,20,96),(4,4,48,121,120,48,120)]
assert sum(x[1] for x in T) == 40
for e, d, q, l, rr, mx, rg in T:
    assert sp.Rational(d*min(q, rr), e) == mx and sp.Rational(d*min(l, rr), e) == rg
assert sum(x[5] for x in T) == 240 and sum(x[6] for x in T) == 833
print("round-four table: sheets 40, mixed 240, regular 833: ok")
# double-quartic gcd factors and charges
w = sp.symbols('w'); A = 2*w-1; Bq = 66*w**4-132*w**3+84*w**2-18*w+1
assert sp.expand(Bq.subs(w, 1-w) - Bq) == 0 and sp.expand(A.subs(w, 1-w) + A) == 0
assert sp.Poly(Bq, w).is_irreducible
assert 10*1 + 2*4 == 18 and 2 + 8 == 10
# quartics at the A2 endpoint w = 1 are tP_k(t) shapes: P_2 coefficients equal f_8 of README Section 7 table
print("double-quartic factors: ok")
print("ALL OK")
