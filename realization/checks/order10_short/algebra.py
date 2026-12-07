"""Checker's own exact verification of every formula in order10_short/PROOF.md, Steps 2-6 (= short_proofs.tex, Section 8).  Written before reading check_proof.py.
Everything is derived from the definitions <f>, J, J*, th = t(t-c), si = (1-t)(t-d), d = c'.   Run: python3 algebra.py"""
from sympy import *
t, c, d, a, b, m, q, y, r, s, p, e, z, u, U = symbols('t c d a b m q y r s p e z u U')
def I01(f): P = Poly(expand(f), t); return expand(sum(co/(k + 1) for (k,), co in P.terms()))
def J(f): P = Poly(expand(f), t); return expand(sum(co*t**(k + 1)/(k + 1) for (k,), co in P.terms()))
def Js(f): return expand(J(f).subs(t, 1) - J(f))
th, si = t*(t - c), (1 - t)*(t - d); g, om = diff(th**2, t), diff(si**2, t)
Z = lambda x: simplify(expand(x)) == 0
def ok(name, *conds): assert all(conds), (name, conds); print('OK ', name)
N, E = I01(si**2*th**2), I01(si**2*J(th**2))
# Step 2
ok('int_0^c t(t-c)(t-e)', Z(integrate(expand(t*(t - c)*(t - e)), (t, 0, c)) - c**3*(2*e - c)/12))
ok('Jg = th^2, J*om = -si^2, reflection of th is -si', Z(J(g) - th**2), Z(Js(om) + si**2), Z((t*(t - (1 - d))).subs(t, 1 - t) + si))
# independence used in the Claim and in short_proofs Step 2: combinations of th^2 and g(t-e); all 2x2 minors vanish only if c = 0 (resp. d = 1)
def minors(f1, f2):
    A_, B_ = [Poly(expand(f), t).all_coeffs()[::-1] for f in (f1, f2)]; return [expand(A_[i]*B_[j] - A_[j]*B_[i]) for i in range(5) for j in range(i)]
G = groebner(minors(th**2, g*(t - e)) + [1 - c*z], z, c, e, order='grevlex'); ok('th^2, (t-e)(th^2)\' independent for c != 0', G.exprs == [1])
G = groebner(minors(si**2, om*(t - e)) + [1 - (1 - d)*z], z, d, e, order='grevlex'); ok('si^2, (t-e)(si^2)\' independent for c\' != 1', G.exprs == [1])
f = sum(symbols('f0:5')[k]*t**k for k in range(5)); ok('tJ - Jt = J^2', Z(t*J(f) - J(t*f) - J(J(f))))
ok('v A^3 x = -E, v A^2 x = -N', Z(I01(om*J(J(J(g)))) + E), Z(I01(om*J(J(g))) + N))
thp = diff(th, t); dt = Matrix([[Poly(expand(x), t).coeff_monomial(t**k) for k in range(3)] for x in (thp, t*thp, th)]).det(); print("    determinant of th', t th', th in 1, t, t^2:", factor(dt)); ok('they span P_2 iff c != 0', Z(dt**2 - c**4))
# Step 4
M = (t - a)*(t - b)*(t - c)*(t - d)
ok('quintics', Z((t - a)*(t - b)*om*th - t*(1 - t)*M*(-4)*(t - (1 + d)/2)), Z((t - a)*(t - b)*g*si - t*(1 - t)*M*4*(t - c/2)))
e1, e2 = I01((t - b)*om*J(J(g))), I01(om*J(J((t - a)*g)))
ok('(4) after integration by parts; difference is (5)', Z(e1 + I01(si**2*(J(th**2) + (t - b)*th**2))), Z(e2 + I01(si**2*((t - a)*th**2 - J(th**2)))), Z(e2 - e1 - (2*E - (b - a)*N)))
ip = lambda f1, f2: I01(t*(1 - t)*f1*f2)
pi4 = expand(((21*(2*t - 1)**4 - 14*(2*t - 1)**2 + 1)/336)); ok('pi_4', Poly(pi4, t).LC() == 1, all(ip(pi4, t**k) == 0 for k in range(4)))
Y = (7 + 2*sqrt(7))/21; ok('r_1^2, r_2^2', Z(21*Y**2 - 14*Y + 1), Z(Y*(7 - 2*sqrt(7))/21 - Rational(1, 21)))
x8 = resultant(21*y**4 - 14*y**2 + 1, 21*(z - 3*y)**4 - 14*(z - 3*y)**2 + 1, y)      # r_i + 3 r_j: its factors give the Galois orbits on ordered pairs
print('    factor degrees of the orbits of zeros r_i + 3 r_j (4 + 4 + 8 = orbits i=j, j=-i, others):', sorted(Poly(f_, z).degree() for f_, _ in factor_list(x8, z)[1]))
ok('Galois group has order 8', sorted(Poly(f_, z).degree() for f_, _ in factor_list(x8, z)[1]) == [4, 4, 8])
# (ii)
sub = {d: m, c: 1 + m}; T = (y + 1)/2; I1 = lambda f: integrate(expand(f), (y, -1, 1))
quin = expand(((2*t - 1 - (2*m - 1))*(2*t - 1 - (2*m + 1))*(2*t - 1 - m))); ok("zeros in y", Z(quin/8 - ((t - c)*(t - d)*(t - c/2)).subs(sub)), Z(((1 + d)/2 - c/2).subs(sub)))
L = [I1((1 - y**2)*((y - 2*m)**2 - 1)*(y - m)*(y**2 - s*y + r)*y**k) for k in range(3)]
D3 = [35*m**3*r + (14*m**2 - 1)*s + 7*m**3 + 2*m, (42*m**2 - 3)*r + (21*m**3 + 6*m)*s + 18*m**2 - 1, (21*m**3 + 6*m)*r + (18*m**2 - 1)*s + 9*m**3 + 4*m]
ra = [cancel(x/w) for x, w in zip(L, D3)]; ok('three equations, up to the constants %s' % ra, all(x.is_number for x in ra))
ok('N, E at c = 1+c\'', Z(N.subs(sub) - (21*m**4 - 6*m**2 + 1)/630), Z(E.subs(sub) - (10*m**4 - 5*m**2 + 1)/1800)); ok('4E/N = 7R/5', Rational(4*630, 1800) == Rational(7, 5))
A_, C_, B_ = 35*q*r + (14*q - 1)*U + 7*q + 2, (21*q + 6)*r + (18*q - 1)*U + 9*q + 4, (42*q - 3)*r + (21*q**2 + 6*q)*U + 18*q - 1
ok('(A),(B),(C)', all(Z(l.subs(s, m*U) - w) for l, w in zip(D3, (m*A_.subs(q, m**2), B_.subs(q, m**2), m*C_.subs(q, m**2)))))
Dq = 168*q**2 - 49*q + 3; k3 = 126*q**3 - 138*q**2 + 51*q - 5; rs, Us = (9*q - 1)/Dq, -(84*q**2 + 28*q - 6)/Dq
ok('(C)-(A) is TWICE the printed (3-7q)r+2qU+q+1', Z(C_ - A_ - 2*((3 - 7*q)*r + 2*q*U + q + 1))); ok('D r = 9q-1 as a combination', Z((14*q - 1)*(C_ - A_)/2 - 2*q*A_ + Dq*r - (9*q - 1))); ok('r, U, cubic', *[cancel(x.subs({r: rs, U: Us})) == 0 for x in (A_, C_)], Z(cancel(B_.subs({r: rs, U: Us})*Dq) + 14*q*k3))
ok('D(1/9) != 0; k: no zero mod 11, irreducible; disc(k\') = -936', Dq.subs(q, Rational(1, 9)) != 0, all(k3.subs(q, i) % 11 for i in range(11)), 126 % 11 != 0, Poly(k3, q).is_irreducible, discriminant(diff(k3, q), q) == -936)
lo, hi = Rational(15, 100), Rational(16, 100); R1, R2 = 10*q**2 - 5*q + 1, 21*q**2 - 6*q + 1
ok('bounds on [0.15,0.16]', k3.subs(q, lo) < 0 < k3.subs(q, hi), diff(R1, q).subs(q, hi) < 0, R1.subs(q, lo) == Rational(475, 1000), R1.subs(q, hi) > 0, diff(R2, q).subs(q, lo) > 0, R2.subs(q, lo) == Rational(5725, 10000),
   Rational(475)/Rational(5725, 10) < Rational(83, 100), Rational(49, 100)*Rational(83, 100)**2 < Rational(34, 100), diff(Dq, q).subs(q, lo) > 0, Dq.subs(q, lo) == -Rational(57, 100), Dq.subs(q, hi) < 0, 9*lo - 1 == Rational(35, 100), Rational(35, 57) > Rational(61, 100))
R = R1/R2; final = numer(together(q*Us**2 - 4*rs - Rational(49, 25)*R**2)); w = resultant(final, k3, q); ok('(6) contradicts the cubic (resultant != 0)', w != 0)
print('    primes of Case 1(ii), resultant of (6) and the cubic:', factorint(abs(w)), ' m = 0: 4/3 - 49/25 =', Rational(4, 3) - Rational(49, 25))
# Step 5
pe = {c: (p + 1)/2, d: (e + 1)/2}
Np = 21*p**2*e**2 + 3*p**2 + 12*p*e + 3*e**2 + 1; Ep = 35*p**2*e**2 - 10*p**2*e + 5*p**2 + 10*p*e**2 + 10*p*e + 5*e**2 + 1
ok('N, <(2t-1)si^2 th^2>, E in p, e', Z(10080*N.subs(pe) - Np), Z(5040*I01((2*t - 1)*si**2*th**2).subs(pe) + (p + e)*(3*p*e + 1)), Z(100800*E.subs(pe) - Ep))
ok('e = -p', Z((Ep - Np).subs(e, -p) - 2*p**2*(p + 1)*(7*p + 3)), [Np.subs(e, -p).subs(p, x) for x in (0, -1, Rational(-3, 7))] == [1, 16, Rational(1456, 2401)])
S2 = p**2 + e**2; ok('pe = -1/3', rem(Np - 3*S2 + Rational(2, 3), 3*p*e + 1, p, e) == 0, rem(Ep - Rational(8, 3) - Rational(10, 3)*(p - e) - 5*(S2 - Rational(2, 9)), 3*p*e + 1, p, e) == 0)
# Step 6
L = [I1((1 - y**2)*(y - 1)*(y - e)**2*(y**2 - s*y + r)*y**k) for k in range(3)]
D6 = [(35*e**2 + 14*e + 7)*r + (7*e**2 + 14*e + 3)*s + 7*e**2 + 6*e + 3, (21*e**2 + 42*e + 9)*r + (21*e**2 + 18*e + 9)*s + 9*e**2 + 18*e + 5, (21*e**2 + 18*e + 9)*r + (9*e**2 + 18*e + 5)*s + 9*e**2 + 10*e + 5]
ra = [cancel(x/w_) for x, w_ in zip(L, D6)]; ok('three equations of Step 6, constants %s' % ra, all(x.is_number for x in ra))
ok('(3) for V = vA', Z((t - a)*si**2*th - t*(1 - t)*(1 - t)*(t - d)**2*(t - c)*(t - a)))
F = 63*e**6 + 42*e**5 - 21*e**4 - 12*e**3 + 5*e**2 + 2*e + 1
ok('determinant 32F', Z(Matrix([[w_.coeff(r), w_.coeff(s), w_.subs({r: 0, s: 0})] for w_ in map(expand, D6)]).det() - 32*F))
gr = Matrix(3, 3, lambda i, j: I1((1 - y)**2*(1 + y)*(y - e)**2*y**(i + j))); ok('F is a Gram determinant, constant %s' % cancel(gr.det()/F), cancel(gr.det()/F).is_number and cancel(gr.det()/F) > 0)
Gz = expand(z**6*F.subs(e, 1/z)); ok('G(z), irreducible, G(i) = 88+56i, G = (z+1)^6 mod 2', Z(Gz - (z**6 + 2*z**5 + 5*z**4 - 12*z**3 - 21*z**2 + 42*z + 63)), Poly(Gz, z).is_irreducible, expand(Gz.subs(z, I)) == 88 + 56*I, Poly(Gz - (z + 1)**6, z, modulus=2).is_zero)
v = lambda n, P_: multiplicity(P_, n); print('    valuations of the coefficients of G, constant term first: at 7', [v(x, 7) for x in Poly(Gz, z).all_coeffs()[::-1]], 'at 3', [v(x, 3) for x in Poly(Gz, z).all_coeffs()[::-1]])
ok('G mod 3 = z^4 (z^2+2z+2), irreducible quadratic', Poly(Gz - z**4*(z**2 + 2*z + 2), z, modulus=3).is_zero, all((x*x + 2*x + 2) % 3 for x in range(3)))
ok('modulo 7', F.subs(e, 4) % 7 == 0, diff(F, e).subs(e, 4) % 7 != 0, [[x.subs(e, 4) % 7 for x in (expand(w_).coeff(r), expand(w_).coeff(s), w_.subs({r: 0, s: 0}))] for w_ in D6[:2]] == [[0, 3, 6], [2, 4, 4]],
   all(Poly(w_.subs({e: 4, r: 2, s: 5}), p).eval(0) % 7 == 0 for w_ in D6), Poly(Ep.subs(e, 4) - 4*p - 4, p, modulus=7).is_zero, (1 + 5 + 2) % 7 != 0)
print('ALL OK')
