"""Exact check (sympy, over Q) of every formula in PROOF.md, Steps 4-6, and, independently of the hand eliminations, Groebner bases over Q
of the final systems.  Run: python3 check_proof.py   (a few seconds)
Coordinates: y = 2t-1; c, c', a, b <-> C, D, al, be (C = 2c-1 and so on)."""
from sympy import *
t, c, d, a, b = symbols('t c d a b'); y, C, D, al, be, s, r, g, x, e, U, z = symbols('y C D al be s r g x e U z')
I = lambda f: integrate(expand(f), (t, 0, 1))
def J(f): return integrate(expand(f), t)                       # polynomials: the antiderivative that vanishes at 0
zero = lambda f: expand(f) == 0
th, si = t*(t-c), (1-t)*(t-d); g0, om0 = diff(th**2, t), diff(si**2, t)
Js = lambda f: J(f).subs(t, 1) - J(f)                          # integral from t to 1
to_y = {c: (C+1)/2, d: (D+1)/2, a: (al+1)/2, b: (be+1)/2}

# Step 2: g is killed by evaluation at c and by the integral over [0,c]; commutator identity
assert zero(g0.subs(t, c)) and zero(J(g0).subs(t, c)); ee = symbols('ee')
assert zero(J(t*(t-c)*(t-ee)).subs(t, c) - c**3*(2*ee-c)/12)
f = sum(symbols('f0:5')[i]*t**i for i in range(5)); assert zero(t*J(f) - J(t*f) - J(J(f))); assert zero(Js(om0) + si**2)

# Step 4: N, E, and (5)
N, E, N1 = I(si**2*th**2), I(si**2*J(th**2)), I((2*t-1)*si**2*th**2)
n = 21*C**2*D**2 + 3*C**2 + 12*C*D + 3*D**2 + 1
ep = 35*C**2*D**2 - 10*C**2*D + 5*C**2 + 10*C*D**2 + 10*C*D + 5*D**2 + 1
assert zero(10080*N.subs(to_y) - n) and zero(100800*E.subs(to_y) - ep) and zero(N1.subs(to_y)*5040 + (C+D)*(3*C*D+1))
assert zero(I((t-b)*om0*J(J(g0))) - (b*N - I(t*si**2*th**2) - E)) and zero(I(om0*J(J((t-a)*g0))) - (a*N - I(t*si**2*th**2) + E))
# the products in (3): theta', t theta', theta span P_2 if c != 0
assert zero(Matrix([[-c, 2, 0], [0, -c, 2], [0, -c, 1]]).det() - (-c)*(-c+2*c))

# Case 1: orthogonality of the two quintics
M = (t-a)*(t-b)*(t-c)*(t-d)
assert zero((t-a)*(t-b)*diff(si, t)*si*th + 2*t*(1-t)*M*(t-(1+d)/2)) and zero((t-a)*(t-b)*diff(th, t)*si*th - 2*t*(1-t)*M*(t-c/2))
p4 = 21*y**4 - 14*y**2 + 1; assert all(integrate(expand((1-y**2)*p4*y**k), (y, -1, 1)) == 0 for k in range(4))
assert zero(prod(y**2 - (7+sg*2*sqrt(7))/21 for sg in (1, -1))*21 - p4)

# Case 1(ii): c = 1 + c', roots 2g+1, 2g-1, g in the variable y; (y-al)(y-be) = y^2 - s y + r
Iy = lambda f: integrate(expand(f), (y, -1, 1))
K = ((y-2*g)**2-1)*(y-g)*(y**2-s*y+r); q = [Iy((1-y**2)*K*y**k) for k in range(3)]
A_ = 35*r*g**3 + (14*g**2-1)*s + 7*g**3 + 2*g; B_ = (42*g**2-3)*r + (21*g**3+6*g)*s + 18*g**2 - 1; C_ = (21*g**3+6*g)*r + (18*g**2-1)*s + 9*g**3 + 4*g
for u, w in zip(q, (A_, B_, C_)): k = cancel(u/w); assert k.is_number and k != 0
de = 168*x**2 - 49*x + 3; cub = 126*x**3 - 138*x**2 + 51*x - 5
so = {r: (9*x-1)/de, U: -(84*x**2+28*x-6)/de}
Ax, Bx, Cx = [expand(expand(q_.subs(s, g*U))/k).subs(g, sqrt(x)) for q_, k in ((A_, g), (B_, 1), (C_, g))]
assert cancel(Ax.subs(so)) == 0 and cancel((Cx-Ax).subs(so)) == 0 and cancel(Bx.subs(so) + 14*x*cub/de) == 0
assert Poly(cub, x).is_irreducible and all(int(cub.subs(x, i)) % 11 for i in range(11)) and discriminant(diff(cub, x), x) < 0
assert cub.subs(x, Rational(15, 100)) < 0 < cub.subs(x, Rational(16, 100))
sp = {C: 2*g+1, D: 2*g-1}
assert zero(n.subs(sp) - 16*(21*g**4-6*g**2+1)) and zero(ep.subs(sp) - 56*(10*g**4-5*g**2+1))
# independent of the hand elimination: no solution of (3), its reflection and (5), al, be symmetric, z inverts N
G = groebner([expand(u) for u in q] + [expand(25*n.subs(sp)**2*(s**2-4*r) - 4*ep.subs(sp)**2)], s, r, g, order='grevlex'); assert G.exprs == [1]
# Case 1(i) the same way: al,be,C,D the roots of p4 and (be-al) n = 2 ep/5
def symm(v):                                                   # divided differences: v are the four roots of p4
    out = [p4.subs(y, v[0])]; f = [p4.subs(y, w) for w in v]
    h = lambda k, vs: sum(prod(m) for m in __import__('itertools').combinations_with_replacement(vs, k)) if k else 1
    return [expand(21*h(4-j, v[:j+1]) - 14*h(2-j, v[:j+1]) + (1 if j == 0 else 0)) if j <= 2 else 21*h(4-j, v[:j+1]) for j in range(4)]
ro = symm([C, D, al, be]); assert len(groebner(ro, al, be, C, D, order='grevlex').exprs) >= 4
G = groebner(ro + [expand(5*(be-al)*n - 2*ep)], al, be, C, D, order='grevlex'); assert G.exprs == [1]; print('Case 1: formulas OK; Groebner bases over Q: unit ideal in (i) and (ii)')

# Case 2: N = <(2t-1)h^2> = E = 0
assert zero((ep-n).subs(D, -C) - 2*C**2*(C+1)*(7*C+3)) and [n.subs({D: -C}).subs(C, v) for v in (0, -1, -Rational(3, 7))] == [1, 16, Rational(1456, 2401)]
G = groebner([n, (C+D)*(3*C*D+1), ep], C, D, order='grevlex'); assert G.exprs == [1]; print('Case 2: OK, unit ideal')

# Case 3: (y-1)(y-e)^2(y^2-sy+r) orthogonal to P_2 for 1-y^2, and E = 0 with D = e
assert zero((t-a)*si**2*th - t*(1-t)*(1-t)*(t-d)**2*(t-c)*(t-a))
K = (y-1)*(y-e)**2*(y**2-s*y+r); q = [Iy((1-y**2)*K*y**k) for k in range(3)]
L = [(35*e**2+14*e+7, 7*e**2+14*e+3, 7*e**2+6*e+3), (21*e**2+42*e+9, 21*e**2+18*e+9, 9*e**2+18*e+5), (21*e**2+18*e+9, 9*e**2+18*e+5, 9*e**2+10*e+5)]
for u, w in zip(q, L): k = cancel(u/(w[0]*r+w[1]*s+w[2])); assert k.is_number and k != 0
F = 63*e**6 + 42*e**5 - 21*e**4 - 12*e**3 + 5*e**2 + 2*e + 1; k = cancel(Matrix(L).det()/F); assert k.is_number and k != 0; print('det =', k, '* F')
Gz = expand(z**6*F.subs(e, 1/z)); assert zero(Gz - (z**6+2*z**5+5*z**4-12*z**3-21*z**2+42*z+63)) and expand(Gz.subs(z, S.ImaginaryUnit)) == 88 + 56*S.ImaginaryUnit
assert Poly(F, e).is_irreducible and Poly(F, e).count_roots() == 0
m7 = lambda f: Poly(f, *sorted(f.free_symbols, key=str), modulus=7) if f.free_symbols else f % 7
assert F.subs(e, 4) % 7 == 0 and diff(F, e).subs(e, 4) % 7 != 0
assert all((w[0]*2 + w[1]*5 + w[2]).subs(e, 4) % 7 == 0 for w in L)          # r = 2, s = 5
assert (L[0][0]*L[1][1] - L[0][1]*L[1][0]).subs(e, 4) % 7 != 0
assert m7(ep.subs(D, 4) - 4*C - 4).is_zero and (1 + 5 + 2) % 7 != 0
G = groebner([expand(w[0]*r+w[1]*s+w[2]) for w in L] + [C**2-s*C+r, ep.subs(D, e)], s, r, C, e, order='grevlex'); assert G.exprs == [1]; print('Case 3: OK, unit ideal')
print('ALL CHECKS PASSED')
