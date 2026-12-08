"""Exact identities of CHECK.md [X] (sympy, own derivation) and tests of iv.py and of the formulas in build28.py."""
import random
from itertools import product
import sympy as sp
from fractions import Fraction as Fr
from build28 import *
import iv                                                                     # the module (build28 exports a function of the same name)
s, c, d, k, x, y, w, al, be, D_, h, a0, b0, r2, r3 = sp.symbols('s c d k x y w alpha beta D h a0 b0 r2 r3'); R_ = sp.Rational
z = lambda e: sp.cancel(sp.together(sp.expand(e))) == 0; In = lambda f: sp.integrate(sp.expand(f), (s, 0, s)); at = lambda f, p, j=0: sp.diff(f, s, j).subs(s, p) if j else sp.sympify(f).subs(s, p); X_ = sp.expand
random.seed(28)
# openings: stage 5 has order 4 (all 31 words of length <= 4), c_4 = 1
K = 6*r2*r3-4*(r2+r3)+3
gen = [r3*(r3-r2)/(2*r2*(1-2*r2)), (1-r2)*(r2+r3-1-(2*r3-1)**2)/(2*r2*(r3-r2)*K), (1-2*r2)*(1-r2)*(1-r3)/(r3*(r3-r2)*K), (2*r3-1)/(12*r2*(r3-r2)*(1-r2)), (1-2*r2)/(12*r3*(r3-r2)*(1-r3)), K/(12*(1-r2)*(1-r3)), r3]
spe = [1/(8*r2), -1/(2*r2), sp.Integer(2), sp.Integer(0), R_(2, 3), R_(1, 6), R_(1, 2)]
for nm, (a32, a42, a43, b2, b3, b4, e3) in (('right', gen), ('left', spe)):
    A = sp.Matrix([[0]*5, [r2, 0, 0, 0, 0], [e3-a32, a32, 0, 0, 0], [1-a42-a43, a42, a43, 0, 0], [1-b2-b3-b4, b2, b3, b4, 0]]); C = sp.diag(0, r2, e3, 1, 1); m = 0
    for l in range(5):
        for W in product('XY', repeat=l):
            u = sp.ones(5, 1); p = sp.Integer(1)
            for q in reversed(W): u = ((A if q == 'X' else C)*u).applyfunc(sp.cancel); p = In(p) if q == 'X' else X_(s*p)
            assert z(u[4]-at(p, 1)), (nm, W); m += 1
    if nm == 'left': q2 = (A*C*sp.ones(5, 1)-C*C*sp.ones(5, 1)/2).applyfunc(sp.cancel); assert list(q2[2:, 0]) == [0, 0, 0] and z(q2[1]+r2**2/2) and A[4, 1] == 0
    print('opening', nm, ': stage 5 has order 4,', m, 'words')
print('left opening: Ac - c^2/2 = -(c_2^2/2) e_2 on the stages 1..5, a_52 = 0')
# left half
q = s*(s-d); qq = X_(q*sp.diff(q, s)); u4 = X_((s-k)*qq); n6 = lambda f, a, x: at(f, a, 1)+(a-x)/x*at(f, 0, 1)
assert z(In(qq)-q**2/2) and z(n6(q**2, d, k)) and z(n6(u4, d, k)) and z(2*In(u4)-(s-k)*q**2+In(q**2)); print('nu_6 kills J(qq\'), (t-k)qq\'; 2J(u4) = (t-k)q^2 - Jq^2')
co = sp.symbols('f0:8'); f = sum(v*s**i for i, v in enumerate(co)); assert z(at(In((s-x)*f), x)+at(In(In(f)), x)); print('I_x((t-x)f) = -I_x(Jf)')
F5 = s**2*(s-x)**2*(s-y)**2; assert z(In((s-w)*sp.diff(F5, s))-(s-w)*F5+In(F5)); print('J((t-w)F5\') = (t-w)F5 - JF5')
xi = sp.Symbol('xi'); ks = xi*(xi-1)*(4*xi-5)/(6*xi**2-15*xi+10); q1, qq1 = q.subs(d, 1), qq.subs(d, 1); assert z(at(In(In(s*qq1)), xi)/at(In(In(qq1)), xi)-ks)
av = ks**3*(6*ks**2-15*ks+10); lam = [at(sp.diff(s**(2+i)*(s-xi)**2, s), ks)-av*at(sp.diff(s**(2+i)*(s-xi)**2, s), 1) for i in range(3)]; num = sp.factor_list(sp.numer(sp.together(lam[0]*lam[2]-lam[1]**2)))
p14 = sp.Poly([9216, -161280, 1316160, -6634368, 23060256, -58423320, 111164817, -161240040, 179000760, -151248000, 95712800, -44001000, 13914000, -2720000, 250000], xi)
print("notes, 9b: formula for k/d correct; factors of lam0 lam2 - lam1^2 (degree, multiplicity):", [(sp.degree(g, xi), m) for g, m in num[1]], '; polynomial of degree 14 of the notes is a factor:', any(sp.Poly(g, xi).monic() == p14.monic() for g, m in num[1]))
# right half
part = lambda v: c*(c-v)/(c-(1+D_)*v); g = 12*D_*(D_+1)/c**2; q = s*(s-c); qq = X_(q*sp.diff(q, s)); p = part(h)
N7 = lambda f: at(f, c, 1)+D_*at(f, 0, 1); N8 = lambda f, v: (c-v)*at(f, c, 2)-v*D_*at(f, 0, 2); N9 = lambda f: at(f, c, 2)+D_*at(f, 0, 2); N10 = lambda f, v: (c-v)*at(f, c, 3)-v*(D_*at(f, 0, 3)+g*at(f, 0, 1)); N11 = lambda f: at(f, c, 3)+D_*at(f, 0, 3)+g*at(f, 0, 1)
assert z((c-h)*(c-p)+D_*h*p) and z(part(p)-h)
assert all(z(N7(X_(v))) for v in (In(q**2), q**2, (s-x)*q**2, In((s-h)*qq))) and z(N7(X_((s-x)*(s-h)*qq)).subs(x, p)) and z(N7(X_((s-h)*qq))-c**2*(c-(1+D_)*h))
assert z(N8(In(q**2), h)) and z(N8(X_((s-x)*q**2), h).subs(x, p)) and z(N8(X_(q**2), h)-2*c**2*(c-(1+D_)*h))
assert z(N9(In(f))-N7(f)) and z(N9(X_((s-h)*f))-2*N7(f)-N8(f, h)); print("nu_7', nu_8', nu_9' correct")
f1 = sp.Symbol('f1'); B5 = In(f1+In(s*(s-c)*(a0*s+b0))); B5 = B5.subs(f1, sp.solve(N7(B5), f1)[0]); assert z(N10(In(B5), h)) and z(N10(X_((s-x)*B5), h).subs(x, p))
assert z(N11(In(f))-N9(f)-g*co[0]) and z(N11(X_((s-h)*f))-3*N9(f)-N10(f, h)-g*co[0])
e = -12*(D_+1); v0 = s+e*(s**3/(6*c**2)-s**4/(6*c**3)+s**5/(20*c**4)); om = In(v0)
assert all(z(N(X_(v))) for v in (om, v0, s*v0) for N in (N9, N11, lambda f: N10(f, h))) and z(In(s*v0)-s*om+In(om)); print("nu_10', nu_11' correct; nu_9', nu_10', nu_11' kill om, v0, s v0; J(s v0) = s om - J om")
assert all(z(N11(X_(v))) for v in (In(om), s*om, s**2*v0)); print("nu_11' kills J om, s om and s^2 v0: the conditions for h in H do not depend on the complement H of ga")
# numbers in build28.py against exact definitions
fr = lambda v: Fr(int(sp.Rational(v).p), int(sp.Rational(v).q)); hit = lambda I_val, v: I_val.a <= fr(v)*2**iv.P <= I_val.b
for i in range(8):
    for j in range(8): assert sp.integrate(X_((1-s)**i*s**j), (s, 0, 1)) == R_(beta[i][j].numerator, beta[i][j].denominator)
assert all(sum(beta[i][l]*WM[l-1][j-1] for l in range(1, 8)) == (i == j) for i in range(1, 8) for j in range(1, 8))
for _ in range(5):
    cv, Dv, hv = (R_(2*random.randint(1, 400)+1, 997) for _ in range(3)); sb = {c: cv, D_: Dv, h: hv}; Ci, Di, Hi = (iv.iv(fr(v)) for v in (cv, Dv, hv))
    assert hit(partner(Ci, Di, Hi), p.subs(sb)); gi = Di*(Di+1)*12/(Ci*Ci); n11 = comb((ONE, der(Ci, 3)), (Di, der0(3)), (gi, der0(1)))
    assert all(hit(n11[i], N11(s**i).subs(sb)) for i in range(8)); n10 = comb((Ci-Hi, der(Ci, 3)), (-Hi*Di, der0(3)), (-Hi*gi, der0(1))); assert all(hit(n10[i], N10(s**i, h).subs(sb)) for i in range(8))
    assert all(hit(I_(Ci)[i], cv**(i+1)/(i+1)) and hit(E_(Ci)[i], cv**i) for i in range(8))
print('beta, its inverse, partner, nu_10\', nu_11\', I_x, delta_x in build28.py agree with the definitions')
P0 = iv.P; iv.P = 40; cnt = rej = 0
for _ in range(30000):
    a, b = sorted(random.randint(-2**43, 2**43) >> random.randint(0, 30) for _ in range(2)); u, v = sorted(random.randint(-2**43, 2**43) >> random.randint(0, 30) for _ in range(2))
    if random.random() < .5: v = u+random.randint(0, 9)
    for m1 in (a, b, random.randint(a, b)):
        for m2 in (u, v, random.randint(u, v)):
            for op in ('+', '-', '*', '/'):
                f_ = {'+': lambda p, q: p+q, '-': lambda p, q: p-q, '*': lambda p, q: p*q, '/': lambda p, q: p/q}[op]
                try: r = f_(iv.I(a, b), iv.I(u, v))
                except ZeroDivisionError: assert op == '/' and u <= 0 <= v; rej += 1; continue
                assert r.a <= f_(Fr(m1, 2**40), Fr(m2, 2**40))*2**40 <= r.b; cnt += 1
iv.P = P0; print('iv.py with 40 bits:', cnt, 'random operations contain the exact result;', rej, 'divisions by intervals with 0 rejected')
# gradients: product and quotient rule against exact derivatives
xs = [Fr(3, 7), Fr(-5, 11)]; U = iv.independent([iv.iv(v) for v in xs]); q_ = (U[0]*U[1]-2)/(U[0]*U[0]+3*U[1])-1/U[1]; X1, X2 = sp.symbols('X1 X2'); Q_ = (X1*X2-2)/(X1**2+3*X2)-1/X2; sb = {X1: R_(3, 7), X2: R_(-5, 11)}
assert hit(q_.v, Q_.subs(sb)) and all(hit(q_.g[i], sp.diff(Q_, v).subs(sb)) for i, v in enumerate((X1, X2))); print('gradient test passed')
for M in ([[1, 2], [2, 4]], [[1, 2, 3], [4, 5, 6], [7, 8, 9]]):
    try: iv.solve([[iv.iv(v) for v in r] for r in M], [[iv.iv(1)] for r in M]); raise SystemExit('ERROR: singular system accepted')
    except ZeroDivisionError: pass
print('control: singular systems rejected')
