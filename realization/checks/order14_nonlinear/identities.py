"""Exact identities used in CHECK.md [X] (sympy), a test of the formulas in halves.py against them, and tests of ball.py."""
import random
from fractions import Fraction as Fr
from itertools import product
import sympy as sp
import ball, halves
from ball import B, Q
al, be, s, c, d, k, x, y, Dd, u6, a_, b_, t = sp.symbols('alpha beta s c d k x y D x6 a_ b_ t'); R_ = sp.Rational
zero = lambda e: sp.cancel(sp.together(sp.expand(e))) == 0; random.seed(14)
# ---------- openings: stages 1..5 for c_4 = 1 ----------
g = 6*al*be-4*(al+be)+3
gen = dict(a32=be*(be-al)/(2*al*(1-2*al)), a42=(1-al)*(al+be-1-(2*be-1)**2)/(2*al*(be-al)*g), a43=(1-2*al)*(1-al)*(1-be)/(be*(be-al)*g),
           b2=(2*be-1)/(12*al*(be-al)*(1-al)), b3=(1-2*al)/(12*be*(be-al)*(1-be)), b4=g/(12*(1-al)*(1-be)), be=be)
spe = dict(a32=1/(8*al), a42=-1/(2*al), a43=sp.Integer(2), b2=sp.Integer(0), b3=R_(2, 3), b4=R_(1, 6), be=R_(1, 2))
def opening(o, generic):
    no = [0, al, o['be'], 1, 1]; A = sp.zeros(5, 5); A[1, 0] = al; A[2, 1] = o['a32']; A[2, 0] = no[2]-o['a32']; A[3, 1] = o['a42']; A[3, 2] = o['a43']; A[3, 0] = 1-o['a42']-o['a43']
    A[4, 1], A[4, 2], A[4, 3] = o['b2'], o['b3'], o['b4']; A[4, 0] = 1-o['b2']-o['b3']-o['b4']; C = sp.diag(*no); n = 0
    for l in range(5):
        for w in product('XY', repeat=l):
            u = sp.ones(5, 1); p = sp.Integer(1)
            for q in reversed(w): u = (A if q == 'X' else C)*u; p = sp.integrate(p, (s, 0, s)) if q == 'X' else sp.expand(s*p)
            assert zero(u[4]-p.subs(s, 1)), w; n += 1
    for _ in range(20):                                                     # the class Half uses the same numbers
        p, q, e = (Fr(random.randint(-300, 300)*2+1, 997) for _ in range(3)); q = q if generic else Fr(1, 2); H = halves.Half(Q(p*e), Q(q*e), Q(e), generic)
        for i in range(5):
            for j in range(i): v = sp.Rational(A[i, j].subs({al: R_(p.numerator, p.denominator), be: R_(q.numerator, q.denominator)})); assert (H.A[i][j]-Q(Fr(int(v.p), int(v.q))*e)).has0()
    return A, C, n
for name, o, G in (('general', gen, True), ('c_3 = c_4/2', spe, False)): A, C, n = opening(o, G); print('opening', name, ': stage 5 has order 4 for all', n, 'words of length <= 4; class Half agrees')
one = sp.ones(5, 1); m = (A*C*one-C*C*one/2).applyfunc(sp.cancel); assert list(m[2:, 0]) == [0, 0, 0] and m[1] != 0; print('left opening: Ac - c^2/2 =', list(m), '(c_4 = 1)')
# ---------- left half ----------
I = lambda f: sp.integrate(sp.expand(f), (s, 0, s)); D = lambda f, p, j=1: sp.diff(f, s, j).subs(s, p)
q = s*(s-d); qq = q*sp.diff(q, s); n6 = lambda f: D(f, d)+(d-x)/x*D(f, 0)
assert zero(2*I((s-x)*qq)-(s-x)*q**2+I(q**2)) and zero(2*I(qq)-q**2) and zero(n6(q**2)) and zero(n6(sp.expand((s-x)*qq))) and zero(qq-2*s*(s-d)*(s-d/2))
r = k/d; t7 = r**3*(6*r*r-15*r+10); Jq = I(q**2); assert zero(Jq.subs(s, k)-t7*Jq.subs(s, d))
n7 = lambda f: f.subs(s, k)-t7*f.subs(s, d); f4 = sp.expand((s-k)*qq)
assert all(zero(n7(sp.expand(e))) for e in (I(q**2), I(f4), (s-k)*q**2, (s-k)*f4, f4)) and zero(n7(q**2)-(k*(k-d))**2); print('left half: conditions for nu_6, nu_7 (node c_6 = c_7 = k), B_4 = <(t-k)qq\'>')
# ---------- right half ----------
g_ = 12*Dd*(Dd+1)/c**2; part = lambda h: c*(c-h)/(c-(1+Dd)*h); q = s*(s-c); qq = q*sp.diff(q, s); f = sum(sp.Symbol('f%d' % i)*s**i for i in range(7)); f0 = f.subs(s, 0)
assert zero(part(part(x))-x) and zero((c-x)*(c-part(x))+Dd*x*part(x))
N7 = lambda f: D(f, c)+Dd*D(f, 0); N9 = lambda f: D(f, c, 2)+Dd*D(f, 0, 2); N11 = lambda f: D(f, c, 3)+Dd*D(f, 0, 3)+g_*D(f, 0)
N8 = lambda f, x9: (c-x9)*D(f, c, 2)-x9*Dd*D(f, 0, 2); N10 = lambda f, x11: (c-x11)*D(f, c, 3)-x11*(Dd*D(f, 0, 3)+g_*D(f, 0)); E = sp.expand
assert all(zero(N7(E(e))) for e in (I(q**2), q**2, s*q**2, I((s-x)*qq))) and zero(N7(E((s-x)*qq))-c**2*(c-(1+Dd)*x)) and zero(sp.cancel(N7(E((s-y)*(s-x)*qq))).subs(y, part(x)))
assert zero(N8(I(q**2), x)) and zero(N8(E((s-y)*q**2), x).subs(y, part(x))) and zero(N8(E(q**2), x)-2*c**2*(c-(1+Dd)*x))
assert zero(N9(I(f))-N7(f)) and zero(N9(E((s-x)*f))-2*N7(f)-N8(f, x)); print('right half: nu_7, nu_8 (nodes x_7, x_8 = partners), nu_9 J = nu_7, nu_9(s-x_9) = 2nu_7 + nu_8')
f1 = sp.Symbol('f1'); h = I(I(s*(s-c)*(a_*s+b_)))+f1*s; h = h.subs(f1, sp.solve(N7(h), f1)[0])                                 # B_5 after stage 9: f''(0) = f''(c) = 0, nu_7(f) = 0
assert zero(N7(h)) and zero(D(h, 0, 2)) and zero(D(h, c, 2)) and zero(N10(I(h), x)) and zero(sp.cancel(N10(E((s-y)*h), x)).subs(y, part(x)))
assert zero(N11(I(f))-N9(f)-g_*f0) and zero(N11(E((s-x)*f))-3*N9(f)-N10(f, x)-g_*f0); print('right half: nu_10 (node x_10 = partner of x_11), nu_11 J = nu_9 + g delta_0, nu_11(s-x_11) = 3nu_9 + nu_10 + g delta_0')
e = -12*(Dd+1); v0 = s+e*(s**3/(6*c**2)-s**4/(6*c**3)+s**5/(20*c**4)); om = I(v0)
assert all(zero(F(E(w))) for w in (om, v0, s*v0) for F in (N9, N11, lambda f: N10(f, x))) and zero(I(s*v0)-s*om+I(om)); print("B_6 after stage 11 contains om = Jv0, v0, sv0;  J(sv0) = s om - J om")
K = sum(int(v.m >> ball.P)*s**i for i, v in enumerate(halves.KPOL)); assert K == sp.expand(s*sp.diff(sp.legendre(7, 2*s-1), s)/56) and all(sp.integrate(sp.expand(56*K*s**i), (s, 0, 1)) == 1 for i in range(7))
ee = sp.Symbol('e'); P1 = sp.expand(12*c**2*N11(K).subs(Dd, -ee/12-1)); P2 = ee**2+12*ee-1350*c**2*ee+1081080*c**6-1853280*c**5+1069200*c**4-237600*c**3
print('K = t L/56, <56 g K> = g(1) for deg g <= 6; 12 c^2 nu_11(K) / (equation of the notes) =', sp.cancel(P1/P2))
# ---------- formulas of halves.py against the definitions above ----------
for _ in range(5):
    cv, Dv, xv = (R_(random.randint(1, 400)*2+1, 997) for _ in range(3)); fr = lambda v: Fr(int(v.p), int(v.q)); sub = {c: cv, Dd: Dv}; P = halves.right_polys(Q(fr(cv)), Q(fr(Dv)))
    for i in range(1, 8): assert (P['n11'][i]-Q(fr(sp.Rational(N11(s**i).subs(sub))))).has0()
    for p_, w in ((P['om'], om), (P['v0'], v0)):
        for i, v in enumerate(p_): assert (v-Q(fr(sp.Rational(sp.expand(w).coeff(s, i).subs(sub))))).has0()
    assert (halves.partner(Q(fr(cv)), Q(fr(Dv)), Q(fr(xv)))-Q(fr(sp.Rational(part(x).subs(sub).subs(x, xv))))).has0()
print('halves.py: om, v0, nu_11, partner agree with these formulas')
P0 = ball.P; ball.P = 40; ball.ONE = 1 << 40; cnt = 0
for _ in range(20000):
    m1, r1, m2, r2 = random.randint(-2**44, 2**44), random.choice([0, 1, random.randint(0, 2**30)]), random.randint(-2**44, 2**44) >> random.randint(0, 20), random.choice([0, 1, random.randint(0, 2**22)])
    for e1 in (-1, 0, 1):
        for e2 in (-1, 1):
            u, w = Fr(m1+e1*r1, 2**40), Fr(m2+e2*r2, 2**40)
            for op in (lambda p, q: p+q, lambda p, q: p-q, lambda p, q: p*q, lambda p, q: p/q):
                try: z = op(B(m1, r1), B(m2, r2))
                except ZeroDivisionError: assert abs(m2) <= r2; continue
                assert abs(op(u, w)*2**40-z.m) <= z.r; cnt += 1
ball.P = P0; ball.ONE = 1 << P0; print('ball arithmetic (40 bits):', cnt, 'random operations contain the exact result')
for M in ([[Q(1), Q(2)], [Q(2), Q(4)]], [[Q(1), Q(2)], [Q(2), B(4 << P0, 5)]]):
    try: ball.solve(M, [[Q(1)], [Q(1)]]); raise SystemExit('ERROR: singular system accepted')
    except ZeroDivisionError: pass
print('control: singular 2 x 2 systems are rejected')
