"""Own exact check of Steps 5-6 of order9/PROOF.md and of the (8,10) remark of order9/SHARED.md.
Nothing is imported from the author's scripts.  Everything is done in the variable t with the moments of t(1-t), without pi_3, pi_4, T = t-1/2 or
the substitutions of the proof; the hand elimination is then checked separately.   Run: python3 elimination.py"""
from sympy import *
t, c, d, z, a, X, Rr, la = symbols('t c d z a X R la')          # d = c'
I = lambda f: sum(co/(m[0] + 1) for m, co in Poly(expand(f), t).terms())      # int_0^1
J = lambda f: integrate(expand(f), (t, 0, t))
Js = lambda f: expand(J(f).subs(t, 1) - J(f))
W = t*(1 - t)
th, si = t*(t - c), (1 - t)*(t - d); g, om = diff(expand(th**2), t), diff(expand(si**2), t)
refl = lambda f: expand(f.subs({t: 1 - t, c: 1 - d, d: 1 - c, z: 1 - z}, simultaneous=True))

# ---- Step 5
G = symbols('g1:4'); gg = sum(G[i]*t**(i + 1) for i in range(3))
sol = solve([gg.subs(t, c), integrate(expand(gg), (t, 0, c))], G[:2], dict=True)[0]
assert expand(gg.subs(sol)*4 - G[2]*g) == 0 or simplify(gg.subs(sol) - G[2]*g/4) == 0
assert expand(refl(g) + om) == 0 or expand(refl(g) - om) == 0              # reflection of g is +-om
assert expand(t*J(g) - J(t*g) - J(J(g))) == 0
assert expand(I(om*J(J(g))) + I(si**2*th**2)) == 0
assert expand(om + 4*(1 - t)*(t - d)*(t - (1 + d)/2)) == 0
print('Step 5 identities OK')

# ---- Step 6: the functionals themselves, then the orthogonality relations
R3 = [1, t, t**2]
Qa = (t - 1)*(t - d)**2*(t - c); Qz = (t - c)*(t - d)*(t - z)*(t - (1 + d)/2)
for r in R3:
    f = t*(t - c)*r
    assert expand(I(om*J(f)) + I(si**2*f)) == 0                             # vA acts by -<si^2 f>
    assert expand(I(si**2*f) - I(W*Qa*r)*(-1)) == 0                         # sign: si^2 f = -W Qa r
    assert expand(I((t - z)*om*f) + 4*I(W*Qz*r)) == 0
assert expand(refl(Qa) - t*(t - c)**2*(t - d)) == 0 and expand(refl(Qz) - (t - c)*(t - d)*(t - z)*(t - c/2)) == 0
print('Step 6 functionals and reflected quartics OK')
cond = lambda Q: [numer(together(expand(I(W*Q*r)))) for r in R3]
G1 = groebner(cond(Qa) + cond(refl(Qa)), c, d, order='grevlex'); print('case a_76 = 0, both sides:', G1.exprs); assert G1.exprs == [1]
G2 = groebner(cond(Qz) + cond(refl(Qz)), z, c, d, order='grevlex'); print('case c_6 = c_7, both sides:', G2.exprs); assert G2.exprs == [1]
# one side alone is consistent (so the reflection is needed unless the field is ordered), also with <si^2 th^2> = 0 added
for nm, Q, v in (('a_76 = 0', Qa, (c, d)), ('c_6 = c_7', Qz, (z, c, d))):
    H = groebner(cond(Q), *v, order='lex').exprs; print(f'case {nm}, one side only: unit ideal?', H == [1], '; last element', factor(H[-1]))
    H = groebner(cond(Q) + [numer(together(expand(I(si**2*th**2))))], *v, order='grevlex').exprs; print(f'   with <si^2 th^2> = 0 added: unit ideal?', H == [1])

# ---- statement (2), by my own orthogonalization
def monic_op(n):
    q = symbols('q0:%d' % n); P = t**n + sum(q[i]*t**i for i in range(n)); s = solve([I(W*P*t**k) for k in range(n)], q, dict=True)[0]; return expand(P.subs(s))
p3, p4 = monic_op(3), monic_op(4); T = t - Rational(1, 2)
assert expand(p3 - (T**3 - Rational(3, 28)*T)) == 0 and expand(p4 - (T**4 - T**2/6 + Rational(1, 336))) == 0
print('Res(pi_3, pi_4) =', resultant(p3, p4, t), '; factors of the denominator', factorint(resultant(p3, p4, t).q)); assert resultant(p3, p4, t) != 0
assert I(W*t**2*(t - 1)**2) == Rational(1, 140)

# ---- hand elimination, c = 1 + d, d = a; unknowns X = a^2, R = a Z/2
Z = symbols('Z'); tt = symbols('T')
Q = Poly(expand(((tt - a)**2 - Rational(1, 4))*(tt - a/2)*(tt - Z)), tt).all_coeffs()
assert expand(Q[1] + (5*a/2 + Z)) == 0
lam = Q[1]
put = lambda e: expand(expand(e).subs(Z, 2*Rr/a))                            # only a^even appear after multiplication
e2 = put(Q[2] + Rational(1, 6)); e0 = put(Q[4] - Rational(1, 336)); e1 = put(a*(Q[3] + Rational(3, 28)*lam))
ev = lambda e: expand(sum(co*X**(m[0]//2)*Rr**m[1] for m, co in Poly(e, a, Rr).terms() if m[0] % 2 == 0 or 1/0))
e0, e1, e2 = map(ev, (e0, e1, e2)); print('T^2:', e2, '\nT^0:', factor(e0), '\na*T^1:', e1)
assert expand(e2 - (5*Rr + 2*X - Rational(1, 12))) == 0
q1 = expand(-420*e0.subs(Rr, (Rational(1, 12) - 2*X)/5)); q2 = expand(210*e1.subs(Rr, (Rational(1, 12) - 2*X)/5)); print(q1, '|', q2)
assert q1 == 168*X**2 - 49*X + 3 and q2 == 231*X**2 - 68*X + 1 and expand(168*q2 - 231*q1) == -105*X - 525 and q1.subs(X, -5) == 4448
print('resultant of the quadratics', resultant(q1, q2, X), factorint(resultant(q1, q2, X)))

# ---- (8,10)
K1 = (t - c)*(t - d)*(t - (1 + d)/2); K2 = refl(K1); assert expand(K2 + (t - c)*(t - d)*(t - c/2)) == 0
H = groebner(cond(K1) + cond(K2), c, d, order='grevlex').exprs; print('(8,10):', H); assert H == [1]
for r in R3: assert expand(I(om*t*(t - c)*r) + 4*I(W*K1*r)) == 0
print('(8,10), one side only: unit ideal?', groebner(cond(K1), c, d, order='grevlex').exprs == [1])

# ---- characteristic: which primes >= 11 can occur?  (remark only)
sq = numer(together(expand(I(si**2*th**2))))
print('mod 139, c_6 = c_7, both sides:', groebner(cond(Qz) + cond(refl(Qz)), z, c, d, order='grevlex', modulus=139).exprs)
print('   with <si^2 th^2> = 0:', groebner(cond(Qz) + cond(refl(Qz)) + [sq], z, c, d, order='grevlex', modulus=139).exprs)
print('OK')
