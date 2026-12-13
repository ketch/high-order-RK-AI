"""Step 7: README Sec. 8 'II-beta F2' (m = 1) and 'The finite system still open at one endpoint'.
Own construction of D, E, Res_Y(D,E) (quartic and degree-(21,21) factors), D_Y(X), Delta; comparison
with the branch-1 polynomials (argument: path of b1_polys.txt); modular finiteness check.
"""
import sys, random
import sympy as S
import flint
from s8lib import b, t, c, Y, X, Fpoly, Jt
from flintutil import to_fl, to_sym, factors

F = Fpoly(1)
JF = Jt(F)
def row(s):
    return [F.subs(t, s), s * F.subs(t, s), JF.subs(t, s)]
r1, r2 = S.Matrix([row(c)]), S.Matrix([row(c / 2)])
cr = r1.cross(r2)
Pc = S.expand(cr[0] * F + cr[1] * t * F + cr[2] * JF)
q_, rem = S.div(S.Poly(Pc, t), S.Poly(S.expand(t * (t - c) * (t - c / 2)), t))
assert rem.is_zero and q_.degree() == 3
Dt = S.Poly(q_.as_expr(), t, c, b, domain=S.QQ).clear_denoms(convert=True)[1]
cont = S.gcd_list([cf for cf in S.Poly(Dt.as_expr(), t).all_coeffs()])
print('content removed from the cubic (in Z[c,b]):', S.factor(cont))
D = S.expand(S.cancel(Dt.as_expr() / cont))
print('lc_t(D) =', S.factor(S.Poly(D, t).LC()))
num = S.expand(c**5 * F.subs(t, Y) - Y**3 * (6 * Y**2 - 15 * Y * c + 10 * c**2) * F.subs(t, c))
Eq, rr = S.div(S.Poly(num, Y, c, b), S.Poly(S.expand(Y * c * (Y - c)), Y, c, b))
assert rr.is_zero
E = S.Poly(Eq.as_expr(), Y, c, b, domain=S.QQ).clear_denoms(convert=True)[1].as_expr()
DY = S.expand(D.subs(t, Y))
names = ('Y', 'c', 'b')
RDE = to_fl(DY, names).resultant(to_fl(E, names), 'Y')
fl = factors(to_fl(to_sym(RDE), ('c', 'b')))
print('Res_Y(D,E) factors (deg_c, deg_b, mult):', [(q.degrees(), e) for q, e in fl])
P21 = [q for q, e in fl if q.degrees() == (21, 21)][0]
Q4 = [q for q, e in fl if q.degrees() == (4, 4)][0]
Fc = to_fl(S.expand(S.cancel(F.subs(t, c) / c)), ('c', 'b'))
print('quartic factor proportional to F(c)/c:', Q4 == Fc or Q4 == -Fc or (Fc.primitive()[1] in (Q4, -Q4)))
# D_Y(X) and Delta
DX = S.expand(D.subs(t, X))
DYX, rr = S.div(S.Poly(S.expand(DX - DY), X, Y, c, b), S.Poly(X - Y, X, Y, c, b))
assert rr.is_zero
DYX = DYX.as_expr()
q = t * (t - c) * (t - c / 2) * (t - Y)
v = Jt(Jt(q))
a5 = Y**3 * (6 * Y**2 - 15 * Y * c + 10 * c**2)
def dd(u, s1, s2):
    n_, r_ = S.div(S.Poly(S.expand(u.subs(t, s1) - u.subs(t, s2)), X, Y, c, b), S.Poly(s1 - s2, X, Y, c, b))
    assert r_.is_zero
    return n_.as_expr()
def Afun(u):
    n_, r_ = S.div(S.Poly(S.expand(u.subs(t, X)), X, Y, c, b), S.Poly(X, X, Y, c, b))
    assert r_.is_zero
    return n_.as_expr()
def Hfun(u):
    return S.expand(c**5 * dd(u, Y, X) - a5 * dd(u, c, X))
Delta = S.expand(Afun(F) * Hfun(v) - Afun(v) * Hfun(F))
Delta = S.Poly(Delta, X, Y, c, b, domain=S.QQ).clear_denoms(convert=True)[1].as_expr()
DYX = S.Poly(DYX, X, Y, c, b, domain=S.QQ).clear_denoms(convert=True)[1].as_expr()
print('degrees: D_Y(X) in X', S.degree(DYX, X), '; Delta in X', S.degree(Delta, X))
# comparison with the branch-1 polynomials, up to a rational constant
if len(sys.argv) > 1:
    ref = {}
    for line in open(sys.argv[1]):
        nm, pol = line.split(' ', 1)
        ref[nm] = S.sympify(pol.replace('^', '**'))
    for nm, mine in (('W', to_sym(P21)), ('Ds', DY), ('Es', E), ('Xr', DYX), ('V', Delta)):
        r = S.cancel(mine / ref[nm])
        print('compare', nm, 'ratio to branch-1 polynomial:', r, flush=True)
# modular finiteness check: a point of P21 mod p where R = Res_Y(D, Res_X(D_Y, Delta)) != 0
p = int(sys.argv[2]) if len(sys.argv) > 2 else 1000003
rnd = random.Random(11)
Cm = flint.nmod_mpoly_ctx.get(('X', 'Y'), modulus=p)
def red2(expr, b0, c0):
    P = S.Poly(S.expand(expr), X, Y, c, b)
    d = {}
    for (i, j, kc, kb), cf in P.terms():
        val = int(cf) * pow(c0, kc, p) * pow(b0, kb, p) % p
        d[(i, j)] = (d.get((i, j), 0) + val) % p
    return Cm.from_dict({kk: v_ for kk, v_ in d.items() if v_})
P21s = to_sym(P21)
lcD = S.Poly(D, t).LC()
lcDYX = S.Poly(DYX, X).LC()
lcDel = S.Poly(Delta, X).LC()
tried = 0
while tried < 3:
    b0 = rnd.randrange(2, p)
    Pb = S.Poly(S.expand(P21s.subs(b, b0)), c)
    Pbn = flint.nmod_poly([int(x) % p for x in reversed(Pb.all_coeffs())], p)
    roots = [(-int(fa[0]) * pow(int(fa[1]), -1, p)) % p for fa, e in Pbn.factor()[1] if fa.degree() == 1]
    if not roots:
        continue
    c0 = roots[0]
    tried += 1
    if int(S.Poly(lcD, c, b).eval({c: c0, b: b0})) % p == 0 or int(S.Poly(lcDYX, c, b).eval({c: c0, b: b0})) % p == 0:
        print('degree drop at', b0, c0, '- skip'); continue
    LD = red2(lcDel, b0, c0)
    if LD.is_zero():
        print('Delta degree drop - skip'); continue
    R1 = red2(DYX, b0, c0).resultant(red2(Delta, b0, c0), 'X')
    R1u = flint.nmod_poly([int(R1.to_dict().get((0, j), 0)) for j in range(R1.degrees()[1] + 1)], p)
    Du = flint.nmod_poly([int(S.Poly(D, t, c, b).as_expr().subs({t: 0}) and 0) for _ in range(1)], p)
    Dpoly = S.Poly(S.expand(D.subs({c: c0, b: b0})), t)
    Du = flint.nmod_poly([int(x) % p for x in reversed(Dpoly.all_coeffs())], p)
    Rval = Du.resultant(R1u)
    print('point b =', b0, 'c =', c0, 'mod', p, ': P21 = 0, deg_Y R1 =', R1u.degree(), ', R =', int(Rval), flush=True)
