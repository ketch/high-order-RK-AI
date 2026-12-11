"""Check B, part (a)/(b): rebuild the branch-1 system of README Sec. 8 from its formulas,
without the ChatGPT programs or the author's generator, and compare with the author's file.

Usage: python3 mk_system.py AUTHOR_POLYS OUT_POLYS
  AUTHOR_POLYS  copy of b1/b1_polys.txt (lines "name poly")
  OUT_POLYS     my polynomials, same layout (W D E Xr V), variables X,Y,c,b

Units: the endpoint quintic F in units of the nonzero central node k (k = 1); c, Y, X are the
opening nodes of the endpoint end in the same units.  Valuation m = 1.
"""
import sys
import sympy as S

b, t, c, X, Y = S.symbols('b t c X Y')

# --- the endpoint quintic, README Sec. 8: F_1 = 1, F_{i+1} = (i-5)(i+8-b)/((i+1)(i+1-m)) F_i
m = 1
Fc = {m: S.Integer(1)}
for i in range(m, 5):
    Fc[i + 1] = S.expand(Fc[i] * (i - 5) * (i + 8 - b) / ((i + 1) * (i + 1 - m)))
F = sum(Fc[i] * t**i for i in Fc)
JF = S.integrate(F, t)

# Column identity it comes from (README Sec. 8): t(t-k)f = (a+bt)Jf + d J^2 f, a=-k(m+1), d=7(6-b), k=1.
ident = S.expand(t * (t - 1) * F - ((-(m + 1) + b * t) * JF + 7 * (6 - b) * S.integrate(JF, t)))
print('[X] t(t-1)F - ((-2+bt)JF + 7(6-b)J^2F) =', ident, flush=True)
assert ident == 0
print('F_5 =', S.factor(Fc[5]), flush=True)

# --- II-beta genuine F2: (t-G)h in S_F = <F, tF, JF>, h = (t-X) t (t-c)(t-c/2)(t-Y).
row = S.Matrix([F, t * F, JF])
r1, r2 = row.subs(t, c), row.subs(t, c / 2)
cross = r1.cross(r2)
comb = S.expand((row.T * cross)[0])          # = mu * (t-G) h, mu != 0 at an admissible point
dq, rem = S.div(S.Poly(comb, t), S.Poly(t * (t - c) * (t - c / 2), t))
assert rem.is_zero
d = dq                                         # Poly in t over Q[c,b], degree 3
assert d.degree() == 3
dcoef = [S.Poly(a, c, b) for a in d.all_coeffs()]
den = S.ilcm(*[a.clear_denoms()[0] for a in dcoef])
dZ = [S.Poly(den * a.as_expr(), c, b, domain=S.ZZ) for a in dcoef]
cont = dZ[0]
for a in dZ[1:]:
    cont = cont.gcd(a)
print('[X] content of the cubic d(t) in Z[c,b]:', S.factor(cont.as_expr()), flush=True)
Dt = sum(S.Poly(S.cancel(a.as_expr() / cont.as_expr()), c, b).as_expr() * t**(3 - i) for i, a in enumerate(dZ))
Dt = S.expand(Dt)
lcD = S.Poly(Dt, t).LC()
print('[X] lc_t(D) factors:', [(S.Poly(q, c, b).degree_list(), e) for q, e in S.factor_list(lcD)[1]], flush=True)

# --- stage-seven equation of opening II, divided by Y c (Y-c)
aY = Y**3 * (6 * Y**2 - 15 * Y * c + 10 * c**2)
num = S.expand(c**5 * F.subs(t, Y) - aY * F.subs(t, c))
Eq, rem = S.div(S.Poly(num, Y), S.Poly(Y * c * (Y - c), Y))
assert rem.is_zero
ecoef = [S.Poly(a, c, b) for a in Eq.all_coeffs()]
den = S.ilcm(*[a.clear_denoms()[0] for a in ecoef])
eZ = [S.Poly(den * a.as_expr(), c, b, domain=S.ZZ) for a in ecoef]
econt = eZ[0]
for a in eZ[1:]:
    econt = econt.gcd(a)
print('[X] content of E(Y) in Z[c,b]:', S.factor(econt.as_expr()), ' degree of E in Y:', Eq.degree(), flush=True)
Es = S.expand(sum(S.cancel(a.as_expr() / econt.as_expr()) * Y**(len(eZ) - 1 - i) for i, a in enumerate(eZ)))

# --- resultant and its factors
DY = Dt.subs(t, Y)
R = S.resultant(DY, Es, Y)
fl = S.factor_list(R)
print('[X] Res_Y(D,E): constant', fl[0], 'factors (deg_c, deg_b, mult):',
      [(S.degree(q, c), S.degree(q, b), e) for q, e in fl[1]], flush=True)
quart = [q for q, e in fl[1] if S.degree(q, c) == 4]
W = [q for q, e in fl[1] if S.degree(q, c) == 21]
assert len(quart) == 1 and len(W) == 1 and len(fl[1]) == 2
quart, W = quart[0], W[0]
print('[X] quartic factor proportional to F(c)/c:',
      S.Poly(quart, c, b).monic() == S.Poly(S.cancel(F.subs(t, c) / c), c, b).monic(), flush=True)

# --- divided difference and the stage-nine determinant
Xr = S.expand(S.cancel((DY.subs(Y, X) - DY) / (X - Y)))
q = t * (t - c) * (t - c / 2) * (t - Y)
v = S.integrate(S.integrate(q, t), t)


def Afun(u):   # u(X)/X as divided difference (u(0) = 0)
    return S.cancel(S.expand(u.subs(t, X)) / X)


def Hfun(u):   # c^5 (u(Y)-u(X))/(Y-X) - aY (u(c)-u(X))/(c-X)
    return S.expand(c**5 * S.cancel((u.subs(t, Y) - u.subs(t, X)) / (Y - X))
                    - aY * S.cancel((u.subs(t, c) - u.subs(t, X)) / (c - X)))


# check that A,H kill (t-X)u resp. give c^5 * F7(u) on a generic u in V_5
us = S.symbols('u1:6')
ug = sum(us[i - 1] * t**i for i in range(1, 6))
assert S.expand(Afun(S.expand((t - X) * ug))) == 0
assert S.expand(Hfun(S.expand((t - X) * ug)) - (c**5 * ug.subs(t, Y) - aY * ug.subs(t, c))) == 0
print('[X] A((t-X)u) = 0 and H((t-X)u) = c^5 u(Y) - Y^3(6Y^2-15Yc+10c^2) u(c) for u in V_5', flush=True)
Delta = S.expand(Afun(F) * Hfun(v) - Afun(v) * Hfun(F))


def prim(p, gens):
    P = S.Poly(p, *gens, domain=S.QQ).clear_denoms(convert=True)[1]
    return P.primitive()[1]


gens = (X, Y, c, b)
mine = {'W': prim(W, gens), 'Ds': prim(DY, gens), 'Es': prim(Es, gens), 'Xr': prim(Xr, gens), 'V': prim(Delta, gens)}
author = {}
for line in open(sys.argv[1]):
    name, p = line.split(' ', 1)
    author[name] = S.Poly(S.sympify(p.replace('^', '**'), locals={'b': b, 'c': c, 'X': X, 'Y': Y, 'kc': S.Symbol('kc')}),
                          *gens) if name != 'P1' else None
for name, P in mine.items():
    A = author[name]
    same = (P == A) or (P == -A)
    print('compare', name, 'terms', len(P.terms()), 'degrees', P.degree_list(), 'equal to author up to sign:', same, flush=True)
    assert same
lcA = S.Poly(S.sympify(open(sys.argv[3]).read().replace('^', '**')), c, b) if len(sys.argv) > 3 else None
if lcA is not None:
    L = S.Poly(S.Poly(mine['Ds'].as_expr(), Y).LC(), c, b)
    print('lc_Y(D) equal to author lcD.txt up to sign:', L == lcA or L == -lcA, flush=True)
    print('lc_Y(D) factors:', [(S.Poly(q, c, b).degree_list(), e) for q, e in S.factor_list(L.as_expr())[1]], flush=True)

# --- the exceptional shapes where rank [row(c); row(c/2)] <= 1 (README Sec. 8)
H1 = S.Poly(S.cancel(F / t), t)
ratio = S.resultant(H1.as_expr(), H1.as_expr().subs(t, 2 * t), t)
common = S.resultant(S.cancel(F / t), S.cancel(JF / t**2), t)
print('[X] Res_t(F/t, F(2t)/t) factors:', S.factor_list(ratio)[1], flush=True)
print('[X] Res_t(F/t, JF/t^2) factors:', S.factor_list(common)[1], flush=True)

with open(sys.argv[2], 'w') as fh:
    for name in ('W', 'Ds', 'Es', 'Xr', 'V'):
        s = str(mine[name].as_expr()).replace('**', '^')
        assert '(' not in s and '/' not in s
        fh.write(name + ' ' + s + '\n')
print('DONE', flush=True)
