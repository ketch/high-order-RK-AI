"""Step 11 (positive control, exact): genuine solutions of the complete direct system at b = 6, 7 and at the
roots of the cubic.  With u = u_R(b,k) (rows (1,1),(0,2),(1,2),(0,3)) and u_1 != 0, g = u / u_1 satisfies all
six middle rows on P_2 = 0: rows 1..5 have rank <= 4 identically (the 5x5 minor without row (0,1) is zero,
s2_curve.log) and P_2 = 0 makes row (0,1) dependent on the rows of R, which have rank 4 where u != 0.
System in (k, c, Y, X, lam):  P_2(b,k);  n_{j+1}(u) - X n_j(u) - lam u_1 N7(j) (j = 1..5);  E12(n(u));  E13;
saturated by k c Y (Y-c) u_1.  A standard basis over Q that is not {1} (dim >= 0) proves that solutions of
the complete system exist over C.
Usage: python3 s11_genuine_sing.py  -> genuine_<case>.sing (b6, b7, b8, cubic, cubicext)"""
import sympy as S
from v2lib import middle_matrix, Nmat, N7, E12_in_n, E13, b, k, c, Y, X, lam

R = (1, 3, 4, 5)
M = middle_matrix()
MR = M.extract(list(R), list(range(5)))
v = [S.expand((-1)**j * MR.extract(list(range(4)), [i for i in range(5) if i != j]).det(method='berkowitz'))
     for j in range(5)]
gam = S.gcd_list(v)
u = [S.cancel(x / gam) for x in v]
den = S.ilcm(*[S.Poly(x, b, k).clear_denoms()[0] for x in u])
u = [S.expand(x * den) for x in u]
Nm = Nmat()
n = [S.expand(sum(Nm[j, i] * u[i] for i in range(5))) for j in range(6)]
P2 = None
for q, e in S.factor_list(S.expand(M.extract([0, 1, 3, 4, 5], list(range(5))).det(method='berkowitz')))[1]:
    if S.degree(q, k) == 5:
        P2 = q
eqs = [P2] + [S.expand(n[j] - X * n[j - 1] - lam * u[0] * N7(j)) for j in range(1, 6)] + \
      [S.expand(E12_in_n(n)), S.expand(E13())]


def sp(e, gens):
    p = S.Poly(S.expand(e), *gens, domain=S.QQ).clear_denoms(convert=True)[1]
    return str(p.as_expr()).replace('**', '^')


for name, bval in (('b6', 6), ('b7', 7), ('b8', 8), ('cubic', None)):
    if bval is None:
        gens = (lam, X, Y, c, k, b)
        polys = eqs + [17 * b**3 - 199 * b**2 + 96 * b + 3312]
        nz = k * c * Y * (Y - c) * u[0]
    else:
        gens = (lam, X, Y, c, k)
        polys = [S.expand(e.subs(b, bval)) for e in eqs]
        nz = S.expand((k * c * Y * (Y - c) * u[0]).subs(b, bval))
    lines = [sp(p, gens) for p in polys if S.expand(p) != 0]
    out = ['LIB "elim.lib";', 'option(redSB);',
           'ring r = 0, (%s), dp;' % ','.join(map(str, gens)),
           'ideal I = ' + ',\n'.join(lines) + ';',
           'poly nz = %s;' % sp(nz, gens),
           'ideal Is = sat(I, nz);   // Singular 4.4: sat returns the saturated ideal',
           'ideal J = std(Is);',
           'print("genuine %s: dimension (-1 = no solution of the complete system with u_1 != 0):");' % name,
           'dim(J);', 'print("vector space dimension of the quotient (number of solutions with multiplicity, if dim = 0):");',
           'vdim(J);',
           'quit;']
    open('genuine_%s.sing' % name, 'w').write('\n'.join(out) + '\n')
    print('wrote genuine_%s.sing with %d polynomials' % (name, len(lines)))

# the cubic over the number field Q(a), 17a^3 - 199a^2 + 96a + 3312 = 0 (Singular minpoly), b -> a
gens = (lam, X, Y, c, k)
aa = S.Symbol('a')
polys = [S.expand(e.subs(b, aa)) for e in eqs]
nz = S.expand((k * c * Y * (Y - c) * u[0]).subs(b, aa))
def spa(e):
    # integer coefficients (Singular would read 'a^3/12' as a^(3/12))
    p = S.Poly(S.expand(e), *(gens + (aa,)), domain=S.QQ).clear_denoms(convert=True)[1]
    s_ = str(p.as_expr()).replace('**', '^')
    assert '/' not in s_
    return s_
lines = [spa(p) for p in polys if S.expand(p) != 0]
out = ['LIB "elim.lib";', 'option(redSB);',
       'ring r = (0, a), (%s), dp;' % ','.join(map(str, gens)),
       'minpoly = 17*a^3 - 199*a^2 + 96*a + 3312;',
       'ideal I = ' + ',\n'.join(lines) + ';',
       'poly nz = %s;' % spa(nz),
       'ideal Is = sat(I, nz);   // Singular 4.4: sat returns the saturated ideal',
       'ideal J = std(Is);',
       'print("genuine cubic over Q(a): dimension (-1 = no solution of the complete system with u_1 != 0):");',
       'dim(J);', 'print("vector space dimension of the quotient over Q(a):");', 'vdim(J);', 'quit;']
open('genuine_cubicext.sing', 'w').write('\n'.join(out) + '\n')
print('wrote genuine_cubicext.sing with %d polynomials' % len(lines))
