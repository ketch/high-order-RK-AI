"""Step 9: the chart system in (b, k, c, Y) for Singular over Q (exact).

At a solution (k != 0, b != 10, 11, 12), with u = u_R(b,k) the cofactor vector of rows (1,3,4,5) divided by
its content: either u = 0, or w = (1, g2..g5) is a nonzero multiple of u.  The five stage-nine equations
n_{j+1} - X n_j - lam N7(j) = 0 say that (1, -X, -lam) is in the kernel of the 5 x 3 matrix
[n_{j+1}, n_j, N7(j)]_{j=1..5}; hence all ten 3 x 3 minors vanish (homogeneous of degree 2 in n, so they
also vanish at n(u)).  E12 = 120 N(J^2 q) is linear in n.  Necessary system in (b, k, c, Y):
   P_2(b,k), ten minors at n(u), E12 at n(u), [E13 = N7(f)/(cY(Y-c))].
Saturate by k c Y (Y-c) (b-10)(b-11)(b-12) and eliminate k, c, Y.
Usage: python3 s9_chart_sing.py   -> chart_<case>.sing for case in general, general_noE13, b8, b6, b7, cubic"""
import itertools
import sympy as S
from v2lib import middle_matrix, Nmat, N7, E12_in_n, E13, b, k, c, Y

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
Mat = S.Matrix([[n[j], n[j - 1], N7(j)] for j in range(1, 6)])
minors = [S.expand(Mat.extract(list(rows), [0, 1, 2]).det()) for rows in itertools.combinations(range(5), 3)]
e12 = S.expand(E12_in_n(n))
e13 = S.expand(E13())
P2 = None
fl = S.factor_list(S.expand(M.extract([0, 1, 3, 4, 5], list(range(5))).det(method='berkowitz')))
for q, e in fl[1]:
    if S.degree(q, k) == 5:
        P2 = q
assert P2 is not None


def sp(e, gens):
    p = S.Poly(S.expand(e), *gens, domain=S.QQ).clear_denoms(convert=True)[1]
    return str(p.as_expr()).replace('**', '^')


cases = {'general': (None, True), 'general_noE13': (None, False), 'b8': (8, True), 'b6': (6, True), 'b7': (7, True),
         'cubic': ('cubic', True)}
for name, (bval, withE13) in cases.items():
    polys = [P2] + minors + [e12] + ([e13] if withE13 else [])
    if bval == 'cubic':
        polys = polys + [17 * b**3 - 199 * b**2 + 96 * b + 3312]
        gens = (k, c, Y, b)
        nz = k * c * Y * (Y - c)
        elim = 'k*c*Y'
    elif bval is not None:
        polys = [S.expand(p.subs(b, bval)) for p in polys]
        gens = (k, c, Y)
        nz = k * c * Y * (Y - c)
        elim = 'k*c*Y'
    else:
        gens = (k, c, Y, b)
        nz = k * c * Y * (Y - c) * (b - 10) * (b - 11) * (b - 12)
        elim = 'k*c*Y'
    lines = [sp(p, gens) for p in polys if S.expand(p) != 0]
    out = ['LIB "elim.lib";', 'option(redSB);',
           'ring r = 0, (%s), dp;' % ','.join(map(str, gens)),
           'ideal I = ' + ',\n'.join(lines) + ';',
           'poly nz = %s;' % sp(nz, gens),
           'ideal Is = sat(I, nz);   // Singular 4.4: sat returns the saturated ideal',
           'ideal J = std(Is);',
           'print("case %s: dimension (-1 = no solution over C):");' % name, 'dim(J);',
           'ideal E = eliminate(J, %s);' % elim,
           'print("elimination ideal:"); E;',
           'if (size(E) > 0) { if (deg(E[1]) > 0) { factorize(E[1]); } }',
           'quit;']
    open('chart_%s.sing' % name, 'w').write('\n'.join(out) + '\n')
    print('wrote chart_%s.sing with %d polynomials' % (name, len(lines)))
