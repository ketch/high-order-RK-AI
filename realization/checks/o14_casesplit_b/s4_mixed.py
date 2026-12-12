"""Section 4 (mixed A-B pairs), second check by an independent route: Groebner bases over Q in Singular.

1. Builds, from the README formulas (own code), the 21 maximal minors of the 7x5 coefficient matrix
   [f, t f, t^2 f, J^2 f, K] (powers 1..7) and the four opposite-state systems in the moments (1).
2. Checks in sympy that the II-beta generators vanish on the physical parametrization of II-beta moments
   (derived here from N((t-X)h) = H F_7(h), F_7(h) = h(Y) - a h(c), N(J^2 q) = 0).
3. Writes Singular scripts sing_<state>.sing that compute std over QQ and test that every monomial of the
   certificate degree lies in the ideal (5 for I-alpha, 9 for I-beta and II-alpha, bidegree (12,10) for II-beta);
   plus relaxed controls (row t^7 dropped) that must have projective zeros.
Run: python3 s4_mixed.py  (writes sing_*.sing), then Singular -q sing_X.sing on the workstation.
"""
import sympy as sp
from math import factorial
from lib import t, J, B, K_README as K

f = sp.symbols('f1:6')
u, v = sp.symbols('u v')
F = sum(f[i] * t**(i + 1) for i in range(5))

def crow(p):
    P = sp.Poly(sp.expand(p), t)
    return [P.coeff_monomial(t**k) for k in range(1, 8)]

cols = [F, t * F, t**2 * F, J(J(F)), K]
M = sp.Matrix([crow(c) for c in cols]).T  # 7 x 5
n_expr = {j: sum(sp.Rational(factorial(i + 1) * factorial(j), factorial(i + 1 + j + 3)) * f[i] for i in range(5)) for j in range(0, 8)}
# sanity: n_j = B(J^2 f, t^j)
assert all(sp.expand(n_expr[j] - B(J(J(F)), t**j)) == 0 for j in range(1, 7))
GENS = list(f) + [u, v]
n = {j: sp.Poly(n_expr[j], *GENS, domain='QQ') for j in n_expr}

def states():
    S = {}
    m = {j: n[j] * sp.Rational(1, j * (j - 1)) for j in range(3, 7)}
    S['Ia'] = [m[3] * m[5] - m[4]**2, m[3] * m[6] - m[4] * m[5], m[4] * m[6] - m[5]**2]
    a_, b_, c_, d_, e_ = n[2], n[3], n[4], n[5], n[6]
    cub = [c_**3, b_*c_*d_, b_**2*e_, a_*d_**2, a_*c_*e_]
    qua = [c_**2*d_**2, c_**3*e_, b_*d_**3, b_*c_*d_*e_, b_**2*e_**2, a_*d_**2*e_]
    tab = {'Ib': ([-20, 44, -26, -27, 29], [-87, 125, 116, -188, 32, 2]),
           'IIa': ([-675, 1440, -800, -864, 900], [-4725, 7200, 6480, -11160, 2000, 216])}
    for s in ('Ib', 'IIa'):
        S[s] = [sum(c * mm for c, mm in zip(tab[s][0], cub)), sum(c * mm for c, mm in zip(tab[s][1], qua))]
    S['IIb'] = iib_gens(n, u, v)
    return S

def iib_gens(n, u, v):
    if isinstance(n[1], sp.Poly):
        u, v = sp.Poly(u, *GENS, domain='QQ'), sp.Poly(v, *GENS, domain='QQ')
    h = {j: v * n[j + 1] - u * n[j] for j in range(1, 6)}
    D = h[1]*h[3] - h[2]**2; S_ = h[1]*h[4] - h[2]*h[3]; P = h[2]*h[4] - h[3]**2
    A = 6*D*h[5] - 10*P*h[3]; Bq = -15*D*h[4] + 10*S_*h[3]
    G = 4*D*n[6] - 6*S_*n[5] + 10*P*n[4]; E = -3*D*n[5] + 5*S_*n[4] - 10*P*n[3]
    qua = [-4725, 7200, 6480, -11160, 2000, 216]
    a_, b_, c_, d_, e_ = 2*h[1], 3*h[2], 4*h[3], 5*h[4], 6*h[5]
    mons = [c_**2*d_**2, c_**3*e_, b_*d_**3, b_*c_*d_*e_, b_**2*e_**2, a_*d_**2*e_]
    g2 = sum(c * mm for c, mm in zip(qua, mons))
    return [D*h[5] - S_*h[4] + P*h[3], g2, A*E - Bq*G, D*G**2 + S_*G*E + P*E**2]

def check_iib_param():
    """II-beta physical moments: n_{j+1} - X n_j = H (Y^j - a c^j), j>=1; N(J^2 q) = 0."""
    c, Y, X, H, n1 = sp.symbols('c Y X H n1')
    kk = Y / c
    a = kk**3 * (6*kk**2 - 15*kk + 10)
    nn = {1: n1}
    for j in range(1, 6):
        nn[j + 1] = sp.expand(X * nn[j] + H * (Y**j - a * c**j))
    q = t * (t - c) * (t - c / 2) * (t - Y)
    J2q = sp.Poly(sp.expand(J(J(q))), t)
    lin = sp.expand(sum(J2q.coeff_monomial(t**j) * nn[j] for j in range(1, 7)))
    # README's integrated equation must be proportional to N(J^2 q)
    readme = 4*nn[6] - (9*c + 6*Y)*nn[5] + (5*c**2 + 15*c*Y)*nn[4] - 10*c**2*Y*nn[3]
    ratio = sp.cancel(readme / lin)
    print('II-beta: README integrated equation / N(J^2 q) =', ratio)
    import random
    random.seed(1)
    allzero, negok = True, [0, 0, 0, 0]
    for trial in range(6):
        val = {c: sp.Rational(random.randint(1, 97), random.randint(1, 97)), Y: sp.Rational(random.randint(-97, 97), random.randint(1, 97)),
               X: sp.Rational(random.randint(-97, 97), random.randint(1, 97)), H: 1}
        lv = lin.subs(val)
        sol = sp.solve(lv, n1)[0]
        nv = {j: nn[j].subs(val).subs(n1, sol) for j in nn}
        gens = iib_gens({j: nv.get(j, 0) for j in range(0, 8)}, val[X], 1)
        allzero = allzero and all(g == 0 for g in gens)
        nv[6] += 1
        gens2 = iib_gens({j: nv.get(j, 0) for j in range(0, 8)}, val[X], 1)
        negok = [a + (g != 0) for a, g in zip(negok, gens2)]
    print('II-beta: four generators vanish at 6 random rational physical points (c,Y,X):', allzero)
    print('II-beta: negative control (n_6 + 1): number of the 6 points at which generator 1..4 is nonzero:', negok)
    return allzero

def sing_poly(p):
    if isinstance(p, sp.Poly):
        p = p.as_expr()
    s = str(sp.expand(p)).replace('**', '^')
    return s

def write_sing(name, gens, deg, relax=False, bideg=None):
    vars_ = 'f1,f2,f3,f4,f5' + (',u,v' if bideg else '')
    rows = 6 if relax else 7
    Mm = M[:rows, :]
    lines = ['option(redSB);', f'ring R = 0,({vars_}),dp;',
             f'matrix Mc[{rows}][5] = ' + ','.join(sing_poly(Mm[i, j]) for i in range(rows) for j in range(5)) + ';',
             'ideal I = minor(Mc,5);']
    for g in gens:
        g = g.clear_denoms()[1] if isinstance(g, sp.Poly) else g
        lines.append(f'I = I, {sing_poly(g)};')
    lines += ['int t0 = timer;', 'ideal G = std(I);', 'print("dim of std (affine cone) = " + string(dim(G)));']
    if bideg is None:
        lines += [f'ideal mon = maxideal({deg});', 'ideal r = reduce(mon, G);',
                  f'print("monomials of degree {deg} not in ideal: " + string(size(r)));']
    else:
        d1, d2 = bideg
        lines += ['ring S0 = 0,(f1,f2,f3,f4,f5),dp; ideal m1 = maxideal(%d);' % d1,
                  'ring S1 = 0,(u,v),dp; ideal m2 = maxideal(%d);' % d2, 'setring R;',
                  'ideal m1 = imap(S0, m1); ideal m2 = imap(S1, m2);',
                  'int i; int j; int bad = 0;',
                  'for (i=1; i<=size(m1); i++) { for (j=1; j<=size(m2); j++) { if (reduce(m1[i]*m2[j], G) != 0) { bad++; } } }',
                  f'print("monomials of bidegree {bideg} not in ideal: " + string(bad) + " of " + string(size(m1)*size(m2)));']
    lines += ['print("time (s) " + string(timer - t0));', 'quit;']
    fn = f'sing_{name}{"_relaxed" if relax else ""}.sing'
    open(fn, 'w').write('\n'.join(lines) + '\n')
    return fn

if __name__ == '__main__':
    ok = check_iib_param()
    S = states()
    degs = {'Ia': 5, 'Ib': 9, 'IIa': 9}
    for s in ('Ia', 'Ib', 'IIa'):
        print(write_sing(s, S[s], degs[s]), write_sing(s, S[s], degs[s], relax=True))
    print(write_sing('IIb', S['IIb'], None, bideg=(12, 10)), write_sing('IIb', S['IIb'], None, relax=True, bideg=(12, 10)))
