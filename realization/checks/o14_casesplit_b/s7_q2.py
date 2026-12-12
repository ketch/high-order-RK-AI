"""README Section 7: dim Q_2(f) = 6 when the four central columns are independent (own derivation, exact over Q).

Q_2(f) = <f, tf, t^2 f, Jf, tJf, J^2 f>, f in V_5 with f_1 = 1, f_5 != 0 and K in Q_2(f).
A dependence has zero coefficient on f (lowest degree), and the coefficient on Jf is -2 times that on tf.
 case beta = 0: support of f has <= 2 exponents -> f = t + v t^5; test K in <f,Jf,t^2f,tJf,tf>.
 case beta = 1: f_{i+1} = -f_i * Qd(i+1) / (i (i+1)), Qd(j) = gam j(j+1) + eps (j+1) + zet, Qd(6) = 0
   (derived here by comparing coefficients; no use of the README parametrization).
Then K in Q_2(f): all 6x6 minors of [f, Jf, t^2 f, tJf, J^2 f, K] vanish (README: these five span Q_2 here; we also
check rank of the five is 5 at the solutions). Solve exactly; compare with r = 1/d, x = -1/(2d), d = 7..11.
Then partner kernels: A1 (six moments B(t^a J^d f, g), 1<=d<=3, a<=3-d) and A2 (eight tests with node w).
"""
import itertools
import sympy as sp
from lib import t, J, B, K_README as K

def crow(p, lo=1, hi=7):
    P = sp.Poly(sp.expand(p), t)
    return [P.coeff_monomial(t**k) for k in range(lo, hi + 1)]

out = []
# case 1
v = sp.symbols('v')
f = t + v * t**5
M = sp.Matrix([crow(c) for c in (f, J(f), t**2 * f, t * J(f), t * f, K)]).T
mins = [sp.expand(M.extract(list(rows), list(range(6))).det()) for rows in itertools.combinations(range(7), 6)]
g = 0
for m in mins:
    g = sp.gcd(g, m)
print('case beta=0, f = t + v t^5: gcd of 6x6 minors of [f,Jf,t^2f,tJf,tf,K] =', sp.factor(g))
# J^2 f in <t^2 f, tJf> for a two-exponent f
a_, b_ = sp.symbols('a_ b_')
sol = sp.solve(crow(J(J(f)) - a_ * t**2 * f - b_ * t * J(f), 1, 7), [a_, b_], dict=True)
print('  J^2 f in <t^2 f, tJf> for f = t + v t^5:', bool(sol))

# case 2: derive the recurrence from the dependence directly
gam, eps, zet = sp.symbols('gam eps zet')
fi = sp.symbols('f2:6')
f = t + sum(fi[i - 2] * t**i for i in range(2, 6))
dep = sp.expand(t * f - 2 * J(f) + gam * t**2 * f + eps * t * J(f) + zet * J(J(f)))
eqs = crow(dep, 1, 7)
# solve the linear (in f_i) recurrence: degrees 2..6 determine f_2..f_5 and one constraint; degree 7 constraint too
solf = sp.solve(eqs[2:6], fi, dict=True)   # degrees 3..6 determine f_2..f_5
assert len(solf) == 1 and eqs[0] == 0 and eqs[1] == 0
fs = sp.expand(f.subs(solf[0]))
last = sp.factor(sp.expand(eqs[6].subs(solf[0])))
print('case beta=1: degree-7 coefficient after solving =', last, ' (f_5 != 0 forces the bracket = 0)')
fs = sp.expand(fs.subs(zet, -42 * gam - 7 * eps))
print('  f =', [sp.factor(c) for c in crow(fs, 1, 5)])
cols5 = [fs, J(fs), t**2 * fs, t * J(fs), J(J(fs))]
M6 = sp.Matrix([crow(c) for c in cols5 + [K]]).T
top = M6.extract(list(range(5)), list(range(5)))
dtop = sp.factor(top.det())
print('  det of first five coefficient rows of the five columns:', dtop)
e6 = sp.expand(M6.extract([0, 1, 2, 3, 4, 5], list(range(6))).det())
e7 = sp.expand(M6.extract([0, 1, 2, 3, 4, 6], list(range(6))).det())
f5c = crow(fs, 5, 5)[0]
cg = sp.gcd(e6, e7)
print('  common factor of the two augmented minors:', sp.factor(cg))
cgf = [fc for fc, _ in sp.factor_list(cg)[1]]
print('  each common factor divides f_5 (so is excluded by f_5 != 0):', all(sp.rem(sp.Poly(f5c * 120, gam, eps), sp.Poly(fc, gam, eps)) == 0 for fc in cgf))
e6r, e7r = sp.cancel(e6 / cg), sp.cancel(e7 / cg)
R = sp.factor(sp.resultant(e6r, e7r, eps))
print('  Res_eps of the cofactors =', R)
e6, e7 = e6r, e7r
sols = []
for fac, mult in sp.factor_list(R)[1]:
    if not fac.has(gam):
        continue
    for gv in sp.solve(fac, gam):
        gg = sp.gcd(sp.Poly(e6.subs(gam, gv), eps), sp.Poly(e7.subs(gam, gv), eps))
        for ev in sp.solve(gg.as_expr(), eps) if gg.degree() > 0 else []:
            sols.append({gam: gv, eps: ev})
# also gam values making the leading coefficients vanish are covered by the resultant up to a factor; list zero-dim check
print('  number of solutions (gam,eps):', len(sols))
shapes = []
for s_ in sols:
    fsol = sp.expand(fs.subs(s_))
    c = crow(fsol, 1, 5)
    rk = sp.Matrix([crow(cc.subs(s_)) for cc in cols5]).rank()
    if c[4] != 0:
        shapes.append(fsol)
    print('   gam,eps =', s_[gam], s_[eps], ' f coefficients', c, ' rank of the five columns', rk)

# README list
readme = {7: [1, -14, 56, -84, 42], 8: [1, -16, 72, -120, 66], 9: [1, -18, 90, -165, 99], 10: [1, -20, 110, -220, 143],
          11: [1, -22, 132, -286, sp.Rational(1001, 5)]}
mine = sorted([tuple(crow(s, 1, 5)) for s in shapes if crow(s, 1, 5)[4] != 0], key=lambda c: c[1], reverse=True)
print('  admissible shapes match README list (d = 7..11):', mine == [tuple(readme[d]) for d in range(7, 12)])

# partner kernels
gsym = sp.symbols('g1:6')
gpoly = sum(gsym[i] * t**(i + 1) for i in range(5))
w = sp.symbols('w')
for d in range(7, 12):
    f = sum(readme[d][i] * t**(i + 1) for i in range(5))
    a1 = sp.Matrix([[B(t**a * J(f) if dd == 1 else (t**a * J(J(f)) if dd == 2 else t**a * J(J(J(f)))), t**j) for j in range(1, 6)]
                    for dd in (1, 2, 3) for a in range(0, 4 - dd)])
    k1 = a1.nullspace()
    sup1 = sorted({j + 1 for vv in k1 for j in range(5) if vv[j] != 0})
    args = [(t - w) * f, (t - w) * t * f, (t - w) * J(f), (t - w) * t**2 * f, (t - w) * t * J(f), J(J(f)), t * J(J(f)), J(J(J(f)))]
    a2 = sp.Matrix([[B(h, t**j) for j in range(1, 6)] for h in args])
    k2 = a2.nullspace(simplify=True)
    sup2 = sorted({j + 1 for vv in k2 for j in range(5) if sp.simplify(vv[j]) != 0})
    # rank of A2 matrix at generic w and whether it drops only at w = 1: gcd of 4x4 minors of nonzero columns
    nz = [j for j in range(5) if not all(sp.simplify(a2[i, j]) == 0 for i in range(8))]
    sub = a2.extract(list(range(8)), nz)
    g4 = 0
    if len(nz) == 4:
        for rows in itertools.combinations(range(8), 4):
            g4 = sp.gcd(g4, sp.numer(sp.together(sub.extract(list(rows), list(range(4))).det())))
    print(f'  d={d}: A1 kernel dim {len(k1)} support exponents {sup1}; A2 kernel dim {len(k2)} support {sup2}; '
          f'A2 zero columns (exponents) {[j + 1 for j in range(5) if j not in nz]}; gcd of 4x4 minors of others: {sp.factor(g4)}')
