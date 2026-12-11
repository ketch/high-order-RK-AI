"""sos_own.py: checker A's exact recheck of the Positivstellensatz identities of ../../real_certificates/NOTES.md, Section 4.

For each certified case, the multipliers h_i printed in ../../real_certificates/logs/sos.log, sos2.log are copied here by
hand. sigma := -1 - sum_i h_i g_i is formed in exact rational arithmetic (sympy), and sigma is shown to be a sum of
squares by an explicit rational Gram matrix with an exact LDL^T factorization (all pivots >= 0, and a zero pivot only
with a zero column). Where the Gram matrix is unique (degree 2) it is read off; for signed2 at d = 2 a Gram matrix is
found here with a small numerical search (scipy), rounded, projected exactly onto the Gram matrices of sigma, and then
checked exactly. The identity 1 + sigma + sum h_i g_i = 0 then holds by construction, and z^T G z == sigma is checked by
expansion.
"""
import itertools
from fractions import Fraction as Fr
import sympy as sp
import numpy as np


def monos(nv, d):
    return [e for tot in range(d + 1) for e in itertools.product(range(tot + 1), repeat=nv) if sum(e) == tot]


def ldl_psd(G):
    M = [row[:] for row in G]; n = len(M); piv = []
    for i in range(n):
        p = M[i][i]; piv.append(p)
        if p < 0: return False, piv
        if p == 0:
            if any(M[i][j] != 0 for j in range(i + 1, n)): return False, piv
            continue
        for r in range(i + 1, n):
            f = M[r][i] / p
            for cc in range(i, n): M[r][cc] -= f * M[i][cc]
    return True, piv


def check(name, xs, gs, hs, d, search=False):
    nv = len(xs)
    sigma = sp.expand(-1 - sum(h * g for h, g in zip(hs, gs)))
    Z = monos(nv, d); zv = [sp.prod([x ** e for x, e in zip(xs, m)]) for m in Z]; nz = len(Z)
    poly = sp.Poly(sigma, *xs)
    coef = {m: Fr(int(sp.fraction(cf)[0]), int(sp.fraction(cf)[1])) for m, cf in poly.terms()}
    assert poly.total_degree() <= 2 * d
    slots = {}
    for a_ in range(nz):
        for b_ in range(nz):
            slots.setdefault(tuple(x + y for x, y in zip(Z[a_], Z[b_])), []).append((a_, b_))
    if not search:
        # spread each coefficient evenly over its slots (unique Gram when every monomial has one slot pair)
        G = [[Fr(0)] * nz for _ in range(nz)]
        for mm, lst in slots.items():
            for a_, b_ in lst: G[a_][b_] = coef.get(mm, Fr(0)) / len(lst)
        unique = all(len({tuple(sorted(p)) for p in lst}) == 1 for lst in slots.values())
    else:
        # numerical: maximize the smallest eigenvalue over the affine space of Gram matrices, then round and project
        from scipy.optimize import minimize
        base = np.zeros((nz, nz)); basis = []
        for mm, lst in slots.items():
            for a_, b_ in lst: base[a_, b_] = float(coef.get(mm, Fr(0))) / len(lst)
            pairs = sorted({tuple(sorted(p)) for p in lst})
            for p in pairs[1:]:
                N = np.zeros((nz, nz)); q0 = pairs[0]
                N[p[0], p[1]] += 1; N[p[1], p[0]] += 1; N[q0[0], q0[1]] -= 1; N[q0[1], q0[0]] -= 1
                basis.append(N)
        f = lambda lam: -np.linalg.eigvalsh(base + sum(l * N for l, N in zip(lam, basis)))[0]
        best = minimize(f, np.zeros(len(basis)), method='Nelder-Mead', options={'maxiter': 20000, 'xatol': 1e-10, 'fatol': 1e-12})
        lam = best.x
        print('   numerical Gram search: %d free parameters, smallest eigenvalue %.4g' % (len(basis), -best.fun))
        Gf = base + sum(l * N for l, N in zip(lam, basis))
        G = [[Fr(float(Gf[i, j])).limit_denominator(10 ** 6) for j in range(nz)] for i in range(nz)]
        for i in range(nz):
            for j in range(i): G[i][j] = G[j][i]
        for mm, lst in slots.items():
            cur = sum(G[a_][b_] for a_, b_ in lst); dl = (coef.get(mm, Fr(0)) - cur) / len(lst)
            for a_, b_ in lst: G[a_][b_] += dl
        unique = False
    ok, piv = ldl_psd(G)
    back = sp.expand(sum(sp.Rational(G[i][j].numerator, G[i][j].denominator) * zv[i] * zv[j] for i in range(nz) for j in range(nz)))
    ident = sp.expand(1 + back + sum(h * g for h, g in zip(hs, gs)))
    print('%s: deg sigma %d, Gram %dx%d (unique: %s), z^T G z == sigma: %s, identity 1+sigma+sum h g == 0: %s, LDL pivots >= 0: %s' % (
        name, poly.total_degree(), nz, nz, unique, sp.expand(back - sigma) == 0, ident == 0, ok))
    print('   pivots:', [str(p) for p in piv])
    print('   => %s' % ('CERTIFIED: no real solution' if ok and ident == 0 and sp.expand(back - sigma) == 0 else 'NOT certified'))
    return ok


k = sp.symbols('k')
R = sp.Rational
cases = [('quad1', 6 * k ** 2 - 15 * k + 10, R(-2001, 16)), ('quad2', 2 * k ** 2 - 6 * k + 5, R(-3)),
         ('quad3', 2 * k ** 2 - 7 * k + 7, R(-7, 3)), ('quad4', 6 * k ** 2 - 13 * k + 8, R(-3, 2))]
for name, g, h in cases:
    check(name, [k], [g], [h], 1)
    print('   independent: discriminant of g =', sp.discriminant(g, k), ', leading coefficient', sp.Poly(g, k).LC())

c1, c2 = sp.symbols('c1 c2')
g1 = 2 * c1 - c2 - R(1, 2); g2 = 2 * c1 ** 2 - c2 ** 2 - R(1, 3)
# multiplier monomials in the order of sos_test.monos(2, .): (0,0),(0,1),(1,0),(0,2),(1,1),(2,0),(0,3),(1,2),(2,1),(3,0)
mon2 = [c1 ** e1 * c2 ** e2 for (e1, e2) in monos(2, 3)]
h1 = [R(-3516, 433), R(-18487, 660), R(-33422, 719)]
h2 = [R(28836, 643)]
check('signed2 d=1', [c1, c2], [g1, g2], [sum(x * y for x, y in zip(h1, mon2)), h2[0]], 1)
h1 = [R(x) for x in '-9131/970 -24853/490 -49928/769 -48765/943 -36209/343 -8921/210 -14165/636 -50141/961 -3294/103 -10719/506'.split()]
h2 = [R(x) for x in '20057/351 59735/808 28697/777 33411/901 17281/893 1665/94'.split()]
check('signed2 d=2', [c1, c2], [g1, g2], [sum(x * y for x, y in zip(h1, mon2)), sum(x * y for x, y in zip(h2, mon2))], 2, search=True)
print('   independent: eliminating c2 = 2c1 - 1/2 gives', sp.expand(g2.subs(c2, 2 * c1 - R(1, 2))), 'with discriminant',
      sp.discriminant(sp.expand(g2.subs(c2, 2 * c1 - R(1, 2))), c1))
