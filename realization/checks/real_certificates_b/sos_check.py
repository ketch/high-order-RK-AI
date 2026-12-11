"""Checker B: exact recheck of the Positivstellensatz identities
1 + sigma + sum h_i g_i = 0 (sigma a sum of squares) reported in
realization/real_certificates/logs/sos.log and sos2.log.  The multipliers h are
taken from the logs; sigma := -1 - sum h_i g_i is computed exactly; a Gram
matrix G with sigma = z^T G z is found (unique for the 1-variable cases and for
the 2-variable case with d = 1; for d = 2 a PSD one is searched numerically and
rounded), and PSD is decided by an exact LDL^T factorization."""
import itertools
from fractions import Fraction as Fr
import sympy as sp
import numpy as np
from scipy.optimize import minimize

k, c1, c2 = sp.symbols('k c1 c2')


def ldl_pivots(G):
    G = [list(r) for r in G]
    n = len(G)
    piv = []
    for i in range(n):
        d = G[i][i]
        piv.append(d)
        if d == 0:
            if any(G[i][j] != 0 for j in range(i + 1, n)):
                return piv, False
            continue
        for a in range(i + 1, n):
            f = G[a][i] / d
            for bb in range(i + 1, n):
                G[a][bb] -= f * G[i][bb]
    return piv, all(p >= 0 for p in piv)


def gram_constraints(z, sigma, gens):
    """linear map from symmetric Gram matrices to coefficients of z^T G z"""
    n = len(z)
    idx = [(i, j) for i in range(n) for j in range(i, n)]
    P = sp.Poly(sigma, *gens)
    mons = {}
    for col, (i, j) in enumerate(idx):
        m = sp.Poly(z[i] * z[j] * (1 if i == j else 2), *gens)
        for mon, cf in m.terms():
            mons.setdefault(mon, {})[col] = cf
    target = dict(P.terms())
    for mon in target:
        if mon not in mons:
            raise ValueError('sigma has a monomial outside z z^T: %s' % (mon,))
    rows = sorted(mons)
    M = sp.Matrix([[mons[r].get(col, 0) for col in range(len(idx))] for r in rows])
    rhs = sp.Matrix([target.get(r, 0) for r in rows])
    return idx, M, rhs


def check(name, gs, hs, gens, z, Dlog):
    sigma = sp.expand(-1 - sum(h * g for h, g in zip(hs, gs)))
    ident = sp.expand(1 + sigma + sum(h * g for h, g in zip(hs, gs)))
    idx, M, rhs = gram_constraints(z, sigma, gens)
    sol, params = M.gauss_jordan_solve(rhs)
    n = len(z)
    free = list(params)
    def G_of(vals):
        s = sol.subs(dict(zip(free, vals)))
        G = [[None] * n for _ in range(n)]
        for col, (i, j) in enumerate(idx):
            G[i][j] = G[j][i] = sp.Rational(s[col])
        return G
    if not free:
        G = G_of([])
    else:
        # maximize the smallest eigenvalue over the free parameters, then round
        s0 = np.array([float(x) for x in sol.subs({q: 0 for q in free})])
        dirs = [np.array([float(x) for x in sol.diff(q)]) for q in free]

        def negmin(t):
            v = s0 + sum(tl * d for tl, d in zip(t, dirs))
            Gf = np.zeros((n, n))
            for col, (i, j) in enumerate(idx):
                Gf[i, j] = Gf[j, i] = v[col]
            return -np.linalg.eigvalsh(Gf)[0]
        best = None
        for start in range(5):
            x0 = np.random.RandomState(start).randn(len(free))
            r = minimize(negmin, x0, method='Nelder-Mead', options={'maxiter': 20000, 'xatol': 1e-10, 'fatol': 1e-12})
            if best is None or r.fun < best.fun: best = r
        tv = [sp.Rational(Fr(float(v)).limit_denominator(1000)) for v in best.x]
        G = G_of(tv)
        print('   free Gram parameters %d; numerical max of the smallest eigenvalue %.4g; rounded parameters %s'
              % (len(free), -best.fun, [str(v) for v in tv]))
    piv, psd = ldl_pivots([[sp.Rational(x) for x in r] for r in G])
    back = sp.expand(sum(G[i][j] * z[i] * z[j] for i in range(n) for j in range(n)) - sigma)
    print('%s: sigma = %s' % (name, sigma if len(str(sigma)) < 300 else str(sigma)[:300] + '...'))
    print('   1 + sigma + sum h g == 0: %s;  z^T G z == sigma: %s;  LDL^T pivots %s;  all >= 0: %s' % (
        ident == 0, back == 0, [str(p) for p in piv], psd))
    if Dlog is not None:
        print('   pivots in the author\'s log: %s; equal: %s' % (Dlog, [str(p) for p in piv] == Dlog))
    return ident == 0 and back == 0 and psd


def main():
    R = sp.Rational
    ok = []
    for name, g, h, D in [
        ('quad1', 6 * k ** 2 - 15 * k + 10, R(-2001, 16), ['9997/8', '59291631/1279616']),
        ('quad2', 2 * k ** 2 - 6 * k + 5, R(-3), ['14', '3/14']),
        ('quad3', 2 * k ** 2 - 7 * k + 7, R(-7, 3), ['46/3', '175/552']),
        ('quad4', 6 * k ** 2 - 13 * k + 8, R(-3, 2), ['11', '63/176'])]:
        print('%s: discriminant %s' % (name, sp.discriminant(g, k)))
        ok.append((name, check(name, [g], [h], [k], [1, k], D)))
    g1 = 2 * c1 - c2 - R(1, 2)
    g2 = 2 * c1 ** 2 - c2 ** 2 - R(1, 3)
    print('signed2: real solutions of g1 = g2 = 0: %s' % sp.solve([g1, g2], [c1, c2]))
    # monomial orders to try for the multipliers (the log does not state the order)
    def orders(deg):
        exps = [(i, j) for i in range(deg + 1) for j in range(deg + 1 - i)]
        out = {
            'graded, c1 first': sorted(exps, key=lambda e: (e[0] + e[1], -e[0])),
            'graded, c2 first': sorted(exps, key=lambda e: (e[0] + e[1], e[0])),
            'lex c1 outer': sorted(exps, key=lambda e: (e[0], e[1])),
            'lex c2 outer': sorted(exps, key=lambda e: (e[1], e[0])),
        }
        return {kk: [c1 ** a * c2 ** b for a, b in v] for kk, v in out.items()}
    h1d1 = [R(-3516, 433), R(-18487, 660), R(-33422, 719)]
    h2d1 = R(28836, 643)
    Dd1 = ['2753183/278419', '23823495759016619591/5342466434625619200',
           '14837994834023781302269276792/7919071096862505007486237493']
    for oname, mons in orders(1).items():
        hh1 = sum(a * m for a, m in zip(h1d1, mons))
        sigma = sp.expand(-1 - hh1 * g1 - h2d1 * g2)
        print('signed2 d=1, multiplier monomials %s (%s):' % (mons, oname))
        for zname, z in [('z=(1,c1,c2)', [1, c1, c2]), ('z=(1,c2,c1)', [1, c2, c1])]:
            r = check('   signed2 d=1 ' + zname, [g1, g2], [hh1, h2d1], [c1, c2], z, Dd1)
            ok.append(('signed2 d=1 %s %s' % (oname, zname), r))
    h1d2 = [R(x) for x in ['-9131/970', '-24853/490', '-49928/769', '-48765/943', '-36209/343', '-8921/210',
                           '-14165/636', '-50141/961', '-3294/103', '-10719/506']]
    h2d2 = [R(x) for x in ['20057/351', '59735/808', '28697/777', '33411/901', '17281/893', '1665/94']]
    o3, o2 = orders(3), orders(2)
    for oname in o3:
        hh1 = sum(a * m for a, m in zip(h1d2, o3[oname]))
        hh2 = sum(a * m for a, m in zip(h2d2, o2[oname]))
        sigma = sp.expand(-1 - hh1 * g1 - hh2 * g2)
        # quick necessary condition: sigma >= 0 on a grid
        f = sp.lambdify((c1, c2), sigma, 'numpy')
        X, Y = np.meshgrid(np.linspace(-20, 20, 801), np.linspace(-20, 20, 801))
        mn = float(np.min(f(X, Y)))
        print('signed2 d=2, multiplier order %s: min of sigma on [-20,20]^2 grid = %.4g' % (oname, mn))
        if mn > 0:
            z = [1, c1, c2, c1 ** 2, c1 * c2, c2 ** 2]
            r = check('   signed2 d=2 (%s)' % oname, [g1, g2], [hh1, hh2], [c1, c2], z, None)
            ok.append(('signed2 d=2 %s' % oname, r))
    print('\nSUMMARY')
    for nm, r in ok:
        print('  %-50s %s' % (nm, 'exact identity with PSD Gram matrix' if r else 'not certified'))


if __name__ == '__main__':
    main()
