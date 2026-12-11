"""sos_test.py CASE [DEG]   Idea B: real Positivstellensatz certificates by semidefinite programming, rounded to
rationals and verified exactly.

For equations g_1 = ... = g_r = 0 (rational coefficients) we look for an identity
        1 + sigma + sum_i h_i g_i = 0,   sigma a sum of squares of degree <= 2d, deg(h_i g_i) <= 2d,
which proves that the system has no real solution. sigma = z^T G z, z = monomials of degree <= d, G >= 0.
SDP (cvxpy): maximize lambda_min(G) subject to the coefficient identity and trace(G) <= TRACE*size (env TRACE, default 1000; an interior point is needed for the rounding).
Rounding (Peyrl-Parrilo style): h_i rounded to rationals with denominator <= DEN; then sigma_exact = -1 - sum h_i g_i
is exact, and G is projected exactly (in rationals) onto the affine space of Gram matrices of sigma_exact; the
certificate is accepted iff the projected rational G has an exact LDL^T factorization with D >= 0.

Cases:
  quad1 .. quad4  the univariate "not real" exclusions of the record: 6k^2-15k+10, 2y^2-6y+5, 2x^2-7x+7, 6k^2-13k+8.
  signed2         two-node quadrature with weights (2,-1) exact for degree <= 2: 2c1-c2 = 1/2, 2c1^2-c2^2 = 1/3.
  signedN         N-node quadrature with fixed signed weights WEIGHTS (env, comma separated rationals, sum 1),
                  exact for degree 1..N (N equations in the N nodes); env WEIGHTS="2,-2,1" etc.
"""
import sys, os, time, itertools
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
import cvxpy as cp


def monos(nv, d):
    out = []
    for tot in range(d + 1):
        for e in itertools.product(range(tot + 1), repeat=nv):
            if sum(e) == tot: out.append(e)
    return out


def case(name):
    if name.startswith('quad'):
        k = sp.symbols('k')
        g = {'quad1': 6*k**2 - 15*k + 10, 'quad2': 2*k**2 - 6*k + 5, 'quad3': 2*k**2 - 7*k + 7, 'quad4': 6*k**2 - 13*k + 8}[name]
        return [k], [g]
    if name == 'signed2':
        c1, c2 = sp.symbols('c1 c2')
        return [c1, c2], [2*c1 - c2 - sp.Rational(1, 2), 2*c1**2 - c2**2 - sp.Rational(1, 3)]
    if name == 'signedN':
        w = [sp.Rational(x) for x in os.environ.get('WEIGHTS', '2,-2,1').split(',')]
        assert sum(w) == 1
        cs = sp.symbols('c1:%d' % (len(w) + 1))
        gs = [sum(wi * ci**j for wi, ci in zip(w, cs)) - sp.Rational(1, j + 1) for j in range(1, len(w) + 1)]
        if os.environ.get('CENTER') == '1':                  # nodes c = y + 1/2 (better scaled SDP)
            gs = [sp.expand(g.subs({ci: ci + sp.Rational(1, 2) for ci in cs}, simultaneous=True)) for g in gs]
        return list(cs), gs
    raise SystemExit('unknown case')


def main():
    name = sys.argv[1]; d = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    DEN = int(os.environ.get('DEN', '1000'))
    xs, gs = case(name); nv = len(xs)
    print('# case', name, 'variables', nv, 'equations', len(gs), 'half degree d =', d)
    for g in gs: print('#   ', sp.expand(g), '= 0')
    Z = monos(nv, d); nz = len(Z)
    allm = monos(nv, 2 * d); idx = {m: i for i, m in enumerate(allm)}
    # multipliers h_i: all monomials of degree <= 2d - deg g_i
    polys = [sp.Poly(g, *xs) for g in gs]
    H = [monos(nv, 2 * d - p.total_degree()) if 2 * d >= p.total_degree() else [] for p in polys]
    print('# Gram matrix %d x %d, multiplier unknowns %d, coefficient equations %d' % (nz, nz, sum(len(h) for h in H), len(allm)))
    keep = [i for i in range(len(gs)) if H[i]]                 # equations whose degree exceeds 2d get no multiplier
    gs = [gs[i] for i in keep]; polys = [polys[i] for i in keep]; H = [H[i] for i in keep]
    G = cp.Variable((nz, nz), symmetric=True); hv = [cp.Variable(len(h)) for h in H]; lam = cp.Variable()
    # coefficient of each monomial in 1 + z^T G z + sum h_i g_i
    expr = [0] * len(allm); const = np.zeros(len(allm)); const[idx[tuple([0] * nv)]] = 1
    gram_terms = {}
    for a in range(nz):
        for b in range(nz):
            m = tuple(x + y for x, y in zip(Z[a], Z[b])); gram_terms.setdefault(m, []).append((a, b))
    rows = []
    for m in allm:
        e = const[idx[m]]
        terms = [G[a, b] for a, b in gram_terms.get(m, [])]
        e = e + (sum(terms) if terms else 0)
        for i, p in enumerate(polys):
            for j, hm in enumerate(H[i]):
                for gm, co in p.terms():
                    if tuple(x + y for x, y in zip(hm, gm)) == m: e = e + float(co) * hv[i][j]
        rows.append(e == 0)
    cons = rows + [G - lam * np.eye(nz) >> 0, cp.trace(G) <= float(os.environ.get("TRACE", "1000")) * nz]
    t0 = time.time()
    prob = cp.Problem(cp.Maximize(lam), cons); prob.solve(solver=os.environ.get('SOLVER', 'CLARABEL'))
    print('# SDP status %s, lambda_min %.3g, %.2f s' % (prob.status, lam.value if lam.value is not None else float('nan'), time.time() - t0))
    if prob.status not in ('optimal', 'optimal_inaccurate'): print('RESULT: no certificate at this degree'); return
    # rounding
    hr = [[Fr(float(v)).limit_denominator(DEN) for v in h.value] for h in hv]
    sig = -1 - sum(sum(sp.Rational(hr[i][j].numerator, hr[i][j].denominator) * sp.prod([x**e for x, e in zip(xs, H[i][j])]) for j in range(len(H[i]))) * gs[i] for i in range(len(gs)))
    sp_sig = sp.Poly(sp.expand(sig), *xs)
    target = {m: Fr(0) for m in allm}
    for mm, co in sp_sig.terms():
        if mm not in target: print('RESULT: rounded sigma has a monomial outside the Gram range'); return
        target[mm] = Fr(int(sp.fraction(co)[0]), int(sp.fraction(co)[1]))
    Gr = [[Fr(float(G.value[a, b])).limit_denominator(DEN) for b in range(nz)] for a in range(nz)]
    for a in range(nz):
        for b in range(a):
            Gr[a][b] = Gr[b][a]
    for m, lst in gram_terms.items():                       # exact projection onto the affine space of Gram matrices
        cur = sum(Gr[a][b] for a, b in lst); dlt = (target[m] - cur) / len(lst)
        for a, b in lst: Gr[a][b] += dlt
    # exact LDL^T
    M = [row[:] for row in Gr]; D = []
    ok = True
    for i in range(nz):
        piv = M[i][i]; D.append(piv)
        if piv < 0: ok = False; break
        if piv == 0:
            if any(M[i][j] != 0 for j in range(i + 1, nz)): ok = False; break
            continue
        for r in range(i + 1, nz):
            f = M[r][i] / piv
            for cc in range(i, nz): M[r][cc] -= f * M[i][cc]
    # exact check of the identity
    zvec = [sp.prod([x**e for x, e in zip(xs, m)]) for m in Z]
    sig_from_G = sp.expand(sum(sp.Rational(Gr[a][b].numerator, Gr[a][b].denominator) * zvec[a] * zvec[b] for a in range(nz) for b in range(nz)))
    ident = sp.expand(1 + sig_from_G + sum(sum(sp.Rational(hr[i][j].numerator, hr[i][j].denominator) * sp.prod([x**e for x, e in zip(xs, H[i][j])]) for j in range(len(H[i]))) * gs[i] for i in range(len(gs))))
    print('# exact identity 1 + sigma + sum h_i g_i =', ident, '; LDL^T pivots >= 0:', ok,
          '; largest denominator', max([f.denominator for row in Gr for f in row] + [f.denominator for h in hr for f in h]))
    if ok and ident == 0:
        print('RESULT: CERTIFIED (exact rational Positivstellensatz identity): no real solution')
        print('h =', [[str(f) for f in h] for h in hr])
        print('D =', [str(f) for f in D])
    else:
        print('RESULT: rounding failed at DEN =', DEN)


if __name__ == '__main__':
    main()
