"""Group C runner: exact branches and exact orders of Xi, Psi at the four arcs.

Usage: python3 arcs_run.py ARC N [DATADIR] [--perturb]
  ARC in {l1, l5, l6, s11a, s11b}; N = series precision (number of Taylor coefficients).
  l1, l5 use cn.dat, l6 uses ct.dat (candidate centres, read as data); s11a: k = 1/2, s11b: 3k^2-3k-1 = 0,
  centre X = 1 - k, D = T = 1/2, s = 11, b = -24, c = 0 (from the README; checked here).
"""
import sys
import time
from fractions import Fraction
import sympy as sp
from arcs import *  # noqa
from series import NF, LS
import xipsi

GENS = ['v', 'k', 'X', 'D', 'a', 's', 'b', 'eta']


def setup(arc, datadir):
    if arc in ('l1', 'l5', 'l6'):
        rows = read_dat(os.path.join(datadir, 'cn.dat' if arc != 'l6' else 'ct.dat'))
        base, kc, Xc, Dc, sc, bc = rows
        # irreducibility of the base over Q
        kx = sp.Symbol('kx')
        bp = sp.Poly(sum(sp.Rational(c.numerator, c.denominator) * kx**i for i, c in enumerate(base)), kx)
        irr = bp.is_irreducible
        K, kel = make_field(base)
        cen = {'k': poly_at(K, kc, kel), 'X': poly_at(K, Xc, kel), 'D': poly_at(K, Dc, kel),
               's': poly_at(K, sc, kel), 'b': poly_at(K, bc, kel)}
        assert cen['k'] == kel
        l = int(arc[1])
        q = 6 if l == 6 else 5
        use_eta = q == 5
        fr = rows_ring(l, q, use_eta)
        unk = ['k', 'X', 'D', 'a', 's', 'b'] + (['eta'] if use_eta else [])
        return dict(K=K, cen=cen, fr=fr, unk=unk, l=l, q=q, use_eta=use_eta, irreducible=irr,
                    degree=K.n, kind='pole')
    # s = 11 arc
    if arc == 's11a':
        K = NF([0, 1])          # Q
        kel = K(Fraction(1, 2))
    else:
        K, kel = make_field([Fraction(-1), Fraction(-3), Fraction(3)])
    cen = {'k': kel, 'X': 1 - kel, 'D': K(Fraction(1, 2)), 'a': K(Fraction(1, 2)), 's': K(11), 'b': K(-24)}
    fr = rows11_ring()
    return dict(K=K, cen=cen, fr=fr, unk=['k', 'X', 'D', 'a', 's', 'b'], kind='s11', irreducible=True,
                degree=(1 if arc == 's11a' else 2))


def series_rows(S, x, vS, prec):
    """scaled equations as LS (same scaling as the ring version)."""
    K = S['K']
    n = nvals_series(x['k'], x['X'], K, prec)
    if S['kind'] == 's11':
        return eqs.rows_chart(n, vS, x['D'], x['a'], x['s'], x['b'])
    l = S['l']
    extra = []
    if S['use_eta']:
        extra.append(n[6] - vS * x['eta'])
        n[6] = vS * x['eta']
    T = (vS**l) * x['a']
    v6 = vS**6
    pv = [vS**i for i in range(7)]
    n0v = None
    for j in range(1, 7):
        tm = pv[6 - j] * n[j] * THETA[j]
        n0v = tm if n0v is None else n0v + tm
    nnv = [n0v] + [v6 * n[j] for j in range(1, 7)]
    rho = [None] * 7
    for j in range(1, 7):
        rho[j] = T * nnv[j - 1] * j - nnv[j] * (j + 2) + x['s'] * nnv[j]
    rho0 = None
    for j in range(1, 7):
        tm = pv[6 - j] * rho[j] * THETA[j]
        rho0 = tm if rho0 is None else rho0 + tm
    rows = [x['D'] * rho0 - v6 * rho[1] * 2 - x['b'] * v6 * nnv[1]]
    for j in range(2, 7):
        rows.append(x['D'] * rho[j - 1] * j - rho[j] * (j + 1) - x['b'] * nnv[j])
    return rows + extra


def leading_system(S):
    leads = [lead_split(f) for f in S['fr']]
    return leads


def solve_centre(S):
    """complete the centre: unknowns not in the data (a, eta) from the leading equations, and check."""
    K, cen = S['K'], dict(S['cen'])
    leads = leading_system(S)
    idx = {g: i for i, g in enumerate(GENS)}
    if S['kind'] == 'pole':
        # eta: from the leading equation that contains eta linearly with a nonzero coefficient
        missing = [u for u in S['unk'] if u not in cen]
        for u in missing:
            cen[u] = None
        # for solving only: remove factors a (a is a unit at the centre: T = v^l a has order exactly l)
        solve_leads = []
        for e_, g in leads:
            while True:
                q_, r_ = g.div([aa])
                if r_ == 0 and q_[0] != 0:
                    g = q_[0]
                else:
                    break
            solve_leads.append((e_, g))
        for _ in range(3):
            for e_, g in solve_leads:
                syms = {str(s_) for s_ in g.as_expr().free_symbols}
                unknown_here = [u for u in missing if u in syms and cen[u] is None]
                known_ok = all(cen.get(s_) is not None for s_ in syms if s_ not in unknown_here)
                if len(unknown_here) == 1 and known_ok:
                    u = unknown_here[0]
                    # g is a polynomial in u: get coefficients
                    gp = sp.Poly(g.as_expr(), sp.Symbol(u))
                    if gp.degree() != 1:
                        continue
                    co = {}
                    for deg in (1, 0):
                        cexpr = gp.coeff_monomial(sp.Symbol(u)**deg)
                        co[deg] = eval_expr(K, cen, cexpr)
                    if co[1]:
                        cen[u] = -(co[0] / co[1])
        assert all(cen[u] is not None for u in S['unk']), cen
    vals = {idx[u]: cen[u] for u in S['unk']}
    vals[0] = K.zero
    res = [eval_ring(g, {**vals}, K) for e_, g in leads]
    assert not any(res), 'leading system does not vanish at the centre'
    # Jacobian of the leading system
    J = []
    for e_, g in leads:
        row = []
        for u in S['unk']:
            dg = g.diff(Rv.gens[idx[u]])
            row.append(eval_ring(dg, vals, K) if dg else K.zero)
        J.append(row)
    return cen, leads, J


def eval_expr(K, cen, expr):
    expr = sp.expand(expr)
    acc = K.zero
    for term in sp.Add.make_args(expr):
        c_, rest = term.as_coeff_Mul()
        tm = K(Fraction(int(sp.Rational(c_).p), int(sp.Rational(c_).q)))
        for b_, e_ in rest.as_powers_dict().items():
            if b_ == 1:
                continue
            tm = tm * pw(cen[str(b_)], int(e_))
        acc = acc + tm
    return acc


def mat_inv(J, K):
    n = len(J)
    A = [row[:] + [K.one if i == j else K.zero for j in range(n)] for i, row in enumerate(J)]
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col])
        A[col], A[piv] = A[piv], A[col]
        pinv = A[col][col].inv()
        A[col] = [x * pinv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col]:
                f = A[r][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[col])]
    return [row[n:] for row in A]


def branch(S, cen, leads, Jinv, N):
    K = S['K']
    unk = S['unk']
    coeffs = {u: [cen[u]] for u in unk}
    es = [e_ for e_, g in leads]
    for m in range(1, N):
        prec = m + 1
        x = {u: LS(K, 0, coeffs[u] + [K.zero], prec) for u in unk}
        vS = LS.var(K, prec + 20)
        F = series_rows(S, x, vS, prec)
        r = []
        for f, e_ in zip(F, es):
            g = f.shift(-e_)
            assert g.prec >= prec, (g.prec, prec)
            for i in range(0, m):
                assert not g.coeff(i), 'residual at order %d' % i
            r.append(g.coeff(m))
        for i, u in enumerate(unk):
            acc = K.zero
            for j in range(len(unk)):
                acc = acc + Jinv[i][j] * r[j]
            coeffs[u].append(-acc)
    return coeffs


def run(arc, N, datadir, perturb=False):
    t0 = time.time()
    S = setup(arc, datadir)
    K = S['K']
    if perturb:
        S['cen']['X'] = S['cen']['X'] + 1
    try:
        cen, leads, J = solve_centre(S)
    except AssertionError as e_:
        return dict(arc=arc, result='REJECTED: ' + str(e_)[:80])
    Jinv = mat_inv(J, K)
    co = branch(S, cen, leads, J and Jinv, N)
    t1 = time.time()
    prec = N
    x = {u: LS(K, 0, co[u], prec) for u in S['unk']}
    if S['kind'] == 'pole':
        vS = LS.var(K, prec + 40)
        c = vS.inv()
        T = (vS**S['l']) * x['a']
        nu = nvals_series(x['k'], x['X'], K, prec)
    else:
        c = LS.var(K, prec + 40)
        T = x['a']
        nu = nvals_series(x['k'], x['X'], K, prec)
    one = LS.const(K, K.one, 10**6)
    zero = LS(K, 10**6, [], 10**6)
    res0 = {}
    try:
        out = xipsi.compute(nu, c, T, x['s'], one, zero)
    except ArithmeticError as e_:
        out = None
        res0['xipsi'] = 'precision too low: ' + str(e_)
    res = dict(arc=arc, degree=S['degree'], irreducible=S['irreducible'], N=N,
               seconds_branch=round(t1 - t0, 1), seconds_total=round(time.time() - t0, 1))
    res.update(res0)
    if out is not None:
        for key in ('Xi', 'Psi', 'detH'):
            v_, known = out[key].order()
            res['v(%s)' % key] = v_ if known else '>=%d' % v_
        res['Sg_residual_min_val'] = min((r.val if r.co else r.prec) for r in out['Sg_residuals'])
        res['Sg_residual_known_to'] = min(r.prec for r in out['Sg_residuals'])
    # coordinate functions along the branch
    E3 = eqs.evalpoly(eqs.P()['E3'], (x['k'], x['X']), one * 1)
    uu = [eqs.evalpoly(eqs.P()['u%d' % i], (x['k'], x['X']), one * 1) for i in range(3)]
    U = uu[0] + uu[1] * x['D'] + uu[2] * x['D'] * x['D']
    Dl = eqs.evalpoly(eqs.P()['Delta'], (x['k'], x['X']), one * 1)
    kk0 = x['k'] - LS.const(K, co['k'][0], 10**6)
    XX0 = x['X'] - LS.const(K, co['X'][0], 10**6)
    for name, ser in (('E3', E3), ('u', U), ('Delta', Dl), ('D', x['D']), ('X', x['X']), ('k', x['k']),
                      ('k-k0', kk0), ('X-X0', XX0), ('s', x['s']), ('b', x['b'])):
        v_, known = ser.order()
        res['v(%s)' % name] = v_ if known else '>=%d' % v_
    res['leading_jacobian_invertible'] = True
    for name, ser in (('T', T), ('c', c), ('n6', nu[6])):
        v_, known = ser.order()
        res['v(%s)' % name] = v_ if known else '>=%d' % v_
    return res


if __name__ == '__main__':
    arc, N = sys.argv[1], int(sys.argv[2])
    dd = sys.argv[3] if len(sys.argv) > 3 and not sys.argv[3].startswith('--') else \
        os.path.join(HERE, '..', '..', '..', '..', 'cgpt', 'order14-24', 'bb', 'round10')
    print(run(arc, N, dd, '--perturb' in sys.argv))
