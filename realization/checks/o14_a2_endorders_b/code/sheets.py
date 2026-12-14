"""Per-sheet exact orders of Q~, I_L~, I_R~ at w = 0 or w = 1 (own code).

For each terminal Newton-Puiseux branch of R(w,Y) (puiseux.py):
  1. Y(tau) exactly to a chosen precision (w = x0 + tau^E);
  2. f(tau): an adjugate column of M(w, yg - Y h) evaluated on the sheet is lambda * v4(f) (corank one,
     certified by a nonzero entry); f_i / f_m = adj[f_m^3 f_i] / adj[f_m^4];
  3. g(tau): signed maximal minors of four rows of the 8x5 matrix A(w,f) (kernel of rank four, certified by a
     nonzero minor vector);
  4. checks to the working precision: all eight forms vanish, yg(g) - Y h(g) = 0, h(f(0)) and h(g(0)) nonzero;
  5. orders of Q, I_L = I(S(g,1-w)), I_R = I(S(f,w)) on the normalized shapes f/h(f), g/h(g).
Every series carries its exact absolute precision (kseries.py); an order is exact only if the series is nonzero
to its precision, otherwise a lower bound.  For I = Res(F,B)/(Res(D,E)^3 J4^15) the order is exact only if all
three orders are exact; if only the denominators are exact, lb(Res(F,B)) - 3 ord Res(D,E) - 15 ord J4 is a
lower bound; otherwise the lower bound 0 (polynomiality).
usage: sheets.py polys.pkl x0 Ntail [branch indices]
"""
import sys, pickle, json, itertools, time
from fractions import Fraction as Fr
import flint
from kseries import Field, S, INF, QP, Q, det_valuation, ser_div
import puiseux as PU
from forms import central_forms_rational
from cuts import moments, I_parts, sylvester, Q_cut

ZP = flint.fmpz_poly
h = PU.h
yg = PU.yg


class RS:
    def __init__(self, K):
        self.K = K

    def zero(self):
        return S.zero(self.K)

    def one(self):
        return S.const(self.K, [Q(1)] + [Q(0)] * (self.K.d - 1))

    def sc(self, x, q):
        return x.scalar(Q(q.numerator, q.denominator))


def wseries(K, x0, E, N):
    """w = x0 + tau^E as exact series."""
    c = [Q(0)] * (E + 1)
    c[0] = Q(x0)
    c[E] += Q(1)
    return S(K, [QP(c)] + [QP(0)] * (K.d - 1))


def poly_w_at(K, p, x0, E, N):
    """integer polynomial p(w) (list of ints) evaluated at w = x0 + tau^E, truncated at tau^N."""
    pp = ZP(p)
    if x0 == 1:
        pp = pp(ZP([1, 1]))
    cs = pp.coeffs()
    nc = [Q(0)] * (E * (len(cs) - 1) + 1) if cs else [Q(0)]
    for j, x in enumerate(cs):
        if E * j < N:
            nc[E * j] = Q(int(x))
    return S(K, [QP(nc[:N])] + [QP(0)] * (K.d - 1), N)


def eval_bivar(K, coeffY, Y, x0, E, N):
    """sum_k a_k(w) Y^k with a_k integer w-polys, on the sheet; precision N."""
    acc = poly_w_at(K, coeffY[-1], x0, E, N)
    for k in range(len(coeffY) - 2, -1, -1):
        acc = (acc * Y).trunc(N) + poly_w_at(K, coeffY[k], x0, E, N)
    return acc.trunc(N)


def ordinfo(s):
    v = s.val()
    return (v, True) if v < s.N else (s.N, False)


def divide_content(adj, cols, x0):
    """divide every adjugate entry of each column by the common power of w (x0 = 0) or w - 1 (x0 = 1)
    dividing all its coefficient polynomials (exact division; ratios f_i/f_m are unchanged)."""
    out = {}
    lin = ZP([-x0, 1])
    for col in cols:
        ents = [adj[col * 25 + e] for e in range(25)]
        polys = [[ZP(c) for c in ent] for ent in ents]
        k = 0
        while all((p % lin).is_zero() for ent in polys for p in ent if not p.is_zero()):
            polys = [[p // lin for p in ent] for ent in polys]
            k += 1
        for e in range(25):
            out[col * 25 + e] = [[int(x) for x in p.coeffs()] for p in polys[e]]
        out[('content', col)] = k
    return out


def analyse_branch(br, res, Cr, x0, Ntail, log):
    K = br['K']
    E = br['E']
    RR = RS(K)
    Y = PU.assemble_Y(br)
    NY = Y.N
    out = {'path': br['hist'], 'E': E, 'd': K.d, 'field': br['field'], 'NY': NY}
    # --- f from the adjugate (common w-power content removed exactly)
    adj = res['adj_div']
    f = None
    for col in range(len(res['adjcols'])):
        ent = {}
        for m in range(5):
            ent[(m, m)] = eval_bivar(K, adj[col * 25 + 5 * m + m], Y, x0, E, NY)
        vals = {m: ent[(m, m)].val() for m in range(5)}
        mbest = min(range(5), key=lambda m: vals[m])
        if ent[(mbest, mbest)].is_zero():
            log(f'   adj column {col}: zero to precision on f_m^4, trying next')
            continue
        row = [eval_bivar(K, adj[col * 25 + 5 * mbest + i], Y, x0, E, NY) for i in range(5)]
        vrow = min(r.val() for r in row)
        hrow = row[0].scalar(Q(h[0]))
        for i in range(1, 5):
            hrow = hrow + row[i].scalar(Q(h[i]))
        out['adj_col'] = col
        out['adj_content_removed'] = adj[('content', col)]
        out['adj_m'] = mbest + 1
        out['adj_val'] = vrow
        if hrow.val() != vrow:
            out['h_f_unit'] = False
            log('   h(f) vanishes at the limit: not a unit')
            raise SystemExit('h(f(0)) = 0 on a sheet (unexpected): fail fast')
        out['h_f_unit'] = True
        f = [ser_div(r, hrow) for r in row]
        break
    assert f is not None, 'all adjugate columns vanish to precision'
    Nf = min(x.N for x in f)
    w = wseries(K, x0, E, Nf)
    # --- g from f: A(w,f)[k][j] = sum_i f_i C_k[i][j](w)
    Ck = []
    for k in range(8):
        rowk = []
        for j in range(5):
            acc = RR.zero()
            for i in range(5):
                cw = Cr[k][i][j]
                coef = S.const(K, [Q(cw[0].numerator, cw[0].denominator)] + [Q(0)] * (K.d - 1)) + \
                    w.scalar(Q(cw[1].numerator, cw[1].denominator))
                acc = acc + f[i] * coef
            rowk.append(acc.trunc(Nf))
        Ck.append(rowk)
    best = None
    for rows in itertools.combinations(range(8), 4):
        sub = [Ck[r] for r in rows]
        mins = []
        for j in range(5):
            mm = [row[:j] + row[j + 1:] for row in sub]
            dj = det4(mm)
            mins.append(dj if j % 2 == 0 else -dj)
        v = min(x.val() for x in mins)
        prec = min(x.N for x in mins)
        if v < prec and (best is None or v < best[0]):
            best = (v, rows, mins)
    assert best is not None, 'all minor vectors vanish to precision'
    v, rows, mins = best
    hg = mins[0].scalar(Q(h[0]))
    for i in range(1, 5):
        hg = hg + mins[i].scalar(Q(h[i]))
    assert hg.val() == v, 'h(g(0)) = 0 on a sheet (unexpected)'
    g = [ser_div(x, hg) for x in mins]
    out['g_rows'] = rows
    out['g_minor_val'] = v
    Ng = min(x.N for x in g)
    Nfg = min(Nf, Ng)
    out['N_f'] = Nf
    out['N_g'] = Ng
    # --- checks: eight forms, the hyperplane identity
    worst = INF
    for k in range(8):
        acc = RR.zero()
        for j in range(5):
            acc = acc + Ck[k][j] * g[j]
        worst = min(worst, acc.val() if acc.val() < acc.N else INF)
        assert acc.is_zero(), f'form {k} does not vanish to precision {acc.N}'
    ygg = g[0].scalar(Q(yg[0]))
    hgg = g[0].scalar(Q(h[0]))
    for i in range(1, 5):
        ygg = ygg + g[i].scalar(Q(yg[i]))
        hgg = hgg + g[i].scalar(Q(h[i]))
    chk = ygg - Y.trunc(Ng) * hgg
    assert chk.is_zero(), 'yg(g) - Y h(g) does not vanish'
    out['checks'] = f'8 forms and hyperplane vanish mod tau^{Nfg} (forms) / tau^{chk.N}'
    out['f0'] = [str(x) for x in [f[i].coeff(0) for i in range(5)]]
    out['g0'] = [str(x) for x in [g[i].coeff(0) for i in range(5)]]
    # --- optional perturbation (control only): f -> f + tau^k vf, g -> g + tau^k vg after the checks
    import os
    pk = os.environ.get('PERTURB')
    if pk:
        k = int(pk)
        bump = S(K, [QP([0] * k + [1])] + [QP(0)] * (K.d - 1))
        vf, vg = (1, -2, 3, 5, -7), (2, 1, -1, 3, 1)
        f = [x + bump.scalar(Q(vf[i])) for i, x in enumerate(f)]
        g = [x + bump.scalar(Q(vg[i])) for i, x in enumerate(g)]
        out['PERTURBED'] = k
    # --- cuts
    one = RR.one()
    wN = w.trunc(Nfg)
    Sg = moments(g, one - wN, RR)   # S(g, 1-w)
    Sf = moments(f, wN, RR)         # S(f, w)
    qc = Q_cut(f, Sg, RR)
    out['Q'] = ordinfo(qc)
    for name, Sm in (('IL', Sg), ('IR', Sf)):
        # normalize the moment vector by its least valuation (I is homogeneous of degree 69)
        F, Bq, D, Eg, J4 = I_parts(Sm, RR)
        num_det, num_lb, num_exact = det_valuation(sylvester(F, Bq, 7, 12, RR))
        den_det, den_lb, den_exact = det_valuation(sylvester(D, Eg, 3, 3, RR))
        num = ordinfo(num_det) if num_exact else (num_lb, False)
        den1 = ordinfo(den_det) if den_exact else (den_lb, False)
        j4 = ordinfo(J4)
        if den1[1] and j4[1]:
            val = num[0] - 3 * den1[0] - 15 * j4[0]
            exact = num[1]
            if not exact:
                val = max(val, 0)
        else:
            val, exact = 0, False
        out[name] = (val, exact)
        out[name + '_parts'] = {'Res(F,B)': num, 'Res(D,E)': den1, 'J4': j4,
                                'minval_S': min(Sm[i].val() for i in range(1, 8))}
    return out


def det4(m):
    n = len(m)
    if n == 1:
        return m[0][0]
    acc = None
    for c in range(n):
        sub = [row[:c] + row[c + 1:] for row in m[1:]]
        term = m[0][c] * det4(sub)
        if acc is None:
            acc = term if c % 2 == 0 else -term
        else:
            acc = acc + term if c % 2 == 0 else acc - term
    return acc


if __name__ == '__main__':
    res = pickle.load(open(sys.argv[1], 'rb'))
    x0 = int(sys.argv[2])
    Ntail = int(sys.argv[3])
    only = [int(x) for x in sys.argv[4].split(',')] if len(sys.argv) > 4 and sys.argv[4] != 'all' else None
    outfn = sys.argv[5] if len(sys.argv) > 5 else None
    D = [QP(c) for c in res['det']]
    R, info = PU.residual(D)
    log = PU.log
    brs, tot = PU.puiseux_at(R, x0, Ntail, f'w={x0}')
    assert tot == 40
    Cr = central_forms_rational()
    res['adj_div'] = divide_content(res['adj'], range(len(res['adjcols'])), x0)
    log('adjugate content removed (w-units):', [res['adj_div'][('content', c)] for c in range(len(res['adjcols']))])
    results = []
    t0 = time.time()
    for bi, br in enumerate(brs):
        if only is not None and bi not in only:
            continue
        log(f'branch {bi}: path {br["hist"]} E={br["E"]} d={br["K"].d}')
        o = analyse_branch(br, res, Cr, x0, Ntail, log)
        o['branch'] = bi
        log('   ' + json.dumps({k: v for k, v in o.items() if k not in ('path',)}, default=str))
        log(f'   time {time.time() - t0:.1f}s')
        results.append(o)
    if outfn:
        json.dump(results, open(outfn, 'w'), default=str, indent=1)
