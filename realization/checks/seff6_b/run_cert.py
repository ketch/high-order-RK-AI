# Checker B driver: certificates for the four cases, comparison with the author's boxes, own fixed coordinates,
# negative controls.  Usage: python run_cert.py CASE   (CASE in m66_2, m66_8, l77_11, l89_3)
import json
import random
import sys
import time
from fractions import Fraction as Fr
import numpy as np
from flint import arb, arb_mat, fmpq, ctx
from trees_b import compose, cuts, rk_character, gamma, parse_tree, parse_bracket_tree, LEAF, order
from eff_b import System, tree_list, h_extend
from cert_b import (Problem, solve_g_orderwise, h_defect, read_method, inv_gamma_factory, fmt, ONE, ZERO, mid)

AUTH = '../../effective_order/seff6/'
CASES = {'m66_2': (6, 6, False), 'm66_8': (6, 6, False), 'l77_11': (7, 7, True), 'l89_3': (9, 8, True)}
R = '1e-50'     # my radius (the author's is 1e-60)

case = sys.argv[1]
s, p, cat = CASES[case]
out = {'case': case}
logf = open('logs/cert_%s.log' % case, 'w')


def log(*a):
    msg = ' '.join(str(x) for x in a)
    print(msg)
    logf.write(msg + '\n')
    logf.flush()


auth = json.load(open(AUTH + 'data/%s.json' % case))
assert (auth['s'], auth['p'], auth['cat']) == (s, p, cat)
startfile = AUTH + auth['method']          # the stored numerical method (../methods/...)
log('case', case, 's p cat', s, p, cat, 'start', auth['method'])
Ast, bst = read_method(startfile)


def tableau(Ad, bd):
    A = [[ZERO] * s for _ in range(s)]
    for (i, j), v in Ad.items():
        A[i - 1][j - 1] = arb(v)
    return A, [arb(bd[i + 1]) for i in range(s)]


A0, b0 = tableau(Ast, bst)


def group_inverse(g, trees):
    """h = g^(-1): (g*h)(t) = 0 for nonempty t."""
    h = {}
    for t in sorted(trees, key=order):
        acc = g[t]
        for (T, F) in cuts(t):
            if T == t:
                continue
            term = h[T]
            for f in F:
                term = term * g[f]
            acc = acc + term
        h[t] = -acc
    return h


def start_vector(S):
    g, res = solve_g_orderwise(S, A0, b0, S.form)
    hd = h_defect(g, p, cat)
    log('  [%s] start: order-by-order LS for g: max residual per order %s; H-defect of g (midpoints) %s'
        % (S.form, [fmt(x, 2) for x in res], fmt(hd, 2)))
    x = [A0[i - 1][j - 1] for (i, j) in S.A] + list(b0) + [g[t] for t in S.FREE]
    return x


def author_full_vector(S):
    """Author's zero as a list (my ordering, form d) of arb balls mid +- radius, with fixed values exact."""
    assert [tuple(v) for v in auth['AIDX']] == S.A
    dfree = [parse_tree(u) for u in auth['DFREE']]
    assert sorted(dfree) == sorted(S.FREE) and len(dfree) == len(S.FREE)
    n = S.n_unk
    xa = [None] * n
    rA = arb(auth['radius'])
    # author's ordering: a (AIDX), b, d (DFREE)
    na = len(S.A)
    pos = {}
    for k in range(na + s):
        pos[k] = k
    for k, t in enumerate(dfree):
        pos[na + s + k] = na + s + S.FREE.index(t)
    for k, idx in enumerate(auth['free']):
        xa[pos[idx]] = ('box', arb(auth['mid'][k]))
    fixed = {}
    for idx, (ij, q) in auth['fixed'].items():
        idx = int(idx)
        assert tuple(ij) == S.A[idx]
        fixed[pos[idx]] = Fr(q)
        xa[pos[idx]] = ('fixed', Fr(q))
    assert all(v is not None for v in xa)
    return xa, fixed, rA


def compare_to_author(S, prob, K, xa, rA, label):
    """Is my enclosure K (free coords) inside the author's box, coordinatewise?  For form beta, the
    a, b coordinates are compared directly and d = beta^(-1) is computed in ball arithmetic."""
    full = prob.full(K)
    na = len(S.A)
    worst = arb(0)
    ok = True
    ncomp = 0
    for i in range(S.n_unk):
        kind, val = xa[i]
        if S.form == 'beta' and i >= na + s:
            continue
        if kind == 'fixed':
            assert prob.fixed.get(i) == val
            continue
        dlt = full[i] - val
        ok = ok and bool(abs(dlt) < rA)
        worst = max(worst, abs(dlt).upper())
        ncomp += 1
    if S.form == 'beta':
        Ab, bb, fv = S.unpack(full, ZERO)
        beta = h_extend(fv, p, cat, ZERO)
        trees = [t for n in range(1, p) for t in tree_list(n, cat)]
        d = group_inverse(beta, trees)
        for k, t in enumerate(S.FREE):
            kind, val = xa[na + s + k]
            dlt = d[t] - val
            ok = ok and bool(abs(dlt) < rA)
            worst = max(worst, abs(dlt).upper())
            ncomp += 1
        # d must also be in H (consistency of the two forms): d([v]) + d(v o .) = 0
        log('    d = beta^(-1) in balls: H-defect of d <= %s' % fmt(h_defect(d, p, cat), 2))
    log('  %s: my enclosure inside the author\'s box in all %d compared coordinates: %s; max |mine - author mid| <= %s'
        % (label, ncomp, ok, fmt(worst, 2)))
    return ok


def run(S, fixed, x_start_full, r, label, newton_digits=None):
    prob = Problem(S, fixed)
    xf = [x_start_full[i] for i in prob.freeidx]
    t0 = time.time()
    try:
        x0, nr = prob.newton(xf, log=lambda m: None)
    except RuntimeError as err:
        # homotopy in the fixed values: from the start values to the target values in 20 steps
        log('  %s: direct Newton failed (%s); homotopy in the fixed values, 20 steps' % (label, err))
        st = {i: Fr(x_start_full[i].mid().str(60, radius=False)) for i in fixed}
        for k in range(1, 21):
            fk = {i: st[i] + Fr(k, 20) * (fixed[i] - st[i]) for i in fixed}
            pk = Problem(S, fk)
            xf, nr = pk.newton(xf, iters=60, log=lambda m: None)
        x0 = xf
    inside, K, maxK, normM, maxF = prob.krawczyk(x0, arb(r))
    log('  %s: n = %d, Newton |F| %s; Krawczyk r = %s: PASS = %s; max|K - x0| <= %s; ||I - Y F\'(X)||_inf <= %s;'
        ' max|F(x0)| <= %s (%.1f s)' % (label, len(x0), fmt(nr, 2), r, inside, fmt(maxK, 2), fmt(normM, 2),
                                         fmt(maxF, 2), time.time() - t0))
    return prob, x0, inside, K


results = {}

# ---------- (1) the author's square system (form d), the author's fixed coordinates and values
Sd = System(s, p, cat, 'd')
log('system: %d unknowns, %d equations' % (Sd.n_unk, Sd.n_eq))
xa, fixedA, rA = author_full_vector(Sd)
log('author fixed:', {Sd.names[i]: str(q) for i, q in fixedA.items()})
xs_d = start_vector(Sd)
prob, x0d, ok1, Kd = run(Sd, fixedA, xs_d, R, '(1) form d, author fixed')
results['form_d_author_fixed'] = ok1
results['form_d_inside_author_box'] = compare_to_author(Sd, prob, Kd, xa, rA, '(1) form d')
dist = max(abs(prob.full(x0d)[i] - xs_d[i]).upper() for i in range(Sd.n_unk))
log('  distance of the zero from the stored numerical method (incl. fixed coords): %s' % fmt(dist, 2))
probd, Kd_save = prob, Kd

# ---------- (1b) form beta (my formulation), author's fixed values
Sb = System(s, p, cat, 'beta')
xs_b = start_vector(Sb)
prob, x0b, ok1b, Kb = run(Sb, fixedA, xs_b, R, '(1b) form beta, author fixed')
results['form_beta_author_fixed'] = ok1b
results['form_beta_inside_author_box'] = compare_to_author(Sb, prob, Kb, xa, rA, '(1b) form beta')

# ---------- (2) own fixed coordinates (form beta and form d), values = start values rounded to 3 decimals
def choose_fixed(S, xs, nfix, exclude, seed=7, ntry=600):
    prob_all = Problem.__new__(Problem)
    from cert_b import AD
    xx = [AD(v, {k: ONE}) for k, v in enumerate(xs)]
    Ev = S.residual(xx, AD(ZERO), AD(ONE), inv_gamma_factory())
    J = np.zeros((S.n_eq, S.n_unk))
    for i, E in enumerate(Ev):
        for j, v in E.g.items():
            J[i, j] = float(v.mid())
    nab = len(S.A) + s
    bidx = list(range(len(S.A), nab))
    rng = random.Random(seed)
    best = None
    for _ in range(ntry):
        while True:
            comb = sorted(rng.sample(range(nab), nfix))
            if any(c in bidx for c in comb) and not any(c in exclude for c in comb):
                break
        keep = [j for j in range(S.n_unk) if j not in comb]
        sv = np.linalg.svd(J[:, keep], compute_uv=False)
        if best is None or sv[-1] > best[0]:
            best = (sv[-1], comb, sv[0] / sv[-1])
    return best


nfix = Sd.n_unk - Sd.n_eq
for form, S, xs in (('beta', Sb, xs_b), ('d', Sd, xs_d)):
    smin, comb, cond = choose_fixed(S, xs, nfix, set(fixedA))
    fixedB = {i: Fr(round(Fr(str(xs[i].mid().str(40, radius=False))), 3)) for i in comb}
    log('(2) form %s, own fixed coordinates %s (best of 600 random sets with a weight b_i, none of the author\'s;'
        ' smallest singular value %.3g, condition %.3g)' % (form, {S.names[i]: str(q) for i, q in fixedB.items()},
                                                            smin, cond))
    prob2, x02, ok2, K2 = run(S, fixedB, xs, R, '(2) form %s, own fixed' % form)
    results['own_fixed_' + form] = ok2
    full2 = prob2.full(x02)
    dist = max(abs(full2[i] - xs[i]).upper() for i in range(len(S.A) + s))
    log('  distance (a, b) of this zero from the stored numerical method: %s' % fmt(dist, 2))
    if form == 'beta':
        out['own_fixed_beta'] = {'fixed': {S.names[i]: str(q) for i, q in fixedB.items()},
                                 'x0': [v.mid().str(120, radius=False) for v in x02], 'r': R,
                                 'names': [S.names[i] for i in prob2.freeidx]}

# ---------- (3) negative controls (all at the certified x0 of (1), radius R unless stated)
if case == 'm66_2' or '--controls' in sys.argv:
    log('(3) negative controls (expected: FAIL)')
    i0 = sorted(fixedA)[0]
    f2 = dict(fixedA)
    f2[i0] = fixedA[i0] + Fr(1, 10 ** 40)
    pr = Problem(Sd, f2)
    ins = pr.krawczyk(x0d, arb(R))[0]
    log('  fixed value %s + 1e-40: PASS = %s' % (Sd.names[i0], ins))
    results['ctl_fixed_perturbed'] = ins
    t6 = [t for t in Sd.EQ if order(t) == p][0]
    pr = Problem(Sd, fixedA, inv_gamma_factory(t6, arb(10) ** -40))
    ins = pr.krawczyk(x0d, arb(R))[0]
    log('  equation E(t) with 1/gamma(t) + 1e-40 for one order-%d tree: PASS = %s' % (p, ins))
    results['ctl_equation_perturbed'] = ins
    x0s = list(x0d)
    x0s[0] = x0s[0] + arb(10) ** -45
    ins = probd.krawczyk(x0s, arb(R))[0]
    log('  box center shifted by 1e-45 in a21 (box misses the zero): PASS = %s' % ins)
    results['ctl_shifted_box'] = ins
    ins = probd.krawczyk(x0d, arb('1e-2'))[0]
    log('  radius 1e-2 (too large for contraction): PASS = %s' % ins)
    results['ctl_large_radius'] = ins
    prw = Problem(Sb, fixedA)    # the other product order evaluated at the form-d zero
    ins = prw.krawczyk(x0d, arb(R))[0]
    log('  product order swapped (alpha*d - d*e) at the form-d zero: PASS = %s' % ins)
    results['ctl_swapped_product'] = ins
    ins = probd.krawczyk(x0d, arb('1e-80'))[0]
    log('  positive control, smaller radius 1e-80: PASS = %s' % ins)
    results['ctl_small_radius_positive'] = ins

out['results'] = results
out['form_d_author_fixed'] = {'x0': [v.mid().str(150, radius=False) for v in x0d], 'r': R,
                              'names': [Sd.names[i] for i in probd.freeidx],
                              'fixed': {Sd.names[i]: str(q) for i, q in fixedA.items()},
                              'K_mid': [k.mid().str(150, radius=False) for k in Kd_save],
                              'K_rad': [k.rad().str(3, radius=False) for k in Kd_save]}
json.dump(out, open('data/box_%s.json' % case, 'w'), indent=1)
log('RESULTS', results)
