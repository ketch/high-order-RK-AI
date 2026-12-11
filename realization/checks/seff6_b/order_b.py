# Checker B, item (5): the stored method files against the boxes, and the effective order of the certified zeros.
# Usage: python order_b.py CASE   (after run_cert.py CASE has written data/box_CASE.json)
#
# (a) method file (seff6/methods/*_cert_*.txt, 110-digit midpoints) inside the author's box; its beta lines
#     agree with beta = d^(-1) computed in balls from my enclosure.
# (b) on my enclosure K of the zero (form d, author's fixed values): E(t) contains 0 for all trees |t| <= p
#     (consistency of Proposition 4), stability polynomial coefficients b A^(n-1) 1 = 1/n! (n <= p) contain the
#     exact values, classical order 4 fails (some order-4 condition excludes 0).
# (c) effective order p+1 fails at the zero [I]: with d(.) = 0, d is unique through order p-1 (L_k injective,
#     tests_b.py), and E on the order-(p+1) trees is affine in d on order p: E = rhs + J d_p. A square minor of
#     the augmented matrix [J | rhs] of size (#order-p trees + 1) with determinant excluding 0 proves that
#     J d_p = -rhs has no solution.
import json
import sys
import numpy as np
from fractions import Fraction as Fr
from flint import arb, arb_mat, fmpq, ctx
from trees_b import (AD, compose, cuts, rk_character, gamma, parse_tree, parse_bracket_tree, LEAF, order, graft,
                     add_root_leaf)
from eff_b import System, tree_list, h_extend
from cert_b import ONE, ZERO, fmt, read_method

ctx.prec = 1200
AUTH = '../../effective_order/seff6/'
CASES = {'m66_2': (6, 6, False, 's6_p6_eff_cert_2.txt'), 'm66_8': (6, 6, False, 's6_p6_eff_cert_8.txt'),
         'l77_11': (7, 7, True, 's7_p7_eff_cat_cert_11.txt'), 'l89_3': (9, 8, True, 's9_p8_eff_cat_cert_3.txt')}
case = sys.argv[1]
s, p, cat, mfile = CASES[case]
logf = open('logs/order_%s.log' % case, 'w')


def log(*a):
    msg = ' '.join(str(x) for x in a)
    print(msg)
    logf.write(msg + '\n')
    logf.flush()


box = json.load(open('data/box_%s.json' % case))['form_d_author_fixed']
S = System(s, p, cat, 'd')
names = S.names
K = {}
for nm, m, r in zip(box['names'], box['K_mid'], box['K_rad']):
    K[nm] = arb(m) + arb(0, arb(r) * 2)   # enlarge the radius (printed with 3 digits) to be safe
for nm, q in box['fixed'].items():
    q = Fr(q)
    K[nm] = arb(fmpq(q.numerator, q.denominator))
x = [K[nm] for nm in names]
A, b, fv = S.unpack(x, ZERO)
log('case', case, '(s, p, cat) =', (s, p, cat), '; enclosure radius max', max(box['K_rad'], key=float))

# ---------- (a) method file vs the author's box
auth = json.load(open(AUTH + 'data/%s.json' % case))
Am, bm = read_method(AUTH + 'methods/' + mfile)
rA = arb(auth['radius'])
worst = arb(0)
ok = True
for (i, j) in S.A:
    dlt = arb(Am[(i, j)]) - A[i - 1][j - 1]
    ok = ok and bool(abs(dlt) < rA)
    worst = max(worst, abs(dlt).upper())
for i in range(s):
    dlt = arb(bm[i + 1]) - b[i]
    ok = ok and bool(abs(dlt) < rA)
    worst = max(worst, abs(dlt).upper())
log('(a) method file %s: all a, b within the author\'s radius 1e-60 of the certified zero: %s; max deviation <= %s'
    % (mfile, ok, fmt(worst, 2)))
# beta lines
d = h_extend(fv, p, cat, ZERO)
trees_lt_p = [t for n in range(1, p) for t in tree_list(n, cat)]
beta = {}
for t in sorted(trees_lt_p, key=order):
    acc = d[t]
    for (T, F) in cuts(t):
        if T == t:
            continue
        term = beta[T]
        for f in F:
            term = term * d[f]
        acc = acc + term
    beta[t] = -acc
nb = 0
worstb = arb(0)
for line in open(AUTH + 'methods/' + mfile):
    w = line.split()
    if w and w[0] == 'beta':
        t = parse_bracket_tree(w[1])
        if order(t) >= p:
            continue
        dlt = arb(w[2]) - beta[t]
        worstb = max(worstb, abs(dlt).upper())
        nb += 1
log('    beta lines (orders < p): %d values; max |file - (d^(-1) from my enclosure)| <= %s' % (nb, fmt(worstb, 2)))

# ---------- (b) consistency on the box
trees = [t for n in range(1, p + 2) for t in tree_list(n, cat)]
alpha = rk_character(A, b, trees, ZERO, ONE)
e = {t: ONE / gamma(t) for t in trees}
dd = dict(d)
for t in tree_list(p, cat) + tree_list(p + 1, cat):
    dd[t] = ZERO
maxE = arb(0)
allzero = True
for t in [t for n in range(1, p + 1) for t in tree_list(n, cat)]:
    E = compose(dd, alpha, t) - compose(e, dd, t)
    allzero = allzero and E.contains(0)
    maxE = max(maxE, abs(E).upper())
log('(b) E(t) contains 0 for all %d trees of order <= %d: %s (max |E| <= %s)'
    % (len([t for n in range(1, p + 1) for t in tree_list(n, cat)]), p, allzero, fmt(maxE, 2)))
# stability polynomial
v = [ONE] * s
okst = True
coefs = []
fact = 1
for n in range(1, s + 1):
    fact *= n
    cn = sum((b[i] * v[i] for i in range(s)), ZERO)
    coefs.append(cn)
    if n <= p:
        okst = okst and (cn - ONE / fact).contains(0)
    v = [sum((A[i][j] * v[j] for j in range(i)), ZERO) for i in range(s)]
log('    stability polynomial: b A^(n-1) 1 contains 1/n! for n <= p: %s; coefficients n > p: %s'
    % (okst, [c.str(6) for c in coefs[p:]]))
o4 = [(t, alpha[t] - e[t]) for t in tree_list(4, cat)]
log('    classical order-4 conditions alpha(t) - 1/gamma(t): %s; some excludes 0: %s'
    % ([c.str(4, radius=False) for (_, c) in o4], any(not c.contains(0) for (_, c) in o4)))
o3 = all((alpha[t] - e[t]).contains(0) for n in (1, 2, 3) for t in tree_list(n, cat))
log('    classical order-3 conditions contain 0: %s' % o3)

# ---------- (c) effective order p+1 fails
cols = tree_list(p, cat)
rows = tree_list(p + 1, cat)
ad = {t: AD(v) for t, v in dd.items()}
for k, t in enumerate(cols):
    ad[t] = AD(ZERO, {k: ONE})
alA = {t: AD(v) for t, v in alpha.items()}
eA = {t: AD(v) for t, v in e.items()}
Jm = [[ZERO] * len(cols) for _ in rows]
rhs = []
for i, t in enumerate(rows):
    E = compose(ad, alA, t) - compose(eA, ad, t)
    rhs.append(E.v)
    for j, g in E.g.items():
        Jm[i][j] = g
# exact cross-check of the coefficients: J = L_p (up to the factor alpha(.) = 1): [t = [C]] - #leaves
ncol = len(cols) + 1
Af = np.array([[float(Jm[i][j].mid()) for j in range(len(cols))] + [float(rhs[i].mid())] for i in range(len(rows))])
# choose rows: greedy pivoted QR on the (column-scaled) augmented matrix
sc = np.maximum(np.abs(Af).max(axis=0), 1e-300)
import scipy.linalg
_, _, piv = scipy.linalg.qr((Af / sc).T, pivoting=True)
sel = sorted(piv[:ncol])
Msub = arb_mat([[Jm[i][j] for j in range(len(cols))] + [rhs[i]] for i in sel])
det = Msub.det()
log('(c) order %d: %d equations, %d unknowns d_%d; augmented minor (%d x %d) determinant %s; excludes 0: %s'
    % (p + 1, len(rows), len(cols), p, ncol, ncol, det.str(5), not det.contains(0)))
Jsub = arb_mat([[Jm[i][j] for j in range(len(cols))] for i in sel[:-1]])
# numerical least-squares residual, for information
Jf = Af[:, :-1]
sol, res, rk, sv = np.linalg.lstsq(Jf, -Af[:, -1], rcond=None)
log('    [N] least-squares residual of J d_%d = -rhs: max |.| = %.3e (rank of J: %d of %d); max |rhs| = %.3e'
    % (p, np.abs(Jf @ sol + Af[:, -1]).max(), rk, len(cols), np.abs(Af[:, -1]).max()))
