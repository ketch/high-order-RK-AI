"""Checker b: (1) defects delta_alpha (|v| <= p-1) and delta_beta (|v| <= p-2) at the method files (Theorem 3);
(2) local dimension of the solution set at a method = number of parameters minus the rank of the Jacobian of
all effective-order residuals E(t), |t| <= p (beta eliminated; caterpillars only for 'cat' files), in two
parametrizations: full (A strictly lower, b) and D(1) (A strictly lower with c_s = 1, b from
b^T(A + C - I) = 0, sum b = 1).  Jacobian by central differences, 90 digits, step 1e-35.
Usage: python3 dims_b.py [--nod1] files..."""
import os
import sys
import mpmath as mp
import eob

mp.mp.dps = 90
H = mp.mpf(10) ** -35


def bracket(v):
    return (v,)


def graft(v):
    return eob.canon(v + ((),))


def delta(chi, v):
    return chi[bracket(v)] + chi[graft(v)] - chi[()] * chi[v]


def residual_vec(A, b, p, cat):
    alpha = eob.rk_char(A, b, p)
    beta, res = eob.eff_residuals(alpha, p, cat)
    out = []
    for n in range(1, p + 1):
        out += [v for (t, v) in res[n]]
    return out


def full_params(A, b):
    s = len(b)
    x = [A[i][j] for i in range(s) for j in range(i)] + list(b)
    return x


def full_unpack(x, s):
    A = [[mp.mpf(0)] * s for _ in range(s)]
    k = 0
    for i in range(s):
        for j in range(i):
            A[i][j] = x[k]
            k += 1
    return A, list(x[k:k + s])


def d1_params(A, b):
    s = len(b)
    return [A[i][j] for i in range(s) for j in range(i) if not (i == s - 1 and j == 0)]


def d1_unpack(x, s):
    A = [[mp.mpf(0)] * s for _ in range(s)]
    k = 0
    for i in range(s):
        for j in range(i):
            if i == s - 1 and j == 0:
                continue
            A[i][j] = x[k]
            k += 1
    A[s - 1][0] = 1 - mp.fsum(A[s - 1][1:])
    c = [mp.fsum(r) for r in A]
    b = [mp.mpf(0)] * s
    b[s - 1] = mp.mpf(1)
    for j in range(s - 2, -1, -1):
        b[j] = mp.fsum(b[i] * A[i][j] for i in range(j + 1, s)) / (1 - c[j])
    sb = mp.fsum(b)
    return A, [x / sb for x in b]


def jac_rank(x0, unpack, s, p, cat):
    cols = []
    for k in range(len(x0)):
        xp = list(x0); xp[k] += H
        xm = list(x0); xm[k] -= H
        rp = residual_vec(*unpack(xp, s), p, cat)
        rm = residual_vec(*unpack(xm, s), p, cat)
        cols.append([(a - c) / (2 * H) for a, c in zip(rp, rm)])
    J = mp.matrix(len(cols[0]), len(cols))
    for k, col in enumerate(cols):
        for r, v in enumerate(col):
            J[r, k] = v
    sv = mp.svd_r(J, compute_uv=False)
    sv = sorted([abs(sv[i]) for i in range(len(sv))], reverse=True)
    # rank: largest gap
    ratios = [(sv[i] / sv[i + 1] if sv[i + 1] != 0 else mp.inf, i + 1) for i in range(len(sv) - 1)]
    gap, r = max(ratios)
    return r, sv, gap


args = sys.argv[1:]
do_d1 = True
if args and args[0] == '--nod1':
    do_d1 = False
    args = args[1:]
for path in args:
    name = os.path.basename(path)
    import re
    m = re.match(r's(\d+)_p(\d+)_', name)
    s, p = int(m.group(1)), int(m.group(2))
    cat = 'cat' in name
    A, b, _ = eob.read_method(path, 90)
    alpha = eob.rk_char(A, b, p)
    beta, res = eob.eff_residuals(alpha, p, cat)
    keep = (lambda t: eob.is_caterpillar(t)) if cat else (lambda t: True)
    da = max(abs(delta(alpha, v)) for v in eob.all_trees(p - 1) if keep(v))
    db = max(abs(delta(beta, v)) for v in eob.all_trees(p - 2) if keep(v))
    line = "%-36s max|delta_alpha|(|v|<=p-1) %s  max|delta_beta|(|v|<=p-2) %s" % (name, mp.nstr(da, 3), mp.nstr(db, 3))
    x0 = full_params(A, b)
    r, sv, gap = jac_rank(x0, full_unpack, s, p, cat)
    line += " | full: %d params, rank %d, dim %d (gap %s; sv %s .. %s)" % (len(x0), r, len(x0) - r, mp.nstr(gap, 3),
                                                                        mp.nstr(sv[r - 1], 3), mp.nstr(sv[r] if r < len(sv) else 0, 3))
    if do_d1 and da < mp.mpf(10) ** -40:
        x1 = d1_params(A, b)
        A1, b1 = d1_unpack(x1, s)
        err = max(abs(A1[i][j] - A[i][j]) for i in range(s) for j in range(s))
        err = max(err, max(abs(b1[i] - b[i]) for i in range(s)))
        r1, sv1, gap1 = jac_rank(x1, d1_unpack, s, p, cat)
        line += " | D(1): %d params (reconstr. err %s), rank %d, dim %d (gap %s)" % (len(x1), mp.nstr(err, 3), r1, len(x1) - r1, mp.nstr(gap1, 3))
    print(line, flush=True)
