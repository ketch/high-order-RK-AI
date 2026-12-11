"""Check A of realization/rkn/order8/NOTES.md: tests of Lemmas 1-3, the cuts, Lemma 5, Lemma 6' (bhat = 0), Lemma 7
(forced dimensions) and the structure equations (FF, TF, ROWS, ROWSE, rank cases C4/R4) on known methods, exactly
(Fractions) or at 60 digits (stored numerical methods), with negative controls.  Own code (rknspaces.py, enum_dims.py).

Usage: python3 tests_methods.py   (writes to stdout; log in tests_methods.log)"""
import sys
from fractions import Fraction as Fr
import mpmath as mp
import rknspaces as R
import enum_dims

ROOT = '../../rkn/'
METHODS = [
    # path, order p, minimal number of stages known for the linear conditions at this p?
    ('methods_known/nystrom_o4_s3.txt', 4, True),
    ('methods_known/nystrom_o5_s4.txt', 5, True),
    ('methods/s4_p5_fulllm_11_38.txt', 5, True),           # 60 digits
    ('methods/s5_p6_exact_q12.txt', 6, True),
    ('methods/s5_p6_exact_q13.txt', 6, True),
    ('methods/s5_p6_exact_q14.txt', 6, True),
    ('methods/s5_p6_exact_q15.txt', 6, True),
    ('methods_known/hairer_wanner1976_o6_s5.txt', 6, True),
    ('methods/s5_p6_fulllm_23_0.txt', 6, True),            # 60 digits
    ('methods_known/dep1987a_rkn64_6fm_o6_s6.txt', 6, False),
    ('methods_known/hairer1977_o7_s7_table6.txt', 7, None),  # 20 digits; minimal iff no (7,6) method
    ('methods/s7_p7_fulllm_81_5171.txt', 7, None),         # 60 digits
    ('methods_known/hairer1977_o8_s8_table7.txt', 8, None),  # minimal iff no (8,7) method: conditional
    ('methods_known/dep1987b_rkn86_9fm_o8_s8_corrected.txt', 8, None),
    ('methods/s8_p8_fulllm_23_72.txt', 8, None),           # 60 digits
]


def dims(m, L):
    rep = []
    d = [R.rank(R.F(m, l), m.exact, rep) for l in range(L + 1)]
    dh = [R.rank(R.Fhat(m, k), m.exact, rep) for k in range(L + 1)]
    dE = [R.rank(R.E(m, l), m.exact, rep) for l in range(L + 1)]
    dEh = [R.rank(R.Ehat(m, k), m.exact, rep) for k in range(L + 1)]
    gap = None
    if not m.exact:
        ratios = [kept / dropped for kept, dropped in rep if kept is not None and dropped is not None and dropped > 0]
        kmin = min((kept for kept, _ in rep if kept is not None), default=None)
        dmax = max((dr for _, dr in rep if dr is not None), default=None)
        gap = (kmin, dmax)
    return d, dh, dE, dEh, gap


def dot(r, v):
    return sum((a * b for a, b in zip(r, v)), 0)


def zero(x, m):
    return R.is_zero(x, m.exact)


def unitcol(m, i):
    return [m.one if k == i else m.zero for k in range(m.n)]


def report(path, p, minimal, out):
    m = R.Method(ROOT + path)
    n = m.n
    pr = lambda *a: print(*a, file=out)
    pr(f'=== {path}: n = {n}, p = {p}, {"exact" if m.exact else "60 digits"}')
    bad = R.order_defects(m, p)
    bad1 = R.order_defects(m, p + 1)
    pr(f'  linear order conditions: order {p}: {len(bad)} violated; order {p+1}: {len(bad1)} violated (must be > 0)')
    assert not bad and bad1
    start = zero(m.c[0], m)
    end = zero(m.c[-1] - 1, m) and zero(m.b[-1], m)
    bh = m.bhat()
    bhat0 = all(zero(x, m) for x in bh)
    A1 = m.Acol([m.one] * n)
    row2 = all(zero(A1[i] - m.c[i] ** 2 / 2, m) for i in range(n))
    pr(f'  START (c_1 = 0): {start}; END (c_n = 1, b_n = 0): {end}; bhat = 0: {bhat0}; A1 = c^2/2: {row2}; '
       f'd_n != 0: {not zero(m.d[-1], m)}')
    L = p + 1
    d, dh, dE, dEh, gap = dims(m, L)
    pr(f'  d_0..d_{L}    = {d}')
    pr(f'  dh_0..dh_{L}   = {dh}')
    pr(f'  dimE_0..      = {dE}')
    pr(f'  dimEhat_0..   = {dEh}')
    if gap:
        pr(f'  (numerical ranks: smallest kept normalized singular value {mp.nstr(gap[0], 3)}, largest dropped {mp.nstr(gap[1], 3)})')
    ok = True
    # formal-kernel cross-check (exact methods)
    if m.exact:
        for l in range(L + 1):
            Fl, Ffl = R.F(m, l), R.Fformal(m, l)
            r1, r2, r3 = R.rank(Fl, True), R.rank(Ffl, True), R.rank(Fl + Ffl, True)
            if not (r1 == r2 == r3):
                pr(f'  F_{l} != formal kernel: ranks {r1} {r2} {r3}')
                ok = False
        for k in range(L + 1):
            Fl, Ffl = R.Fhat(m, k), R.Fhatformal(m, k)
            r1, r2, r3 = R.rank(Fl, True), R.rank(Ffl, True), R.rank(Fl + Ffl, True)
            if not (r1 == r2 == r3):
                pr(f'  Fhat_{k} != formal kernel: ranks {r1} {r2} {r3}')
                ok = False
        pr(f'  F_l = formal kernel of E_l and Fhat_k = formal kernel of Ehat_k for all l, k <= {L}: {ok}')
    # orthogonality (equivalent to the order conditions) for k + l <= p-1, and a failure at k + l = p
    orth = True
    for l in range(p):
        for k in range(p - l):
            for r in R.Fhat(m, k):
                for v in R.E(m, l):
                    if not zero(dot(r, v), m):
                        orth = False
            for r in R.Ehat(m, k):
                for v in R.F(m, l):
                    if not zero(dot(r, v), m):
                        orth = False
    fails_p = any(not zero(dot(r, v), m) for l in range(p + 1) for k in [p - l]
                  for r in R.Fhat(m, k) for v in R.E(m, l))
    pr(f'  Fhat_k _|_ E_l and Ehat_k _|_ F_l for k+l <= p-1: {orth}; Fhat_k _|_ E_l fails for some k+l = p: {fails_p}')
    # Lemma 1
    l1 = all(d[j + 2] > d[j] and dh[j + 2] > dh[j] for j in range(1, min(p - 1, L - 2) + 1))
    pr(f'  Lemma 1 (x_(j+2) > x_j, 1 <= j <= p-1, both): {l1}')
    # Lemma 2
    l2 = (d[0] == d[1] == 0 and dh[0] == 0 and (start or d[2] >= 1) and (end or dh[2] >= 1))
    pr(f'  Lemma 2: {l2}')
    # uniqueness / Lemma 3(a),(b)
    uE = all(dE[l] == l + 1 + d[l] for l in range(L + 1) if 2 * l <= p - 1 or (start and 2 * l <= p))
    uEh = all(dEh[k] == k + 1 + dh[k] for k in range(L + 1) if 2 * k <= p - 1 or (end and 2 * k <= p))
    pr(f'  uniqueness (dim E_l = l+1+d_l, dim Ehat_k = k+1+dh_k where claimed): {uE}, {uEh}')
    # where uniqueness is not claimed, does it fail? (informative)
    pr(f'     dim E_l - (l+1+d_l) = {[dE[l] - l - 1 - d[l] for l in range(L + 1)]}')
    pr(f'     dim Ehat_k - (k+1+dh_k) = {[dEh[k] - k - 1 - dh[k] for k in range(L + 1)]}')
    # Lemma 3(c), (d)
    if end:
        en = unitcol(m, n - 1)
        c1 = all(zero(dot(r, en), m) for k in range(p) for r in R.Fhat(m, k))
        c2 = [l for l in range(L + 1) if not R.in_span(en, R.E(m, l), m.exact)]
        pr(f'  Lemma 3(c): e_n _|_ Fhat_k (k <= p-1): {c1}; e_n not in E_l for l = {c2} (claimed for 2l <= p-2)')
        assert c1 and all(l in c2 for l in range(L + 1) if 2 * l <= p - 2)
    if start:
        e1 = unitcol(m, 0)
        d1 = all(zero(dot(e1, v), m) for l in range(L + 1) for v in R.F(m, l))
        d2 = [k for k in range(L + 1) if not R.in_span(e1, R.Ehat(m, k), m.exact)]
        pr(f'  Lemma 3(d): e_1^T _|_ F_l (all l): {d1}; e_1^T not in Ehat_k for k = {d2} (claimed for 2k <= p-2)')
        assert d1 and all(k in d2 for k in range(L + 1) if 2 * k <= p - 2)
    # cuts with improvements
    worst = 99
    for l in range(p):
        for k in range(p - l):
            en = 1 if (end and (2 * l <= p - 2 or (2 * l == p - 1 and start))) else 0
            e1 = 1 if (start and (2 * k <= p - 2 or (2 * k == p - 1 and end))) else 0
            worst = min(worst, n - (dE[l] + en + dh[k]), n - (d[l] + dEh[k] + e1))
    pr(f'  cuts (I), (II) with Lemma 3 improvements: min slack {worst} (must be >= 0)')
    assert worst >= 0
    # in the allowed set of enum_dims?
    if minimal is not False:
        al = enum_dims.allowed(p, n, start, end, p - 1)
        inset = (tuple(d[:p]), tuple(dh[:p])) in set(al)
        pr(f'  (d_0..d_{p-1}, dh_0..dh_{p-1}) in enum_dims.allowed({p}, {n}, {start}, {end}): {inset}'
           + ('' if minimal else f'  [n minimal only if no ({p},{n-1}) method exists]'))
        assert inset
    structure(m, d, dh, start, end, bhat0, p, pr)
    assert ok and orth and fails_p and l1 and l2 and uE and uEh
    return m


def structure(m, d, dh, start, end, bhat0, p, pr):
    n = m.n
    z = lambda x: zero(x, m)
    v, u, nu2 = m.nu(0), m.nu(1), m.nu(2)
    # columns, not START, F_3 = F_2: FF
    if not start and d[2] == 1 and d[3] == 1:
        ff = all(z((m.c[k] - m.c[0]) * v[k]) for k in range(n)) and all(z(u[k] - m.c[0] / 3 * v[k]) for k in range(n))
        pr(f'  FF hypotheses hold (not START, d_2 = d_3 = 1); FF holds: {ff}')
        assert ff
        if d[4] == 2:
            Av = m.Acol(v)
            a = all(z(x) for x in Av)
            b = R.in_span(nu2, [v, Av], m.exact)
            pr(f'     d_4 = 2: case C4a (A v = 0): {a}; nu_2 1 in span(v, A v): {b}  (one must hold)')
            assert a or b
            if not a:
                assert R.rank([v, Av], m.exact) == 2
    else:
        pr(f'  FF hypotheses: not START {not start}, d_2 = {d[2]}, d_3 = {d[3]}')
    # columns, START, F_4 = F_3: TF
    if start and d[2] == 0 and d[3] == 1 and d[4] == 1:
        c2nz = not z(m.c[1])
        tf = c2nz and all(z((m.c[k] - m.c[1]) * u[k]) for k in range(n)) and all(z(nu2[k] - m.c[1] / 2 * u[k]) for k in range(n))
        pr(f'  TF hypotheses hold (START, d_2 = 0, d_3 = d_4 = 1); c_2 != 0: {c2nz}; TF holds: {tf}')
        assert tf
        if d[5] == 2:
            Au = m.Acol(u)
            nu3 = m.nu(3)
            a = all(z(x) for x in Au)
            b = R.in_span(nu3, [u, Au], m.exact)
            pr(f'     d_5 = 2: case C5a (A nu_1 1 = 0): {a}; nu_3 1 in span(nu_1 1, A nu_1 1): {b}')
            assert a or b
    else:
        pr(f'  TF hypotheses: START {start}, d_2..d_4 = {d[2:5]}')
    r0, r1, r2 = m.rho(0), m.rho(1), m.rho(2)
    cn = m.c[-1]
    # the conclusions evaluated regardless of the hypotheses (do the tests have teeth?)
    ffc = all(z((m.c[k] - m.c[0]) * v[k]) for k in range(n)) and all(z(u[k] - m.c[0] / 3 * v[k]) for k in range(n))
    tfc = all(z((m.c[k] - m.c[1]) * u[k]) for k in range(n)) and all(z(nu2[k] - m.c[1] / 2 * u[k]) for k in range(n))
    rowsc = (not z(1 - cn)) and all(z((m.c[k] - cn) * r0[k]) for k in range(n)) and \
        all(z((1 - cn) ** 2 * r1[k] - 2 * m.pj(1, cn) * r0[k]) for k in range(n))
    i1 = next((k for k in range(n) if not z(r1[k])), None)
    rowsec = i1 is not None and all(z((m.c[k] - m.c[i1]) * r1[k]) for k in range(n)) and \
        R.rank([r1, r2], m.exact) == 1
    pr(f'  conclusions regardless of hypotheses: FF {ffc}, TF {tfc}, ROWS {rowsc}, ROWSE (rho_1 C = mu rho_1, '
       f'rho_2 || rho_1) {rowsec}')
    if bhat0 and not end and dh[2] == 1 and dh[3] == 1:
        rows = all(z((m.c[k] - cn) * r0[k]) for k in range(n)) and \
            all(z((1 - cn) ** 2 * r1[k] - 2 * m.pj(1, cn) * r0[k]) for k in range(n))
        supp = [k + 1 for k in range(n) if not z(r0[k])]
        pr(f'  ROWS hypotheses hold (bhat = 0, not END, dh_2 = dh_3 = 1); ROWS holds: {rows}; support of rho_0: {supp}'
           f' (nodes {[mp.nstr(m.c[k-1], 6) if not m.exact else str(m.c[k-1]) for k in supp]}), sum {sum((r0[k-1] for k in supp), 0)}')
        assert rows and n in supp and len(supp) >= 2
        if dh[4] == 2:
            wA = m.rowA(r0)
            a = all(z(x) for x in wA)
            b = R.in_span(r2, [r0, wA], m.exact)
            pr(f'     dh_4 = 2: case R4a (rho_0 A = 0): {a}; rho_2 in span(rho_0, rho_0 A): {b}')
            assert a or b
    else:
        pr(f'  ROWS hypotheses: bhat0 {bhat0}, not END {not end}, dh_2 = {dh[2]}, dh_3 = {dh[3]}')
    if bhat0 and dh[2] == 0 and dh[3] == 1 and dh[4] == 1:
        rho0z = all(z(x) for x in r0)
        supp = [k + 1 for k in range(n) if not z(r1[k])]
        i = supp[0] - 1
        rowse = all(z((m.c[k] - m.c[i]) * r1[k]) for k in range(n))
        # rho_2 = lam rho_1
        lam = r2[i] / r1[i]
        lamok = all(z(r2[k] - lam * r1[k]) for k in range(n))
        pr(f'  ROWSE hypotheses hold (dh_2 = 0, dh_3 = dh_4 = 1): rho_0 = 0: {rho0z}; support of rho_1: {supp} '
           f'(last stage in it: {n in supp}); ROWSE<{i+1}>: {rowse}; rho_2 = lam rho_1: {lamok}; '
           f'nodes on the support: {[str(m.c[k-1]) if m.exact else mp.nstr(m.c[k-1], 8) for k in supp]}')
        assert rho0z and rowse and lamok and len(supp) >= 2 and n not in supp
    else:
        pr(f'  ROWSE hypotheses: bhat0 {bhat0}, dh_2..dh_4 = {dh[2:5]}')


def negative_controls(out):
    pr = lambda *a: print(*a, file=out)
    pr('=== negative controls')
    m = R.Method(ROOT + 'methods_known/hairer1977_o8_s8_table7.txt')
    # (1) perturb d_8: order conditions and orthogonality must fail, and Lemma 2 / cuts become meaningless
    mp_ = R.Method(ROOT + 'methods_known/hairer1977_o8_s8_table7.txt')
    mp_.d[-1] += Fr(1, 1000)
    bad = R.order_defects(mp_, 8)
    orth_fail = [(k, l) for l in range(8) for k in range(8 - l)
                 if any(dot(r, v) != 0 for r in R.Fhat(mp_, k) for v in R.E(mp_, l))]
    pr(f'  Hairer 8-stage with d_8 += 1/1000: {len(bad)} violated linear conditions; Fhat_k _|_ E_l fails at '
       f'{len(orth_fail)} pairs (k, l), first {orth_fail[:4]}')
    assert bad and orth_fail
    # (2) perturb a_{5,2}: Fhat orthogonality fails too; compare dims
    mq = R.Method(ROOT + 'methods_known/hairer1977_o8_s8_table7.txt')
    mq.A[4][1] += Fr(1, 1000)
    bad = R.order_defects(mq, 8)
    dq = [R.rank(R.F(mq, l), True) for l in range(9)]
    pr(f'  Hairer 8-stage with abar_52 += 1/1000: {len(bad)} violated conditions; d_0..d_8 = {dq} '
       f'(START structure A1 = c^2/2 is broken, so d_2 = {dq[2]})')
    assert bad and dq[2] == 1
    # (3) split stage 1 of Hairer's method into two identical stages: a 9-stage method of order 8 with c_1 = c_2 = 0,
    # A1 = c^2/2; the second entry of nu_1 1 vanishes (why TF needs c_2 != 0), and merging gives the method back.
    n = m.n
    N = n + 1
    A = [[Fr(0)] * N for _ in range(N)]
    for i in range(n):
        for j in range(i):
            ii, jj = i + 1, j + 1
            A[ii][jj] = m.A[i][j]
    # split column 1 weights between stages 1 and 2: rows >= 3 use half of the old column 1 on each copy
    for i in range(2, N):
        A[i][0] = A[i][1] = m.A[i - 1][0] / 2
    c = [Fr(0)] + list(m.c)
    d = [m.d[0] / 3, 2 * m.d[0] / 3] + list(m.d[1:])
    b = [m.b[0] / 4, 3 * m.b[0] / 4] + list(m.b[1:])
    ms = R.Method.from_arrays(A, c, d, b)
    bad = R.order_defects(ms, 8)
    A1 = ms.Acol([Fr(1)] * N)
    u = ms.nu(1)
    pr(f'  split method (9 stages, c_1 = c_2 = 0, abar_21 = 0): violated linear conditions of order 8: {len(bad)}; '
       f'A1 = c^2/2: {all(A1[i] == c[i] ** 2 / 2 for i in range(N))}; (nu_1 1)_2 = {u[1]} (so TF cannot be read off '
       f'stage 2); d_9 != 0: {d[-1] != 0}')
    assert not bad and u[1] == 0
    # merge back
    Am = [[Fr(0)] * n for _ in range(n)]
    for i in range(1, n):
        Am[i][0] = A[i + 1][0] + A[i + 1][1]
        for j in range(1, i):
            Am[i][j] = A[i + 1][j + 1]
    mm = R.Method.from_arrays(Am, [c[0]] + c[2:], [d[0] + d[1]] + d[2:], [b[0] + b[1]] + b[2:])
    same = mm.A == m.A and mm.c == m.c and mm.d == m.d and mm.b == m.b
    pr(f'  merging stages 1, 2 of the split method gives Hairer\'s method back: {same}')
    assert same
    # (4) a non-minimal method violating a dimension forced at minimal n: DEP 6(4)6FM (6 stages, order 6) against
    # enum_dims.allowed(6, 5): the 6-stage dimension vector is not a 5-stage one (the test can fail).
    m6 = R.Method(ROOT + 'methods_known/dep1987a_rkn64_6fm_o6_s6.txt')
    d6 = tuple(R.rank(R.F(m6, l), True) for l in range(6))
    dh6 = tuple(R.rank(R.Fhat(m6, k), True) for k in range(6))
    st, en = m6.c[0] == 0, (m6.c[-1] == 1 and m6.b[-1] == 0)
    in5 = (d6, dh6) in set(enum_dims.allowed(6, 5, st, en, 5))
    in6 = (d6, dh6) in set(enum_dims.allowed(6, 6, st, en, 5))
    pr(f'  DEP 6(4)6FM: d = {d6}, dh = {dh6}, START {st}, END {en}; in allowed(6, 5): {in5}; in allowed(6, 6): {in6}')
    assert in6


if __name__ == '__main__':
    out = sys.stdout
    for path, p, minimal in METHODS:
        report(path, p, minimal, out)
        out.flush()
    negative_controls(out)
    print('ALL ASSERTIONS PASSED', file=out)
