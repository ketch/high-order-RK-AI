"""Driver: tree-based order check, tree-free series check, structure, controls.
Usage: python3 run_checks.py  (writes nothing; prints a report)"""
import os
import sys
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import rknchk as R

mp.mp.dps = 150
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
MD = os.path.join(ROOT, 'realization', 'rkn', 'order10', 'methods')
MK = os.path.join(ROOT, 'realization', 'rkn', 'methods_known')


def e(x):
    return mp.nstr(x, 3) if x is not None else '-'


def count_check():
    # independent recount by the generating function F = x/(1-x) * prod_T (1 - x^(1+rho(T)))^(-1)
    N = 12
    a = [0] * (N + 1)   # a[n] = number of SN-trees of order n
    for n in range(1, N + 1):
        # coefficient of x^(n-1) in 1/(1-x) * prod_{k<n} (1-x^(1+k))^(-a[k])
        poly = [1] + [0] * (n - 1)
        for k in range(1, n):
            for _ in range(a[k]):
                w = 1 + k
                for i in range(w, n):
                    poly[i] += poly[i - w]
        for i in range(1, n):
            poly[i] += poly[i - 1]
        a[n] = poly[n - 1]
    gen = [len(R.trees(n)) for n in range(1, N + 1)]
    print('SN-trees per order (enumeration):     ', gen)
    print('SN-trees per order (generating fn):   ', a[1:])
    assert gen == a[1:]
    for p in (8, 9, 10, 11):
        nd = sum(gen[:p]); nb = sum(gen[:p - 1])
        print(f'  order {p}: {nd} conditions on b (y\') + {nb} on bbar (y) = {nd + nb}')


def check_trees(name, M, p, extra=''):
    r = R.residuals(M, p + 1)
    inside = max(max(r[n][0] for n in range(1, p + 1)), max(r[n][1] for n in range(1, p)))
    inside_g = max(max(r[n][2] for n in range(1, p)), r[p][0] * max(R.gamma(t) for t in R.trees(p)))
    nxt = max(r[p + 1][0], r[p][1])
    perorder = ' '.join(e(max(r[n][0], r[n][1] if n < p else 0)) for n in range(1, p + 1))
    print(f'{name}: s={M["s"]} claimed p={p}: max|res| orders<=p {e(inside)}; next order (b: rho={p+1}, '
          f'bbar: rho={p}) {e(nxt)} {extra}')
    print(f'    per order 1..{p}: {perorder}')
    return inside, nxt


def check_series(name, M, p, seeds=(1, 2)):
    N = p + 2
    worst_in = mp.mpf(0); first_out = []
    for sd in seeds:
        f = R.make_f(sd, 3, 4)
        import random
        Rn = random.Random(100 + sd)
        y0 = [mp.mpf(Rn.randint(-500, 500)) / 1000 for _ in range(3)]
        yp0 = [mp.mpf(Rn.randint(-500, 500)) / 1000 for _ in range(3)]
        t0 = mp.mpf(Rn.randint(-500, 500)) / 1000
        ey, eyp = R.series_local_error(M, f, 3, N, t0, y0, yp0)
        worst_in = max(worst_in, max(ey[:p + 1]), max(eyp[:p + 1]))
        first_out.append((ey[p + 1], eyp[p + 1]))
    print(f'    series check (2 random f, dim 3, non-autonomous): max coeff of h^0..h^{p} in local errors '
          f'{e(worst_in)}; coeff of h^{p+1} (y, y\'): ' + ', '.join(f'({e(a)}, {e(b)})' for a, b in first_out))
    return worst_in, first_out


def structure(name, M, tol=mp.mpf('1e-40')):
    info = R.structure(M, tol)
    c = M['c']
    print(f'    nodes: ' + ', '.join(mp.nstr(x, 8) for x in c))
    print(f'    c1={e(c[0])}, |c_s-1|={e(abs(c[-1]-1))}, |c3-2c2|={e(abs(c[2]-2*c[1]))}, d2={e(M["d"][1])}, '
          f'b_s={e(M["b"][-1])}, equal-node pairs {info["equal_nodes"]}, unused stages {info["unused"]}, '
          f'classes {info["n_classes"]}/{M["s"]}')
    print(f'    min nonzero |d_i| {e(info["min_abs_d_nonzero"])}; max |entry| {e(info["max_entry"])}; '
          f'FSAL defect {e(info["fsal_defect"])}; max|bbar-d(1-c)| {e(info["bbar_minus_d(1-c)"])}; '
          f'max|abar1-c^2/2| {e(info["rowsum_minus_c2/2"])}')
    # smallest gap between distinct nodes
    gaps = [abs(c[i] - c[j]) for i in range(len(c)) for j in range(i + 1, len(c)) if abs(c[i] - c[j]) >= tol]
    print(f'    smallest gap between distinct nodes {e(min(gaps))}; '
          f'min |d_i|,|b_i| over all i: {e(min(abs(x) for x in M["d"]))}, {e(min(abs(x) for x in M["b"]))}')
    return info


def rk_to_rkn(A, b):
    s = len(b)
    c = [mp.fsum(A[i]) for i in range(s)]
    A2 = [[mp.fsum(A[i][k] * A[k][j] for k in range(s)) for j in range(s)] for i in range(s)]
    bb = [mp.fsum(b[k] * A[k][j] for k in range(s)) for j in range(s)]
    return dict(s=s, A=A2, c=c, d=list(b), b=bb)


def stepanov():
    path = os.path.join(ROOT, 'data', 'stepanov15_order10.txt')
    s3, s7 = mp.sqrt(3), mp.sqrt(7)
    s21 = mp.sqrt(21)
    al = mp.sqrt((7 + 2 * s7) / 21); be = mp.sqrt((7 - 2 * s7) / 21)
    vals = []
    for line in open(path):
        n = [int(x) for x in line.split()]
        assert len(n) == 9
        vals.append((n[0] + n[1] * s3 + n[2] * s7 + n[3] * s21 + n[4] * al + n[5] * be + n[6] * s7 * al
                     + n[7] * s7 * be) / n[8])
    s = 15
    assert len(vals) == s + s + s * (s - 1) // 2
    c, b, low = vals[:s], vals[s:2 * s], vals[2 * s:]
    A = [[mp.mpf(0)] * s for _ in range(s)]
    k = 0
    for i in range(s):
        for j in range(i):
            A[i][j] = low[k]; k += 1
    assert max(abs(mp.fsum(A[i]) - c[i]) for i in range(s)) < mp.mpf('1e-100')
    return rk_to_rkn(A, b)


def rk4():
    h = mp.mpf(1) / 2
    A = [[0, 0, 0, 0], [h, 0, 0, 0], [0, h, 0, 0], [0, 0, 1, 0]]
    A = [[mp.mpf(x) for x in r] for r in A]
    b = [mp.mpf(1) / 6, mp.mpf(1) / 3, mp.mpf(1) / 3, mp.mpf(1) / 6]
    return rk_to_rkn(A, b)


def perturb(M, i, j, eps):
    A = [list(r) for r in M['A']]
    A[i - 1][j - 1] += eps
    return dict(M, A=A)


if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if which in ('all', 'count'):
        count_check()
    if which in ('all', 'controls'):
        print('\n=== controls')
        M = rk4(); check_trees('RK4 -> RKN (abar=A^2, bbar=bA)', M, 4); check_series('rk4', M, 4)
        M = R.read_method(os.path.join(MK, 'nystrom_o5_s4.txt')); check_trees('Nystrom o5 s4 (HNW Tab. 14.2)', M, 5)
        check_series('ny5', M, 5)
        M = R.read_method(os.path.join(MK, 'hairer1977_o8_s8_table7.txt')); check_trees('Hairer 1977 o8 s8', M, 8)
        M = stepanov(); check_trees('Stepanov 15-stage RK o10 -> RKN', M, 10); check_series('stp', M, 10)
        M = R.read_method(os.path.join(MK, 'hairer1982_o10_s11_table2.txt'))
        check_trees('Hairer 1982 Table 2 (20 digits, transcription)', M, 10)
        M = R.read_method(os.path.join(MD, 'ref_hairer1982_o10_s11_table2.txt'))
        check_trees('Hairer 1982 Table 2 refined (author file)', M, 10); check_series('h82', M, 10)
        M0 = R.read_method(os.path.join(MD, 's10_p10_H_1_2883.txt'))
        for (i, j, ep) in ((5, 3, '1e-30'), (10, 9, '1e-50')):
            check_trees(f'NEGATIVE: s10_p10_H_1_2883 with abar_{i}{j} += {ep}', perturb(M0, i, j, mp.mpf(ep)), 10)
        Mc = dict(M0, c=list(M0['c'])); Mc['c'][3] += mp.mpf('1e-40')
        check_trees('NEGATIVE: s10_p10_H_1_2883 with c_4 += 1e-40', Mc, 10)
        Md = dict(M0, d=list(M0['d'])); Md['d'][6] += mp.mpf('1e-60')
        check_trees('NEGATIVE: s10_p10_H_1_2883 with d_7 += 1e-60', Md, 10)
        check_series('neg', perturb(M0, 5, 3, mp.mpf('1e-30')), 10, seeds=(1,))
    if which in ('all', 'targets'):
        print('\n=== targets')
        files = sorted(f for f in os.listdir(MD) if f.startswith('s10_p10_') or f.startswith('s9_p9_'))
        for fn in files:
            p = 10 if fn.startswith('s10') else 9
            M = R.read_method(os.path.join(MD, fn))
            check_trees(fn, M, p)
            if fn in ('s10_p10_H_1_1250.txt', 's10_p10_H_1_2883.txt', 's10_p10_HR69_1_209.txt',
                      's10_p10_H_1_1659.txt', 's9_p9_full_91_483.txt', 's9_p9_full_91_2315.txt'):
                check_series(fn, M, p)
            structure(fn, M)
