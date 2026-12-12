"""Test tableaux for check B of the spancheck tool (none of them is among the tool's own test inputs).
Each case: name, ring of the file, A, b, P, file text, extra arguments, and the 'components' in which the
brute force is run (a field K with the map file-ring -> K, and a float point for approximate values)."""
from fractions import Fraction as F
import math
import random

from bf import QQ, PolyMod

# ---------------------------------------------------------------- linear algebra over a field R


def solve(R, M, rhs):
    n = len(M)
    M = [list(r) + [y] for r, y in zip(M, rhs)]
    for col in range(n):
        piv = next(i for i in range(col, n) if not R.is_zero(M[i][col]))
        M[col], M[piv] = M[piv], M[col]
        iv = R.inv(M[col][col])
        M[col] = [R.mul(iv, x) for x in M[col]]
        for i in range(n):
            if i != col and not R.is_zero(M[i][col]):
                f = M[i][col]
                M[i] = [R.sub(x, R.mul(f, y)) for x, y in zip(M[i], M[col])]
    return [M[i][n] for i in range(n)]


def nullspace(R, rows, ncols):
    """basis of {w : r.w = 0 for all rows r}"""
    M = [list(r) for r in rows]
    pivcols, r = [], 0
    for col in range(ncols):
        piv = next((i for i in range(r, len(M)) if not R.is_zero(M[i][col])), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        iv = R.inv(M[r][col])
        M[r] = [R.mul(iv, x) for x in M[r]]
        for i in range(len(M)):
            if i != r and not R.is_zero(M[i][col]):
                f = M[i][col]
                M[i] = [R.sub(x, R.mul(f, y)) for x, y in zip(M[i], M[r])]
        pivcols.append(col)
        r += 1
    free = [c for c in range(ncols) if c not in pivcols]
    basis = []
    for fc in free:
        w = [R.zero] * ncols
        w[fc] = R.one
        for i, pc in enumerate(pivcols):
            w[pc] = R.neg(M[i][fc])
        basis.append(w)
    return basis


def zeros(R, s):
    return [[R.zero] * s for _ in range(s)]


def h(R, q):
    return R.from_rat(F(q))


# ---------------------------------------------------------------- method families


def vandermonde_b(R, c, k):
    """b (len(c) = k) with sum b_i c_i^j = 1/(j+1), j = 0..k-1"""
    M = []
    for j in range(k):
        row = []
        for ci in c:
            p = R.one
            for _ in range(j):
                p = R.mul(p, ci)
            row.append(p)
        M.append(row)
    return solve(R, M, [h(R, F(1, j + 1)) for j in range(k)])


def kutta3(R, c2, c3):
    c = [R.zero, c2, c3]
    b = vandermonde_b(R, c, 3)
    A = zeros(R, 3)
    A[1][0] = c2
    a32 = R.mul(h(R, F(1, 6)), R.inv(R.mul(b[2], c2)))
    A[2][1] = a32
    A[2][0] = R.sub(c3, a32)
    return A, b


def rk4fam(R, c2, c3):
    one = R.one
    c = [R.zero, c2, c3, one]
    b = vandermonde_b(R, c, 4)
    m = R.mul
    # unknowns a32, a42, a43
    M = [[m(b[2], c2), m(b[3], c2), m(b[3], c3)],
         [m(m(b[2], c3), c2), m(b[3], c2), m(b[3], c3)],
         [m(b[2], m(c2, c2)), m(b[3], m(c2, c2)), m(b[3], m(c3, c3))]]
    a32, a42, a43 = solve(R, M, [h(R, F(1, 6)), h(R, F(1, 8)), h(R, F(1, 12))])
    A = zeros(R, 4)
    A[1][0] = c2
    A[2][1], A[2][0] = a32, R.sub(c3, a32)
    A[3][1], A[3][2] = a42, a43
    A[3][0] = R.sub(R.sub(one, a42), a43)
    return A, b


def rational_tab(rows, b):
    s = len(b)
    A = [[F(0)] * s for _ in range(s)]
    for i, r in enumerate(rows):
        for j, x in enumerate(r):
            A[i][j] = F(x)
    return A, [F(x) for x in b]


def dopri5(embedded=False):
    rows = [[],
            ['1/5'],
            ['3/40', '9/40'],
            ['44/45', '-56/15', '32/9'],
            ['19372/6561', '-25360/2187', '64448/6561', '-212/729'],
            ['9017/3168', '-355/33', '46732/5247', '49/176', '-5103/18656'],
            ['35/384', '0', '500/1113', '125/192', '-2187/6784', '11/84']]
    b5 = ['35/384', '0', '500/1113', '125/192', '-2187/6784', '11/84', '0']
    b4 = ['5179/57600', '0', '7571/16695', '393/640', '-92097/339200', '187/2100', '1/40']
    return rational_tab(rows, b4 if embedded else b5)


def rkf45(fifth=True):
    rows = [[], ['1/4'], ['3/32', '9/32'], ['1932/2197', '-7200/2197', '7296/2197'],
            ['439/216', '-8', '3680/513', '-845/4104'],
            ['-8/27', '2', '-3544/2565', '1859/4104', '-11/40']]
    b5 = ['16/135', '0', '6656/12825', '28561/56430', '-9/50', '2/55']
    b4 = ['25/216', '0', '1408/2565', '2197/4104', '-1/5', '0']
    return rational_tab(rows, b5 if fifth else b4)


def bs32(third=True):
    rows = [[], ['1/2'], ['0', '3/4'], ['2/9', '1/3', '4/9']]
    return rational_tab(rows, ['2/9', '1/3', '4/9', '0'] if third else ['7/24', '1/4', '1/3', '1/8'])


def euler_extrap(k):
    """Aitken-Neville extrapolation of explicit Euler with n_j = j substeps, j = 1..k (polynomial in h)"""
    hs = [F(1, j) for j in range(1, k + 1)]
    w = []
    for j in range(k):
        L = F(1)
        for i in range(k):
            if i != j:
                L *= (0 - hs[i]) / (hs[j] - hs[i])
        w.append(L)
    # stage 0 shared; chain j has stages 0, then n_j - 1 new stages
    idx = [[0] for _ in range(k)]
    s = 1
    for j in range(k):
        for m in range(1, j + 1):
            idx[j].append(s)
            s += 1
    A = [[F(0)] * s for _ in range(s)]
    b = [F(0)] * s
    for j in range(k):
        n = j + 1
        for m in range(1, n):
            for l in range(m):
                A[idx[j][m]][idx[j][l]] = F(1, n)
        for l in range(n):
            b[idx[j][l]] += w[j] * F(1, n)
    return A, b


def lobatto3c():
    return rational_tab([['1/6', '-1/3', '1/6'], ['1/6', '5/12', '-1/12'], ['1/6', '2/3', '1/6']],
                        ['1/6', '2/3', '1/6'])


def lobatto3b():
    return rational_tab([['1/6', '-1/6', '0'], ['1/6', '1/3', '0'], ['1/6', '5/6', '0']], ['1/6', '2/3', '1/6'])


def rk4():
    return rational_tab([[], ['1/2'], ['0', '1/2'], ['0', '0', '1']], ['1/6', '1/3', '1/3', '1/6'])


def permute(R, A, b, perm):
    """stage i of the new tableau = stage perm[i] of the old one"""
    s = len(b)
    return [[A[perm[i]][perm[j]] for j in range(s)] for i in range(s)], [b[perm[i]] for i in range(s)]


def plant_b(R, A, b, q, rng, scale):
    """b + w with w orthogonal to u(t) for all trees of order <= q-1 (so the first failing order is >= q)"""
    from bf import Evaluator, trees_of_order
    E = Evaluator(R, A, b)
    rows = [E.U(t) for n in range(1, q) for t in trees_of_order(n)]
    N = nullspace(R, rows, len(b))
    assert N, 'no room to plant'
    w = [R.zero] * len(b)
    for v in N:
        c = h(R, F(rng.randint(1, 9), rng.randint(1, 9)))
        w = [R.add(x, R.mul(c, y)) for x, y in zip(w, v)]
    return [R.add(x, R.mul(scale, y)) for x, y in zip(b, w)]


def randrat(rng, num=9, den=9):
    return F(rng.randint(-num, num), rng.randint(1, den))


# ---------------------------------------------------------------- writing files


def fmt(q):
    q = F(q)
    return str(q.numerator) if q.denominator == 1 else '%d/%d' % (q.numerator, q.denominator)


def write_rational(A, b, header):
    out = ['# ' + header]
    s = len(b)
    for i in range(s):
        for j in range(s):
            if A[i][j] != 0:
                out.append('a %d %d %s' % (i + 1, j + 1, fmt(A[i][j])))
    for i in range(s):
        if b[i] != 0:
            out.append('b %d %s' % (i + 1, fmt(b[i])))
    return '\n'.join(out) + '\n'


def write_field(A, b, m, root, header, extra_degree=False):
    """entries: tuples of Fractions (coefficients in x); m: list of Fractions (constant first)"""
    out = ['# ' + header, 'field ' + ' '.join(fmt(x) for x in m)]
    if root is not None:
        out.append('root %s %s' % (fmt(root[0]), fmt(root[1])))
    s = len(b)

    def coeffs(e):
        c = list(e)
        if extra_degree and any(x != 0 for x in c):
            # write e + (x^d - ...)*1 * 0 ... : append m times a rational factor 0? Instead: e + 3*m(x) (same element)
            mm = list(m) + [F(0)] * (len(c) + 1 - len(m))
            c = c + [F(0)] * (len(mm) - len(c))
            c = [x + 3 * y for x, y in zip(c, mm)]
        while len(c) > 1 and c[-1] == 0:
            c.pop()
        return ' '.join(fmt(x) for x in c)
    for i in range(s):
        for j in range(s):
            if any(x != 0 for x in A[i][j]):
                out.append('a %d %d %s' % (i + 1, j + 1, coeffs(A[i][j])))
    for i in range(s):
        if any(x != 0 for x in b[i]):
            out.append('b %d %s' % (i + 1, coeffs(b[i])))
    return '\n'.join(out) + '\n'


def tower_expr(e):
    """e: element of PolyMod(PolyMod(QQ, f_u), f_v): tuple over v of tuples over u"""
    terms = []
    for j, cu in enumerate(e):
        for i, c in enumerate(cu):
            if c != 0:
                mon = '(%s)' % fmt(c)
                if i:
                    mon += '*u^%d' % i
                if j:
                    mon += '*v^%d' % j
                terms.append(mon)
    return ' + '.join(terms) if terms else '0'


def write_tower(A, b, header, rel_u, rel_v):
    out = ['# ' + header, 'var u ' + rel_u, 'var v ' + rel_v]
    s = len(b)
    T0 = ((F(0),) * 2,) * 3
    for i in range(s):
        for j in range(s):
            if A[i][j] != T0:
                out.append('a %d %d %s' % (i + 1, j + 1, tower_expr(A[i][j])))
    for i in range(s):
        if b[i] != T0:
            out.append('b %d %s' % (i + 1, tower_expr(b[i])))
    return '\n'.join(out) + '\n'


# ---------------------------------------------------------------- polynomial helpers over Q (lists, constant first)


def pmul(a, b):
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def pmod(a, f):
    """a mod monic f"""
    a = list(a)
    d = len(f) - 1
    for k in range(len(a) - 1, d - 1, -1):
        c = a[k]
        if c:
            for i in range(d + 1):
                a[k - d + i] -= c * f[i]
    a = a[:d] + [F(0)] * max(0, d - len(a))
    return tuple(a)


def crt(r1, f1, r2, f2):
    """polynomial F mod f1*f2 with F = r1 mod f1, F = r2 mod f2 (f1, f2 coprime, monic)"""
    K2 = PolyMod(QQ, f2)
    inv_f1 = K2.inv(pmod(f1, f2))
    k = K2.mul(K2.sub(pmod(r2, f2), pmod(r1, f2)), inv_f1)
    Fp = list(r1) + [F(0)] * (len(f1) + len(f2))
    prod = pmul(f1, list(k))
    for i, x in enumerate(prod):
        Fp[i] += x
    return pmod(Fp, pmul(f1, f2))


# ---------------------------------------------------------------- the cases


def build_cases():
    cases = []
    rng = random.Random(20261212)

    def add_q(name, A, b, P, args=(), note=''):
        cases.append(dict(name=name, P=P, args=list(args), text=write_rational(A, b, name + ': ' + note),
                          comps=[dict(R=QQ, A=A, b=b, label='Q')], note=note))

    # --- rational families and classical methods
    for c2, c3 in [(F(1, 3), F(3, 4)), (F(2, 5), F(7, 8))]:
        A, b = kutta3(QQ, c2, c3)
        add_q('kutta3_%s_%s' % (fmt(c2).replace('/', 'o'), fmt(c3).replace('/', 'o')), A, b, 5,
              note='Kutta order-3 family, c2=%s, c3=%s' % (c2, c3))
    for c2, c3 in [(F(1, 3), F(3, 5)), (F(2, 7), F(5, 9))]:
        A, b = rk4fam(QQ, c2, c3)
        add_q('rk4fam_%s_%s' % (fmt(c2).replace('/', 'o'), fmt(c3).replace('/', 'o')), A, b, 6,
              note='4-stage order-4 family, c2=%s, c3=%s, c4=1' % (c2, c3))
    A, b = dopri5()
    add_q('dopri5', A, b, 7, note='Dormand-Prince 5th-order weights')
    add_q('dopri5_P5', A, b, 5, note='Dormand-Prince 5th-order weights, P = 5 (pass expected)')
    A4, b4 = dopri5(True)
    add_q('dopri5_emb4', A4, b4, 6, note='Dormand-Prince embedded 4th-order weights (b_7 != 0)')
    A, b = rkf45(True)
    add_q('rkf45_b5', A, b, 7, note='Fehlberg 4(5), fifth-order weights')
    A, b = rkf45(False)
    add_q('rkf45_b4', A, b, 6, note='Fehlberg 4(5), fourth-order weights (b_6 = 0: unused last stage)')
    A, b = bs32(True)
    add_q('bs32_b3', A, b, 5, note='Bogacki-Shampine, third-order weights (b_4 = 0)')
    A, b = bs32(False)
    add_q('bs32_b2', A, b, 5, note='Bogacki-Shampine, second-order weights')
    for k in (4, 6):
        A, b = euler_extrap(k)
        add_q('euler_extrap_k%d' % k, A, b, k + 2,
              note='Aitken-Neville extrapolation of explicit Euler, n_j = 1..%d, %d stages (many repeated nodes)'
              % (k, len(b)))
    A, b = lobatto3c()
    add_q('lobatto3c', A, b, 6, note='Lobatto IIIC, 3 stages (fully implicit, rational)')
    A, b = lobatto3b()
    add_q('lobatto3b', A, b, 6, note='Lobatto IIIB, 3 stages (last column zero)')
    A, b = rk4()
    A2, b2 = permute(QQ, A, b, [3, 1, 0, 2])
    add_q('rk4_permuted', A2, b2, 6, note='RK4 with stages permuted (entries above the diagonal; same method)')
    # --- random rational tableaux
    for t in range(2):
        s = 5
        A = [[randrat(rng) if j < i else F(0) for j in range(s)] for i in range(s)]
        c = [sum(r) for r in A]
        # b: quadrature conditions up to degree 2 plus two random entries
        b0 = [randrat(rng), randrat(rng)]
        M = [[ci ** j for ci in c[2:]] for j in range(3)]
        rhs = [F(1, j + 1) - sum(b0[i] * c[i] ** j for i in range(2)) for j in range(3)]
        b = b0 + solve(QQ, M, rhs)
        add_q('random_erk5_%d' % t, A, b, 5, note='random explicit 5 stages, b exact for polynomials of degree 2')
    for t in range(2):
        s = 4
        A = [[randrat(rng) if j <= i else F(0) for j in range(s)] for i in range(s)]
        b = [randrat(rng) for _ in range(s)]
        b[-1] = 1 - sum(b[:-1])
        add_q('random_dirk4_%d' % t, A, b, 4, note='random DIRK 4 stages, sum b = 1')
    s = 3
    A = [[randrat(rng) for j in range(s)] for i in range(s)]
    b = [randrat(rng) for _ in range(s)]
    add_q('random_implicit3', A, b, 3, note='random fully implicit 3 stages (generic: fails at 1)')
    # --- planted failures
    A, b = euler_extrap(6)
    for q in (3, 5, 6):
        bp = plant_b(QQ, A, b, q, rng, F(1, 1000))
        add_q('planted_extrap6_q%d' % q, A, bp, 8,
              note='Euler extrapolation k=6 with b += w, w orthogonal to u(t) for |t| <= %d' % (q - 1))
    A, b = dopri5()
    A1 = [r[:] for r in A]
    A1[2][1] += F(1, 1000); A1[2][0] -= F(1, 1000)
    add_q('planted_dopri5_a32', A1, b, 7, note='DP5 with a32 += 1/1000, a31 -= 1/1000 (c unchanged): fails at 3')
    A2 = [r[:] for r in A]
    # row 4 (index 3): d1 + d2 + d3 = 0, d2 c2 + d3 c3 = 0
    c2, c3 = F(1, 5), F(3, 10)
    d3 = F(1, 1000); d2 = -d3 * c3 / c2; d1 = -d2 - d3
    A2[3][0] += d1; A2[3][1] += d2; A2[3][2] += d3
    add_q('planted_dopri5_row4', A2, b, 7, note='DP5 row 4 perturbed, A1 and A c unchanged: fails at 4')
    A, b = dopri5()
    add_q('dopri5_toolperturb', A, b, 6, args=['--perturb', '3', '2', '1/1000'], note='tool --perturb 3 2 1/1000')
    cases[-1]['comps'][0]['A'] = [r[:] for r in A]
    cases[-1]['comps'][0]['A'][2][1] += F(1, 1000)
    # --- degenerate
    A, b = rk4()
    s = 6
    Ad = [[F(0)] * s for _ in range(s)]
    # stage order: 0 (RK4 stage 1), 1 (zero row: equals y_n), 2,3 (RK4 stage 2 twice), 4 (RK4 stage 3), 5 (RK4 st 4)
    Ad[2][0] = F(1, 2); Ad[3][1] = F(1, 2)
    Ad[4][2] = F(1, 4); Ad[4][3] = F(1, 4)
    Ad[5][4] = F(1)
    bd = [F(1, 12), F(1, 12), F(1, 6), F(1, 6), F(1, 3), F(1, 6)]
    add_q('rk4_split_stages', Ad, bd, 6,
          note='RK4 with stage 1 duplicated as a zero row and stage 2 duplicated, weights split: order 4')
    Au = [[F(0)] * 6 for _ in range(6)]
    for i in range(4):
        for j in range(4):
            Au[i][j] = A[i][j]
    Au[4][0] = F(3, 7); Au[4][2] = F(-2, 5); Au[5][4] = F(5, 3); Au[5][1] = F(1, 9)
    bu = b + [F(0), F(0)]
    add_q('rk4_two_unused', Au, bu, 6, note='RK4 plus two stages with b = 0 (one depends on the other)')
    add_q('zero_b', A, [F(0)] * 4, 3, note='RK4 A with b = 0: fails at 1')
    add_q('euler_P1', [[F(0)]], [F(1)], 1, note='explicit Euler, P = 1')
    add_q('euler_P9', [[F(0)]], [F(1)], 9, note='explicit Euler, P = 9: fails at 2')
    add_q('one_stage_half', [[F(1, 2)]], [F(1)], 4, note='implicit midpoint (1 stage): order 2')
    add_q('one_stage_b_half', [[F(0)]], [F(1, 2)], 3, note='b = 1/2: fails at 1')
    Ar = [[F(0)] * 4 for _ in range(4)]
    Ar[1][0] = F(1, 2); Ar[2][0] = F(1, 4); Ar[2][1] = F(1, 4); Ar[3][2] = F(1, 2)
    add_q('repeated_nodes', Ar, [F(1, 6), F(1, 3), F(1, 3), F(1, 6)], 5,
          note='c = (0, 1/2, 1/2, 1/2) (repeated nodes), RK4 weights')
    return cases, rng


def build_field_cases(rng):
    cases = []
    # ---------------- Q(sqrt 2)
    m2 = [F(-2), F(0), F(1)]
    K2 = PolyMod(QQ, m2, point=math.sqrt(2))
    K2n = PolyMod(QQ, m2, point=-math.sqrt(2))
    x = K2.gen()

    def lin(R, a0, a1):
        return R.add(R.from_rat(F(a0)), R.mul(R.from_rat(F(a1)), R.gen()))

    def add_f(name, A, b, P, m, root, R, args=(), note='', extra_degree=False, comps=None):
        cases.append(dict(name=name, P=P, args=list(args),
                          text=write_field(A, b, m, root, name + ': ' + note, extra_degree),
                          comps=comps or [dict(R=R, A=A, b=b, label=str(m))], note=note))

    g = lin(K2, 1, F(-1, 2))
    A = [[g, K2.zero], [K2.sub(K2.one, g), g]]
    b = [K2.sub(K2.one, g), g]
    add_f('sdirk2_sqrt2', A, b, 4, m2, (F(141, 100), F(142, 100)), K2,
          note='2-stage SDIRK, gamma = 1 - sqrt2/2, order 2')
    add_f('sdirk2_sqrt2_negroot', A, b, 4, m2, (F(-142, 100), F(-141, 100)), K2n,
          note='same entries, root -sqrt2 selected (gamma = 1 + sqrt2/2)')
    add_f('sdirk2_sqrt2_noroot', A, b, 4, m2, None, K2, note='same, no root line')
    A, b = kutta3(K2, lin(K2, 0, F(1, 3)), lin(K2, F(1, 2), F(1, 5)))
    add_f('kutta3_sqrt2', A, b, 5, m2, (F(141, 100), F(142, 100)), K2, note='Kutta order-3 family, c2 = sqrt2/3, '
          'c3 = 1/2 + sqrt2/5')
    add_f('kutta3_sqrt2_highdeg', A, b, 5, m2, (F(141, 100), F(142, 100)), K2, extra_degree=True,
          note='same, every entry written as e + 3 m(x) (coefficient lists longer than deg m)')
    A, b = rk4fam(K2, lin(K2, 0, F(1, 4)), lin(K2, F(1, 2), F(1, 7)))
    add_f('rk4fam_sqrt2', A, b, 6, m2, (F(141, 100), F(142, 100)), K2,
          note='4-stage order-4 family, c2 = sqrt2/4, c3 = 1/2 + sqrt2/7')
    # non-monic field polynomial 2x^2 - 4 (file only; same field)
    cases.append(dict(name='rk4fam_sqrt2_nonmonic', P=6, args=[],
                      text=write_field(A, b, [F(-4), F(0), F(2)], (F(141, 100), F(142, 100)),
                                       'rk4fam_sqrt2_nonmonic: field line 2x^2 - 4'),
                      comps=[dict(R=K2, A=A, b=b, label='x^2-2')], note='same as rk4fam_sqrt2, field line -4 0 2'))
    bp = plant_b(K2, A, b, 3, rng, K2.from_rat(F(1, 100)))
    add_f('planted_rk4fam_sqrt2_q3', A, bp, 6, m2, (F(141, 100), F(142, 100)), K2,
          note='rk4fam_sqrt2 with b += w, w orthogonal to 1 and c: fails at 3')
    # random DIRK over Q(sqrt2), b by quadrature conditions of degree <= 2
    s = 4
    A = [[lin(K2, rng.randint(-5, 5), F(rng.randint(-5, 5), 7)) if j <= i else K2.zero for j in range(s)]
         for i in range(s)]
    c = [K2.zero] * s
    for i in range(s):
        for j in range(s):
            c[i] = K2.add(c[i], A[i][j])
    b0 = [lin(K2, F(1, 3), F(1, 5))]
    M = [[K2.one] * 3, c[1:], [K2.mul(ci, ci) for ci in c[1:]]]
    rhs = [K2.sub(K2.from_rat(F(1, j + 1)), K2.mul(b0[0], [K2.one, c[0], K2.mul(c[0], c[0])][j])) for j in range(3)]
    b = b0 + solve(K2, M, rhs)
    add_f('random_dirk4_sqrt2', A, b, 5, m2, (F(141, 100), F(142, 100)), K2,
          note='random DIRK over Q(sqrt2), b exact for polynomials of degree 2')
    # ---------------- Q(cbrt 2)
    m3 = [F(-2), F(0), F(0), F(1)]
    K3 = PolyMod(QQ, m3, point=2 ** (1 / 3))
    cb = K3.gen()
    cb2 = K3.mul(cb, cb)
    root3 = (F(125, 100), F(127, 100))
    A, b = kutta3(K3, K3.mul(K3.from_rat(F(1, 3)), cb), K3.mul(K3.from_rat(F(1, 2)), cb2))
    add_f('kutta3_cbrt2', A, b, 5, m3, root3, K3, note='Kutta order-3 family, c2 = cbrt2/3, c3 = cbrt4/2')
    A, b = rk4fam(K3, K3.mul(K3.from_rat(F(1, 4)), cb), K3.mul(K3.from_rat(F(1, 3)), cb2))
    add_f('rk4fam_cbrt2', A, b, 6, m3, root3, K3, note='4-stage order-4 family, c2 = cbrt2/4, c3 = cbrt4/3')
    A1 = [r[:] for r in A]
    d = K3.mul(K3.from_rat(F(1, 1000)), cb)
    A1[2][1] = K3.add(A1[2][1], d); A1[2][0] = K3.sub(A1[2][0], d)
    add_f('planted_rk4fam_cbrt2_a32', A1, b, 6, m3, root3, K3,
          note='rk4fam_cbrt2 with a32 += cbrt2/1000, a31 -= cbrt2/1000: fails at 3')
    bp = plant_b(K3, A, b, 3, rng, K3.from_rat(F(1, 100)))
    add_f('planted_rk4fam_cbrt2_b', A, bp, 6, m3, root3, K3, note='rk4fam_cbrt2, b += w orthogonal to 1, c')
    s = 3
    A = [[K3.add(K3.from_rat(randrat(rng)), K3.mul(K3.from_rat(randrat(rng)), cb)) if j <= i else K3.zero
          for j in range(s)] for i in range(s)]
    c = [K3.add(K3.add(A[i][0], A[i][1]), A[i][2]) for i in range(s)]
    b = vandermonde_b(K3, c, 3)
    add_f('random_dirk3_cbrt2', A, b, 5, m3, root3, K3, note='random DIRK over Q(cbrt2), b exact for degree 2')
    # ---------------- reducible Q[x]/(m)
    # m = (x^2-2)(x-3); at sqrt2: Kutta3 with c2 = sqrt2/3, c3 = 1/2 + sqrt2/5; at 3: rational tableau RK4 with b
    # perturbed (order 1 only)
    f1, f2 = m2, [F(-3), F(1)]
    mr = pmul(f1, f2)
    Kr1 = K2
    Kr2 = PolyMod(QQ, f2, point=3.0)
    A1, b1 = kutta3(K2, lin(K2, 0, F(1, 3)), lin(K2, F(1, 2), F(1, 5)))
    A2, b2 = rational_tab([[], ['2/3'], ['1/3', '1/3']], ['1/4', '1/4', '1/2'])  # at x = 3: Ralston-like? checked
    s = 3
    Ar = [[crt(A1[i][j], f1, (A2[i][j],), f2) for j in range(s)] for i in range(s)]
    br = [crt(b1[i], f1, (b2[i],), f2) for i in range(s)]

    def comp(Kf, f, label):
        return dict(R=Kf, A=[[pmod(e, f) for e in r] for r in Ar], b=[pmod(e, f) for e in br], label=label)
    c_s2 = comp(K2, f1, 'x^2-2 (sqrt2)')
    c_s2n = comp(K2n, f1, 'x^2-2 (-sqrt2)')
    c_3 = comp(Kr2, f2, 'x-3')
    add_f('reducible_sqrt2_x3_root_sqrt2', Ar, br, 5, mr, (F(141, 100), F(142, 100)), None,
          note='m = (x^2-2)(x-3), root sqrt2 selected', comps=[c_s2])
    cases[-1]['components_prime'] = [c_s2, c_3]
    add_f('reducible_sqrt2_x3_root_negsqrt2', Ar, br, 5, mr, (F(-142, 100), F(-141, 100)), None,
          note='m = (x^2-2)(x-3), root -sqrt2 selected', comps=[c_s2n])
    cases[-1]['components_prime'] = [c_s2n, c_3]
    add_f('reducible_sqrt2_x3_root_3', Ar, br, 5, mr, (F(29, 10), F(31, 10)), None,
          note='m = (x^2-2)(x-3), root 3 selected', comps=[c_3])
    cases[-1]['components_prime'] = [c_s2, c_3]
    add_f('reducible_sqrt2_x3_noroot', Ar, br, 5, mr, None, None,
          note='m = (x^2-2)(x-3), no root line (every factor)', comps=[c_s2, c_3])
    # m = (x^2-2)(x^3-2): sqrt2 component = rk4fam_sqrt2, cbrt2 component = kutta3_cbrt2 padded to 4 stages
    A1, b1 = rk4fam(K2, lin(K2, 0, F(1, 4)), lin(K2, F(1, 2), F(1, 7)))
    A3, b3 = kutta3(K3, K3.mul(K3.from_rat(F(1, 3)), cb), K3.mul(K3.from_rat(F(1, 2)), cb2))
    A3 = [r + [K3.zero] for r in A3] + [[K3.zero] * 4]
    b3 = b3 + [K3.zero]
    mr2 = pmul(m2, m3)
    Ar = [[crt(A1[i][j], m2, A3[i][j], m3) for j in range(4)] for i in range(4)]
    br = [crt(b1[i], m2, b3[i], m3) for i in range(4)]
    c_a = comp(K2, m2, 'x^2-2')
    c_b = comp(K3, m3, 'x^3-2')
    add_f('reducible_sqrt2_cbrt2_root_sqrt2', Ar, br, 6, mr2, (F(141, 100), F(142, 100)), None,
          note='m = (x^2-2)(x^3-2), root sqrt2: order 4 expected', comps=[c_a])
    cases[-1]['components_prime'] = [c_a, c_b]
    add_f('reducible_sqrt2_cbrt2_root_cbrt2', Ar, br, 6, mr2, root3, None,
          note='m = (x^2-2)(x^3-2), root cbrt2: order 3 expected', comps=[c_b])
    cases[-1]['components_prime'] = [c_a, c_b]
    add_f('reducible_sqrt2_cbrt2_noroot', Ar, br, 6, mr2, None, None,
          note='m = (x^2-2)(x^3-2), no root line', comps=[c_a, c_b])
    # ---------------- tower Q[u, v]/(u^2 - 2, v^3 - 2)
    S = PolyMod(QQ, m2, point=math.sqrt(2))
    T = PolyMod(S, [S.from_rat(-2), S.zero, S.zero, S.one], point=2 ** (1 / 3))
    u = T.embed(S.gen())
    v = T.gen()
    c2 = T.mul(T.from_rat(F(1, 4)), u)
    c3 = T.mul(T.from_rat(F(1, 3)), T.mul(v, v))
    A, b = rk4fam(T, c2, c3)
    for name, P, bb, note in [('tower_rk4fam', 6, b, 'tower u^2-2, v^3-2; c2 = u/4, c3 = v^2/3: order 4'),
                              ('tower_rk4fam_planted', 6, plant_b(T, A, b, 3, rng, T.from_rat(F(1, 50))),
                               'same with b += w orthogonal to 1, c: fails at 3')]:
        cases.append(dict(name=name, P=P, args=[], text=write_tower(A, bb, name + ': ' + note, 'u^2 - 2', 'v^3 - 2'),
                          comps=[dict(R=T, A=A, b=bb, label='tower')], note=note))
    return cases


# ---------------------------------------------------------------- collocation methods (higher orders) over fields


def collocation(R, c):
    """A, b of the collocation method with nodes c (sum_j a_ij c_j^k = c_i^(k+1)/(k+1), sum_j b_j c_j^k = 1/(k+1))"""
    s = len(c)
    M = []
    for k in range(s):
        row = []
        for cj in c:
            p = R.one
            for _ in range(k):
                p = R.mul(p, cj)
            row.append(p)
        M.append(row)
    A = []
    for ci in c:
        rhs = []
        p = ci
        for k in range(s):
            rhs.append(R.mul(p, R.from_rat(F(1, k + 1))))
            p = R.mul(p, ci)
        A.append(solve(R, M, rhs))
    b = solve(R, M, [R.from_rat(F(1, k + 1)) for k in range(s)])
    return A, b


def build_more_cases(rng):
    cases = []

    def add(name, A, b, P, m, root, R, note, comps=None):
        cases.append(dict(name=name, P=P, args=[], text=write_field(A, b, m, root, name + ': ' + note),
                          comps=comps or [dict(R=R, A=A, b=b, label=str(m))], note=note))
    # Radau IIA, 3 stages, over Q(sqrt6): order 5
    m6 = [F(-6), F(0), F(1)]
    K6 = PolyMod(QQ, m6, point=math.sqrt(6))
    r6 = K6.gen()
    cR = [K6.sub(K6.from_rat(F(2, 5)), K6.mul(K6.from_rat(F(1, 10)), r6)),
          K6.add(K6.from_rat(F(2, 5)), K6.mul(K6.from_rat(F(1, 10)), r6)), K6.one]
    AR, bR = collocation(K6, cR)
    add('radau2a3_sqrt6', AR, bR, 7, m6, (F(24, 10), F(25, 10)), K6, 'Radau IIA 3 stages (collocation), order 5')
    # Lobatto IIIA, 4 stages, over Q(sqrt5): order 6
    m5 = [F(-5), F(0), F(1)]
    K5 = PolyMod(QQ, m5, point=math.sqrt(5))
    r5 = K5.gen()
    cL = [K5.zero, K5.sub(K5.from_rat(F(1, 2)), K5.mul(K5.from_rat(F(1, 10)), r5)),
          K5.add(K5.from_rat(F(1, 2)), K5.mul(K5.from_rat(F(1, 10)), r5)), K5.one]
    AL, bL = collocation(K5, cL)
    add('lobatto3a4_sqrt5', AL, bL, 8, m5, (F(22, 10), F(23, 10)), K5, 'Lobatto IIIA 4 stages (collocation), order 6')
    # collocation over Q(cbrt2), c4 chosen so that int_0^1 prod (t - c_i) dt = 0: order 5
    m3 = [F(-2), F(0), F(0), F(1)]
    K3 = PolyMod(QQ, m3, point=2 ** (1 / 3))
    cb = K3.gen()
    c1, c2, c3 = K3.mul(K3.from_rat(F(1, 10)), cb), K3.from_rat(F(1, 2)), K3.mul(K3.from_rat(F(1, 2)), K3.mul(cb, cb))
    # q(t) = (t-c1)(t-c2)(t-c3) = t^3 - e1 t^2 + e2 t - e3; int q = 1/4 - e1/3 + e2/2 - e3; int t q = 1/5 - e1/4 + e2/3 - e3/2
    e1 = K3.add(K3.add(c1, c2), c3)
    e2 = K3.add(K3.add(K3.mul(c1, c2), K3.mul(c1, c3)), K3.mul(c2, c3))
    e3 = K3.mul(K3.mul(c1, c2), c3)
    fr = K3.from_rat
    I0 = K3.add(K3.sub(fr(F(1, 4)), K3.mul(fr(F(1, 3)), e1)), K3.sub(K3.mul(fr(F(1, 2)), e2), e3))
    I1 = K3.add(K3.sub(fr(F(1, 5)), K3.mul(fr(F(1, 4)), e1)), K3.sub(K3.mul(fr(F(1, 3)), e2), K3.mul(fr(F(1, 2)), e3)))
    c4 = K3.mul(I1, K3.inv(I0))
    AC, bC = collocation(K3, [c1, c2, c3, c4])
    add('colloc4_cbrt2_order5', AC, bC, 7, m3, (F(125, 100), F(127, 100)), K3,
        'collocation, 4 nodes in Q(cbrt2), last node from the orthogonality condition: order 5 expected')
    AC2, bC2 = collocation(K3, [c1, c2, c3, K3.from_rat(F(9, 10))])
    add('colloc4_cbrt2_order4', AC2, bC2, 6, m3, (F(125, 100), F(127, 100)), K3,
        'collocation, 4 nodes in Q(cbrt2) without orthogonality: order 4 expected')
    # reducible: Radau IIA 3 (padded to 4 stages with an unused stage) at sqrt6, Lobatto IIIA 4 at sqrt5
    ARp = [r + [K6.zero] for r in AR] + [[K6.zero] * 4]
    bRp = bR + [K6.zero]
    mr = pmul(m6, m5)
    Ar = [[crt(ARp[i][j], m6, AL[i][j], m5) for j in range(4)] for i in range(4)]
    br = [crt(bRp[i], m6, bL[i], m5) for i in range(4)]

    def comp(Kf, f, label):
        return dict(R=Kf, A=[[pmod(e, f) for e in r] for r in Ar], b=[pmod(e, f) for e in br], label=label)
    ca, cbb = comp(K6, m6, 'x^2-6'), comp(K5, m5, 'x^2-5')
    add('reducible_radau_lobatto_root_sqrt6', Ar, br, 8, mr, (F(24, 10), F(25, 10)), None,
        'm = (x^2-6)(x^2-5): Radau IIA 3 (padded) at sqrt6, root sqrt6 selected: order 5', comps=[ca])
    cases[-1]['components_prime'] = [ca, cbb]
    add('reducible_radau_lobatto_root_sqrt5', Ar, br, 8, mr, (F(22, 10), F(23, 10)), None,
        'same ring, root sqrt5 selected: Lobatto IIIA 4, order 6', comps=[cbb])
    cases[-1]['components_prime'] = [ca, cbb]
    add('reducible_radau_lobatto_noroot', Ar, br, 8, mr, None, None, 'same ring, no root line', comps=[ca, cbb])
    # larger rational: Euler extrapolation k = 8 (29 stages), and a planted failure at q = 8
    A, b = euler_extrap(8)
    cases.append(dict(name='euler_extrap_k8', P=9, args=[], text=write_rational(A, b, 'euler_extrap_k8'),
                      comps=[dict(R=QQ, A=A, b=b, label='Q')], note='Euler extrapolation k=8, 29 stages'))
    bp = plant_b(QQ, A, b, 8, rng, F(1, 1000))
    cases.append(dict(name='planted_extrap8_q8', P=9, args=[], text=write_rational(A, bp, 'planted_extrap8_q8'),
                      comps=[dict(R=QQ, A=A, b=bp, label='Q')],
                      note='Euler extrapolation k=8, b += w orthogonal to u(t), |t| <= 7'))
    return cases
