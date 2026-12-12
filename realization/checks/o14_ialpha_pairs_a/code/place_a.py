"""Check A of the I-alpha pairs (order 14 / 24 stages): the computation at a degree-one place of F.

Own code, written from the definitions of cgpt/order14-24/README.md Sections 1, 3, 9 and bb/README.md
("Moments of the scalar identity", "I-alpha").  No author or ChatGPT code is imported.  Inputs: the
curve C(D,T) (file of lines "i j coeff", D-degree i, T-degree j; used only to list candidate T values in
the fibre over D0) and the eliminant F (one coefficient per line, ascending).  The certificate U is NOT
used: the residue of t* is identified from the trace alone (see CHECK.md, item 2).

Every division goes through inv(), which asserts a nonzero residue and records the divisor's name.

Usage: python3 place_a.py CURVE F [D0 [p]]
"""
import sys
import random
from math import factorial as fa

P = int(sys.argv[4]) if len(sys.argv) > 4 else 1000003  # set before KP, KD are reduced
DIVS = []          # (name, residue) of every divisor used on the accepted point
RECORD = [True]


def inv(x, name):
    x %= P
    assert x != 0, 'zero divisor: ' + name
    if RECORD[0]:
        DIVS.append((name, x))
    return pow(x, P - 2, P)


def frac(a, b, name='const'):
    return a % P * inv(b, name) % P


# ---------------- univariate polynomials over F_p (lists, low degree first) ----------------
def ptrim(a):
    a = [x % P for x in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def padd(a, b):
    n = max(len(a), len(b))
    return ptrim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def pscale(a, k):
    return ptrim([x * k for x in a])


def pmul(a, b):
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] = (r[i + j] + x * y) % P
    return ptrim(r)


def pdivmod(a, b):
    a = ptrim(a); b = ptrim(b)
    assert b
    ib = pow(b[-1], P - 2, P)
    q = [0] * max(0, len(a) - len(b) + 1)
    a = a[:]
    while len(a) >= len(b):
        k = a[-1] * ib % P
        sh = len(a) - len(b)
        q[sh] = k
        for i, y in enumerate(b):
            a[sh + i] = (a[sh + i] - k * y) % P
        a = ptrim(a)
    return ptrim(q), a


def pmonic(a):
    a = ptrim(a)
    return pscale(a, pow(a[-1], P - 2, P)) if a else a


def pgcd(a, b):
    a, b = ptrim(a), ptrim(b)
    while b:
        a, b = b, pdivmod(a, b)[1]
    return pmonic(a)


def pgcd_all(lst):
    g = []
    for x in lst:
        g = pgcd(g, x)
    return g


def peval(a, x):
    r = 0
    for co in reversed(a):
        r = (r * x + co) % P
    return r


def pderiv(a):
    return ptrim([i * a[i] for i in range(1, len(a))])


def ppowmod(base, e, m):
    r = [1]
    b = pdivmod(base, m)[1]
    while e:
        if e & 1:
            r = pdivmod(pmul(r, b), m)[1]
        b = pdivmod(pmul(b, b), m)[1]
        e >>= 1
    return r


def roots_fp(a):
    """All roots in F_p of a (nonzero polynomial), by gcd with x^p - x and random splitting."""
    a = pmonic(a)
    g = pgcd(a, padd(ppowmod([0, 1], P, a), [0, P - 1]))
    out = []
    rng = random.Random(5)

    def split(h):
        if len(h) <= 1:
            return
        if len(h) == 2:
            out.append((-h[0]) % P)
            return
        while True:
            r = rng.randrange(P)
            w = padd(ppowmod([r, 1], (P - 1) // 2, h), [P - 1])
            q = pgcd(h, w)
            if 1 < len(q) < len(h):
                split(q)
                split(pdivmod(h, q)[0])
                return

    split(g)
    return sorted(out)


def interp(xs, ys):
    """Lagrange interpolation over F_p."""
    res = []
    for i, (xi, yi) in enumerate(zip(xs, ys)):
        num, den = [1], 1
        for j, xj in enumerate(xs):
            if j != i:
                num = pmul(num, [-xj % P, 1])
                den = den * (xi - xj) % P
        res = padd(res, pscale(num, yi * pow(den, P - 2, P)))
    return res


# ---------------- linear algebra over F_p ----------------
def rref(Mx, name):
    """Row-reduce; returns (R, pivots); records pivots as divisors."""
    A = [[x % P for x in row] for row in Mx]
    piv = []
    r = 0
    for col in range(len(A[0])):
        pr = next((i for i in range(r, len(A)) if A[i][col]), None)
        if pr is None:
            continue
        A[r], A[pr] = A[pr], A[r]
        iv = inv(A[r][col], name + ' pivot col %d' % col)
        A[r] = [x * iv % P for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][col]:
                k = A[i][col]
                A[i] = [(x - k * y) % P for x, y in zip(A[i], A[r])]
        piv.append(col)
        r += 1
        if r == len(A):
            break
    return A, piv


def solve(Mx, rhs, name):
    n = len(Mx)
    A, piv = rref([list(Mx[i]) + [rhs[i]] for i in range(n)], name)
    assert piv == list(range(n)), name + ' singular'
    return [A[i][n] for i in range(n)]


def det(Mx, name):
    A = [[x % P for x in row] for row in Mx]
    n = len(A)
    dt = 1
    for col in range(n):
        pr = next((i for i in range(col, n) if A[i][col]), None)
        if pr is None:
            return 0
        if pr != col:
            A[col], A[pr] = A[pr], A[col]
            dt = -dt
        dt = dt * A[col][col] % P
        iv = pow(A[col][col], P - 2, P)
        for i in range(col + 1, n):
            k = A[i][col] * iv % P
            A[i] = [(x - k * y) % P for x, y in zip(A[i], A[col])]
    return dt % P


def matmul(A, Bm):
    return [[sum(A[i][k] * Bm[k][j] for k in range(len(Bm))) % P for j in range(len(Bm[0]))] for i in range(len(A))]


def kernel(Mx, name):
    """Basis of the right kernel, identity on the free columns."""
    A, piv = rref(Mx, name)
    n = len(Mx[0])
    free = [j for j in range(n) if j not in piv]
    basis = []
    for fcol in free:
        vct = [0] * n
        vct[fcol] = 1
        for r, pc in enumerate(piv):
            vct[pc] = (-A[r][fcol]) % P
        basis.append(vct)
    return basis, piv


# ---------------- polynomials in t (coefficient lists, index = degree, length 8) ----------------
NT = 8
KC = [0, 1, -27, 225, -825, 1485, -1287, 429]


def tpoly(lst):
    a = [x % P for x in lst] + [0] * (NT - len(lst))
    return a[:NT]


def tadd(*ps):
    return [sum(x) % P for x in zip(*ps)]


def tsc(a, k):
    return [x * k % P for x in a]


def tder(a):
    return tpoly([i * a[i] for i in range(1, NT)])


def tmul_t(a):
    assert a[NT - 1] == 0
    return tpoly([0] + a[:NT - 1])


def tJ(a):
    assert a[NT - 1] == 0
    return tpoly([0] + [a[i] * inv(i + 1, 'const') % P for i in range(NT - 1)])


KP = tpoly(KC)
KD = tder(KP)


def Bp(f, g):
    """B(f,g) = int_0^1 f(t) g(1-t) dt, B(t^i,t^j) = i!j!/(i+j+1)!."""
    s_ = 0
    for i in range(NT):
        if f[i]:
            for j in range(NT):
                if g[j]:
                    s_ += f[i] * g[j] % P * fa(i) * fa(j) % P * inv(fa(i + j + 1), 'const') % P
    return s_ % P


def Dop(z, f):
    """D_z f = (t - z) f' + z f'(0) K'."""
    fp = tder(f)
    return tadd(tmul_t(fp), tsc(fp, -z), tsc(KD, z * fp[0]))


def mom(g):
    """m_j = B(Jg, t^j), j = 1..6."""
    Jg = tJ(g)
    return [Bp(Jg, tpoly([0] * j + [1])) for j in range(1, 7)]


MOM = None  # 6x6 matrix: column i = moments of t^(i+1)


def mom_inv(m):
    return tpoly([0] + solve(MOM, m, 'moment matrix'))


# ---------------- opening tests ----------------
def ia_minors(m):  # m[j] for j = 1..6 (index j)
    e = {j: frac(m[j], j * (j - 1)) for j in range(3, 7)}
    return [(e[3] * e[5] - e[4] ** 2) % P, (e[4] * e[6] - e[5] ** 2) % P, (e[3] * e[6] - e[4] * e[5]) % P]


def iia_hankel(m):
    h = {j: frac(m[j], j) for j in range(2, 7)}
    return det([[h[2 + i + j] for j in range(3)] for i in range(3)], 'hankel')


TAB = {'Ibeta': ([-20, 44, -26, -27, 29], [-87, 125, 116, -188, 32, 2]),
       'IIalpha': ([-675, 1440, -800, -864, 900], [-4725, 7200, 6480, -11160, 2000, 216])}


def readme_ids(state, m):
    a, b, c_, d_, e = (m[j] for j in range(2, 7))
    mon3 = [c_ ** 3, b * c_ * d_, b * b * e, a * d_ * d_, a * c_ * e]
    mon4 = [c_ ** 2 * d_ ** 2, c_ ** 3 * e, b * d_ ** 3, b * c_ * d_ * e, b * b * e * e, a * d_ * d_ * e]
    c3, c4 = TAB[state]
    return [sum(x * y for x, y in zip(c3, mon3)) % P, sum(x * y for x, y in zip(c4, mon4)) % P]


def ibeta_direct(m):
    """Common roots c' != 0 of 2m6 - 6c'm5 + 5c'^2 m4 and the 3x3 minors of the 4x3 matrix
    [m_j, j c'^{j+1}, m_{j+1}] (j = 2..5).  Returns the gcd (with factors c' removed) as a list;
    a constant (length 1) means no solution over the algebraic closure."""
    quad = ptrim([2 * m[6], -6 * m[5], 5 * m[4]])
    rows = [([m[j]], [0] * (j + 1) + [j], [m[j + 1]]) for j in range(2, 6)]
    minors = []
    for drop in range(4):
        rr = [rows[i] for i in range(4) if i != drop]
        # det of 3x3 with polynomial entries
        def e(i, j):
            return rr[i][j]
        dt = []
        for perm, sg in [((0, 1, 2), 1), ((0, 2, 1), -1), ((1, 0, 2), -1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((2, 1, 0), -1)]:
            term = pmul(pmul(e(0, perm[0]), e(1, perm[1])), e(2, perm[2]))
            dt = padd(dt, pscale(term, sg))
        minors.append(dt)
    g = pgcd_all([quad] + minors)
    while len(g) > 1 and g[0] == 0:
        g = g[1:]
    return g, len(ptrim(quad)) - 1


def all_tests(m):
    """Returns dict of test outcomes; True = the state is possible (test passes)."""
    out = {}
    mi = ia_minors(m)
    out['Ialpha'] = (all(x == 0 for x in mi), mi)
    hb = iia_hankel(m)
    ri = readme_ids('IIalpha', m)
    out['IIalpha'] = (hb == 0 and all(x == 0 for x in ri), (hb, ri))
    g, qd = ibeta_direct(m)
    rb = readme_ids('Ibeta', m)
    out['Ibeta'] = (len(g) > 1 and all(x == 0 for x in rb), (len(g) - 1, qd, rb))
    return out


def planted(state, rng):
    """Physical moments m_1..m_6 of a random point of the given state (random scale c', factor mu)."""
    cp = rng.randrange(1, P); mu = rng.randrange(1, P); lam = rng.randrange(1, P)
    if state == 'Ialpha':
        dd = rng.randrange(1, P)
        v = {2: 2 * lam * (1 + dd)}
        v.update({j: lam * j * (j - 1) for j in range(3, 7)})
    elif state == 'IIalpha':
        k = rng.randrange(2, P)
        a = k ** 3 * (6 * k * k - 15 * k + 10)
        v = {j: lam * j * (pow(k, j - 1, P) - a) for j in range(2, 7)}
    else:
        x = rng.randrange(1, P)
        vb = {2: [1, 0]}  # (coefficient of v2, coefficient of lam)
        for j in range(2, 6):
            vb[j + 1] = [x * vb[j][0] % P, (x * vb[j][1] + j) % P]
        LP = (2 * vb[6][0] - 6 * vb[5][0] + 5 * vb[4][0]) % P
        LD = (2 * vb[6][1] - 6 * vb[5][1] + 5 * vb[4][1]) % P
        v = {j: (vb[j][0] * LD - vb[j][1] * LP) % P for j in range(2, 7)}
    m = {j: mu * pow(cp, j, P) * v[j] % P for j in range(2, 7)}
    m[1] = rng.randrange(P)
    return m


# ---------------- the source and the opposite construction ----------------
def source_rows(D0, T0, c, s, beta, dd, n1):
    """Full monomial residual of (D_y+1)(D_z f + s f) - beta f at numeric c."""
    nv = [n1, 2 * (1 + dd), 6, 12, 20, 30]
    m = [pow(c, j + 1, P) * nv[j] % P for j in range(6)]
    f = mom_inv(m)
    y = (1 - c * D0) % P
    z = (1 - c * T0) % P
    u = tadd(Dop(z, f), tsc(f, s))
    R = tadd(Dop(y, u), u, tsc(f, -beta))
    return R, f, u, y, z


def moment_rows(D0, T0, c, s, beta, dd, n1):
    R = source_rows(D0, T0, c, s, beta, dd, n1)[0]
    mr = mom(R)
    return [frac(mr[j], pow(c, j + 1, P)) for j in range(6)]


def affine(fun, nvar, base):
    """Coefficients of an affine function of nvar F_p arguments: fun(x) = A x + b."""
    b = fun(base)
    cols = []
    for i in range(nvar):
        x = list(base); x[i] = (x[i] + 1) % P
        cols.append([(u - w) % P for u, w in zip(fun(x), b)])
    return cols, b


def source_point(D0, T0):
    """Solve rows 6,5 for (s,beta), row 4 for d, row 3 for n1 (rows 3..6 are free of c, derive_a.py),
    then the c-polynomials of the full residual; returns the list of nonzero scales."""
    cc = 7  # any value: rows 3..6 do not depend on c [X, derive_a.py]
    cols, b = affine(lambda x: moment_rows(D0, T0, cc, x[0], x[1], 0, 0)[4:6], 2, [0, 0])
    s, beta = solve([[cols[0][0], cols[1][0]], [cols[0][1], cols[1][1]]], [-b[0], -b[1]], 'rows 5,6 in (s,beta)')
    # check affine assumption at another point
    chk = moment_rows(D0, T0, 11, s, beta, 5, 9)[4:6]
    assert chk == [0, 0]
    cols, b = affine(lambda x: [moment_rows(D0, T0, cc, s, beta, x[0], 0)[3]], 1, [0])
    dd = frac(-b[0], cols[0][0], 'row 4 coefficient of d')
    cols, b = affine(lambda x: [moment_rows(D0, T0, cc, s, beta, dd, x[0])[2]], 1, [0])
    n1 = frac(-b[0], cols[0][0], 'row 3 coefficient of n1')
    assert moment_rows(D0, T0, 13, s, beta, dd, n1)[2:6] == [0, 0, 0, 0]
    # residual polynomials in c (formal degree 8, derive_a.py): interpolate at 12 points, check at 3 more
    RECORD[0] = False
    xs = list(range(2, 14))
    vals = [source_rows(D0, T0, x, s, beta, dd, n1)[0] for x in xs]
    polys = [interp(xs, [v[k] for v in vals]) for k in range(NT)]
    for x in (101, 202, 303):
        v = source_rows(D0, T0, x, s, beta, dd, n1)[0]
        assert all(peval(polys[k], x) == v[k] for k in range(NT))
    RECORD[0] = True
    assert all(len(pl) <= 9 for pl in polys)
    # every coefficient polynomial is formally divisible by c (m_j = c^j n_j, j >= 1); divide once
    assert all(pl == [] or pl[0] == 0 for pl in polys)
    g = pgcd_all([pl[1:] for pl in polys])
    return dict(s=s, beta=beta, d=dd, n1=n1, cpolys=polys, gcd=g)


def plane_basis_coords(basis, piv, h):
    """Coordinates of h in the plane basis (identity on free columns), and the membership residual."""
    n = len(basis[0])
    free = [j for j in range(n) if j not in piv]
    x = [h[fc] for fc in free]
    resid = [(h[j] - sum(x[i] * basis[i][j] for i in range(len(basis)))) % P for j in range(n)]
    return x, resid


def opposite(f, u):
    """Opposite plane Ann_{V_6}(f, u, Jf, Ju) under B, node operator L (row convention), S + I, tau."""
    funcs = [f, u, tJ(f), tJ(u)]
    rows = [[Bp(tpoly([0] * (i + 1) + [1]), a) for i in range(6)] for a in funcs]
    basis6, piv = kernel(rows, 'four-row kernel')
    assert len(basis6) == 2, 'four-row rank is not 4'
    plane = [tpoly([0] + b) for b in basis6]
    src = [f, u]
    H = [[(Bp(tder(v), a) - inv(56, 'const') * tder(v)[0] % P * tder(a)[0]) % P for a in src] for v in plane]
    T0m = [[Bp(tmul_t(tder(v)), a) for a in src] for v in plane]
    dH = det(H, 'H')
    inv(dH, 'det H')
    Hi = [[frac(H[1][1], dH), frac(-H[0][1], dH)], [frac(-H[1][0], dH), frac(H[0][0], dH)]]
    L = matmul(T0m, Hi)

    def coords(h):
        x, resid = plane_basis_coords(basis6, piv, h[1:7])
        assert h[0] == 0 and h[7] == 0
        return x, resid

    def Lapply(xrow):  # element with coordinate row xrow -> coordinates xrow L
        return [sum(xrow[i] * L[i][j] for i in range(2)) % P for j in range(2)]

    def elem(xrow):
        return tadd(tsc(plane[0], xrow[0]), tsc(plane[1], xrow[1]))

    # S d = t d' - (L d)' + (L d)'(0) K'
    Smat = []
    member = []
    for i in range(2):
        e = [1 if k == i else 0 for k in range(2)]
        dv = plane[i]
        Ld = elem(Lapply(e))
        Sd = tadd(tmul_t(tder(dv)), tsc(tder(Ld), -1), tsc(KD, tder(Ld)[0]))
        x, resid = coords(Sd)
        member.append(all(r == 0 for r in resid))
        Smat.append([(x[k] + (1 if k == i else 0)) % P for k in range(2)])  # S + I
    tt = (Smat[0][0] + Smat[1][1]) % P
    LS = matmul(L, Smat)
    bb = (LS[0][0] + LS[1][1]) % P
    tau = det([[(bb * (1 if i == j else 0) - tt * L[i][j]) % P for j in range(2)] for i in range(2)], 'tau')
    return dict(plane=plane, L=L, H=H, S=Smat, t=tt, b=bb, tau=tau, member=member, elem=elem,
                coords=coords, piv=piv)


def eigen_elem(L, mu, elem, name):
    """Left eigenvector (row convention) of L for eigenvalue mu, normalized at its first unit coordinate."""
    A = [[(L[0][0] - mu) % P, (L[0][1]) % P], [(L[1][0]) % P, (L[1][1] - mu) % P]]
    # x A = 0 : columns of A give equations x0*A[0][j] + x1*A[1][j] = 0
    if A[1][0] or A[1][1]:
        j = 0 if A[1][0] else 1
        x = [1, (-A[0][j] * inv(A[1][j], name + ' eigen normalization')) % P]
    else:
        x = [0, 1]
    assert all((x[0] * A[0][j] + x[1] * A[1][j]) % P == 0 for j in range(2))
    g = elem(x)
    # normalize at the t-coefficient (a unit) for display
    gn = tsc(g, inv(g[1], name + ' t-coefficient of eigenline'))
    return gn


def main():
    global MOM
    curve_file, F_file = sys.argv[1], sys.argv[2]
    D0 = int(sys.argv[3]) if len(sys.argv) > 3 else 522782
    MOM = [[0] * 6 for _ in range(6)]
    for i in range(6):
        mi = mom(tpoly([0] * (i + 1) + [1]))
        for j in range(6):
            MOM[j][i] = mi[j]
    print('p =', P, ' D0 =', D0)
    # moment matrix: check entries against i!j!/(i+j+2)!
    for i in range(6):
        for j in range(6):
            assert MOM[j][i] == fa(i + 1) * fa(j + 1) * inv(fa(i + j + 4), 'const') % P
    inv(det(MOM, 'moment matrix'), 'det moment matrix')
    # K facts mod p
    assert peval(ptrim(KC), 1) == 1 and KD[0] == 1
    assert all(Bp(KP, tpoly([0] * j + [1])) == 0 for j in range(1, 7))
    # F
    Fc = [int(l) for l in open(F_file) if l.strip()]
    Fm = ptrim(Fc)
    print('deg F =', len(Fc) - 1, ' deg F mod p =', len(Fm) - 1, ' F(D0) =', peval(Fm, D0),
          ' F\'(D0) =', peval(pderiv(Fm), D0))
    assert len(Fm) == len(Fc) and peval(Fm, D0) == 0 and peval(pderiv(Fm), D0) != 0
    # the fibre of C over D0
    Cco = {}
    for l in open(curve_file):
        if l.strip():
            i, j, co = l.split()
            Cco.setdefault(int(j), []).append((int(i), int(co)))
    degT = max(Cco)
    CT = ptrim([sum(co * pow(D0, i, P) for i, co in Cco.get(j, [])) for j in range(degT + 1)])
    print('C(D0,T): degree', len(CT) - 1, 'of', degT, ' leading coefficient', CT[-1])
    assert len(CT) - 1 == degT
    sqf = pgcd(CT, pderiv(CT))
    print('gcd(C(D0,.), C_T(D0,.)) degree', len(sqf) - 1)
    assert len(sqf) == 1
    roots = roots_fp(CT)
    print('F_p-roots of C(D0,.):', roots)

    # consistency of C with this derivation: off the curve the c-gcd is trivial
    rng = random.Random(17)
    for _ in range(3):
        T1 = rng.randrange(2, P)
        if peval(CT, T1) == 0:
            continue
        RECORD[0] = False
        sp_ = source_point(D0, T1)
        RECORD[0] = True
        print('control: random T =', T1, 'not on C: degree of the gcd of the residual polynomials divided by c =', len(sp_['gcd']) - 1)
        assert len(sp_['gcd']) == 1

    accepted = []
    for T0 in roots:
        DIVS.clear()
        print('\n=== T =', T0, '===')
        guards = {'D': D0, 'T': T0, 'D-1': D0 - 1, 'T-1': T0 - 1, 'D-T': D0 - T0}
        for k_, v_ in guards.items():
            inv(v_, 'guard ' + k_)
        sp_ = source_point(D0, T0)
        print('s =', sp_['s'], ' beta =', sp_['beta'], ' d =', sp_['d'], ' n1 =', sp_['n1'])
        inv(sp_['d'], 'guard d')
        polys = sp_['cpolys']
        print('formal-degree-8 c-coefficients of the residual rows t^1..t^6:',
              [pl[8] if len(pl) == 9 else 0 for pl in polys[1:7]])
        g = sp_['gcd']
        print('gcd of the residual coefficient polynomials divided by c:', g)
        assert len(g) == 2 and g[0] != 0, 'scale gcd not linear with nonzero root'
        c = (-g[0]) % P
        inv(c, 'scale c')
        R, f, u, y, z = source_rows(D0, T0, c, sp_['s'], sp_['beta'], sp_['d'], sp_['n1'])
        assert all(x == 0 for x in R)
        print('c =', c, ' y =', y, ' z =', z, ' source identity (D_y+1)(D_z f + s f) = beta f: holds')
        # source self-control: B(Jf, .) passes the I-alpha test, with n_j/c^j as prescribed
        mf = mom(f)
        mfd = {j: mf[j - 1] for j in range(1, 7)}
        assert all(x == 0 for x in ia_minors(mfd))
        assert all(frac(mfd[j], pow(c, j, P)) == j * (j - 1) % P for j in range(3, 7))
        print('source self-control: m_j(f)/c^j = j(j-1) (j=3..6), I-alpha minors of the source moments all 0')
        op = opposite(f, u)
        print('four-row rank 4; pivots', op['piv'], '; det H =', det(op['H'], 'H'),
              '; S maps the plane into itself:', op['member'])
        print('t = tr(S+I) =', op['t'], ' b = tr(L(S+I)) =', op['b'], ' tau =', op['tau'])
        if op['tau'] != 0:
            print('tau nonzero: this sheet fails the reflected trace')
            continue
        assert all(op['member'])
        accepted.append(T0)
        tt = op['t']
        w = frac(op['b'], tt, 'trace t')
        Y = (op['L'][0][0] + op['L'][1][1] - w) % P
        inv(w - Y, 'w - Y')
        charp = (op['L'][0][0] * op['L'][1][1] - op['L'][0][1] * op['L'][1][0]) % P
        assert (w * Y - charp) % P == 0
        print('eigenvalues: w = b/t =', w, ' Y = tr L - w =', Y, '(distinct; w*Y = det L)')
        for mu in (w, Y):
            for lam_ in (y, z):
                print('  spectral disjointness (1 - %d - %d) =' % (lam_, mu), (1 - lam_ - mu) % P)
        eig = {}
        for mu, name in ((w, 'w'), (Y, 'Y')):
            ge = eigen_elem(op['L'], mu, op['elem'], 'eigen ' + name)
            # direct check: D_mu g lies in the opposite plane (pairings with f, u, Jf, Ju vanish)
            Dg = Dop(mu, ge)
            assert all(Bp(Dg, a) == 0 for a in (f, u, tJ(f), tJ(u)))
            eig[name] = (mu, ge)
        print('both eigenlines verified directly: D_mu g in Ann(f, u, Jf, Ju)')
        for simple, double in (('w', 'Y'), ('Y', 'w')):
            mu_s, g = eig[simple]
            mu_d, e = eig[double]
            # joint moments: a in {f,u}, d in {g, e}: B(a,d), B(ta,d), B(Ja,d)
            joint = [Bp(op_(a), dv) for a in (f, u) for dv in (g, e) for op_ in (lambda q: q, tmul_t, tJ)]
            # opposite scalar identity: (D_{mu_d} + 1) e has zero e-coordinate in the basis (g, e)
            h = tadd(Dop(mu_d, e), e)
            Mge = [[g[k] for k in range(1, 7)], [e[k] for k in range(1, 7)]]
            # solve x0 g + x1 e = h on two independent coordinates
            sub = None
            for i1 in range(6):
                for i2 in range(i1 + 1, 6):
                    dt = (Mge[0][i1] * Mge[1][i2] - Mge[0][i2] * Mge[1][i1]) % P
                    if dt:
                        sub = (i1, i2)
                        break
                if sub:
                    break
            i1, i2 = sub
            x = solve([[Mge[0][i1], Mge[1][i1]], [Mge[0][i2], Mge[1][i2]]], [h[i1 + 1], h[i2 + 1]], 'g,e coordinates')
            resid = [(h[k + 1] - x[0] * Mge[0][k] - x[1] * Mge[1][k]) % P for k in range(6)]
            assert all(r == 0 for r in resid) and h[0] == 0 and h[7] == 0
            scalar_ok = x[1] == 0
            mg = mom(g)
            m = {j: mg[j - 1] for j in range(1, 7)}
            res = all_tests(m)
            print('--- assignment: simple node %s = %d (double %d)' % (simple, mu_s, mu_d))
            print('  g =', g[1:7])
            print('  moments m_1..m_6 =', [m[j] for j in range(1, 7)])
            print('  twelve joint moments all zero:', all(v == 0 for v in joint), ' opposite scalar identity:',
                  'pass' if scalar_ok else 'fail (e-coordinate %d)' % x[1])
            print('  I-alpha: Hankel minors', res['Ialpha'][1], '-> state possible:', res['Ialpha'][0])
            print('  I-beta: direct test gcd degree %d (quadratic degree %d); README identities %s -> possible: %s'
                  % (res['Ibeta'][1][0], res['Ibeta'][1][1], res['Ibeta'][1][2], res['Ibeta'][0]))
            print('  II-alpha: Hankel det %d; README identities %s -> possible: %s'
                  % (res['IIalpha'][1][0], res['IIalpha'][1][1], res['IIalpha'][0]))
            assert not res['Ialpha'][0] and not res['Ibeta'][0] and not res['IIalpha'][0]
            assert all(x_ != 0 for x_ in res['Ialpha'][1])
            assert res['IIalpha'][1][0] != 0 and all(x_ != 0 for x_ in res['IIalpha'][1][1])
            assert all(x_ != 0 for x_ in res['Ibeta'][1][2])
            # leading coefficient of the I-beta quadratic (for the integrality argument)
            print('  5 m_4 =', 5 * m[4] % P)
            if simple == 'w':
                print('  deletion control (no opening tests): plane, joint moments, scalar identity pass:',
                      all(op['member']) and all(v == 0 for v in joint) and scalar_ok)
                assert all(v == 0 for v in joint) and scalar_ok
        print('divisors used on this point (name: residue):')
        seen = set()
        for nm, val in DIVS:
            if nm == 'const' or nm in seen:
                continue
            seen.add(nm)
            print('   ', nm, ':', val)
    print('\nF_p-roots of C(D0,.) with tau = 0:', accepted)
    assert len(accepted) == 1

    # positive controls: planted openings
    RECORD[0] = False
    rng = random.Random(2026)
    for st in ('Ialpha', 'Ibeta', 'IIalpha'):
        for rep in range(5):
            m = planted(st, rng)
            g = mom_inv([m[j] for j in range(1, 7)])  # through the inverse moment map and back
            mg = mom(g)
            m2 = {j: mg[j - 1] for j in range(1, 7)}
            assert m2 == m
            res = all_tests(m2)
            assert res[st][0], (st, res)
            others = [o for o in res if o != st and res[o][0]]
            assert not others, (st, others)
    print('planted controls: 5 random points of each of I-alpha, I-beta, II-alpha accepted by their own test '
          'and rejected by the other two')
    for rep in range(5):
        m = {j: rng.randrange(P) for j in range(1, 7)}
        res = all_tests(m)
        assert not any(r[0] for r in res.values())
    print('random moment vectors: 5 of 5 rejected by all three tests')
    print('ALL CHECKS PASSED')


if __name__ == '__main__':
    main()
