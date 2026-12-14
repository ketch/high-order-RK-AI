"""Residual curve R(w,Y) from the exact determinant D(w,Y) = det M(w, yg - Y h), and its exact
Newton-Puiseux expansions at w = 0 and w = 1 (own code).

D(w,Y) is divided exactly by w^a (w-1)^b and by the constant linear factors (den*Y - num)^e of the ten constant
sections (Y = yg(g_c)/h(g_c)); what remains is R(w,Y) of Y-degree 40.

Newton-Puiseux: at a root of R(0,Y) of multiplicity mu, the lower Newton polygon of the translated polynomial on
the points (j, ord_t coeff_j), 0 <= j <= mu, gives edges of slope p/q (gcd 1); substitution t = tau^q,
Y = tau^p (c + Y'), division by tau^(q v_j1 + p j1), translation by a root c of the edge polynomial.
Nonterminal roots must be rational (asserted: fail fast otherwise).  At a simple root (multiplicity one) the
remaining equation has a unit Y-derivative at (0,0) and Newton iteration gives the unique series.
"""
import sys, pickle
from math import gcd
import flint
from kseries import Field, S, INF, QP, Q

ZP = flint.fmpz_poly

h = [1, 3, -4, 7, 13]
yg = [3, -7, 2, 5, -4]
CONST_G = {  # constant sections (side, j): g-shape; from the definitions (checked identically in forms.py)
    ('R', 1): ['1', '0', '0', '0', '0'], ('R', 2): ['0', '1', '0', '0', '0'], ('R', 3): ['0', '0', '1', '0', '0'],
    ('R', 4): ['0', '0', '0', '1', '0'], ('R', 5): ['0', '0', '0', '0', '1'],
    ('L', 1): ['1/42', '-1/3', '4/3', '-2', '1'], ('L', 2): ['1/66', '-8/33', '12/11', '-20/11', '1'],
    ('L', 3): ['1/99', '-2/11', '10/11', '-5/3', '1'], ('L', 4): ['1/143', '-20/143', '10/13', '-20/13', '1'],
    ('L', 5): ['5/1001', '-10/91', '60/91', '-10/7', '1'],
}


def log(*a):
    print(*a, flush=True)


def ordw(p, x):
    """order of fmpz_poly / fmpq_poly p at w = x (x = 0 or 1)."""
    if p.is_zero():
        return INF
    k = 0
    lin = type(p)([-x, 1])
    while True:
        qq, r = divmod(p, lin)
        if not r.is_zero():
            return k
        p = qq
        k += 1


def load_D(fn):
    res = pickle.load(open(fn, 'rb'))
    D = [QP(c) for c in res['det']]
    return D, res


def residual(D):
    """returns R (list of fmpq_poly in w, index = Y power), data dict."""
    info = {}
    a0 = min(ordw(c, 0) for c in D if not c.is_zero())
    a1 = min(ordw(c, 1) for c in D if not c.is_zero())
    info['ord_w0_D'] = a0
    info['ord_w1_D'] = a1
    fac = QP([0, 1]) ** a0 * QP([-1, 1]) ** a1
    R = []
    for c in D:
        qq, r = divmod(c, fac)
        assert r.is_zero()
        R.append(qq)
    # constant factors
    from fractions import Fraction as Fr
    mults = {}
    for key, gs in CONST_G.items():
        g = [Fr(x) for x in gs]
        lam = Fr(sum(a * b for a, b in zip(yg, g))) / Fr(sum(a * b for a, b in zip(h, g)))
        lamq = Q(lam.numerator, lam.denominator)
        e = 0
        while True:
            # synthetic division of sum R_k Y^k by (Y - lam)
            n = len(R) - 1
            qco = [QP(0)] * n
            acc = QP(0)
            for k in range(n, 0, -1):
                acc = acc * lamq + R[k]
                qco[k - 1] = acc
            rem = qco[0] * lamq + R[0]
            if not rem.is_zero():
                break
            R = qco
            e += 1
        mults[key] = (str(lam), e)
    info['const_mult'] = mults
    while R and R[-1].is_zero():
        R.pop()
    info['degY_R'] = len(R) - 1
    # make primitive integer
    den = 1
    for c in R:
        den = den * c.denom() // gcd(den, int(c.denom()))
    Rz = [ZP([int(x * den) for x in c.coeffs()]) if not c.is_zero() else ZP(0) for c in R]
    cont = 0
    for c in Rz:
        for x in c.coeffs():
            cont = gcd(cont, int(x))
    Rz = [ZP([int(x) // cont for x in c.coeffs()]) if not c.is_zero() else ZP(0) for c in Rz]
    # content in w
    g = Rz[0]
    for c in Rz[1:]:
        g = g.gcd(c)
    info['w_content_degree'] = g.degree()
    info['degw_R'] = max(c.degree() for c in Rz)
    return Rz, info


# ---------- Newton-Puiseux ----------

def qcoeffs(p):
    return [Q(x) for x in p.coeffs()]


def pval_q(p):
    if p.is_zero():
        return INF
    for j, c in enumerate(p.coeffs()):
        if c != 0:
            return j


def taylor_shift_Q(G, r):
    """G(Y) -> G(Y + r), coefficients fmpq_poly (in t), r rational."""
    G = list(G)
    n = len(G) - 1
    for i in range(n):
        for j in range(n - 1, i - 1, -1):
            G[j] = G[j] + G[j + 1] * r
    return G


def taylor_shift_S(G, c):
    """G(Y) -> G(Y + c), coefficients S series, c field element (list)."""
    G = list(G)
    n = len(G) - 1
    K = G[0].K
    cc = S.const(K, c)
    for i in range(n):
        for j in range(n - 1, i - 1, -1):
            G[j] = G[j] + G[j + 1] * cc
    return G


def subs_t(p, q):
    cs = p.coeffs()
    if not cs:
        return QP(0)
    nc = [Q(0)] * (q * (len(cs) - 1) + 1)
    for j, x in enumerate(cs):
        nc[q * j] = Q(x)
    return QP(nc)


def transform_Q(G, p, q, c0):
    """G_j(t) -> tau^(-c0) G_j(tau^q) tau^(p j)."""
    out = []
    for j, Gj in enumerate(G):
        if Gj.is_zero():
            out.append(QP(0))
            continue
        cs = [Q(0)] * (p * j) + qcoeffs(subs_t(Gj, q))
        assert all(x == 0 for x in cs[:c0]), 'transform: not divisible'
        out.append(QP(cs[c0:]))
    return out


def lower_hull(pts):
    """pts: list of (j, v) with finite v, sorted by j; returns vertices of the lower convex hull."""
    hull = []
    for P in pts:
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            # keep if P is strictly above-left turn
            if (y2 - y1) * (P[0] - x1) >= (P[1] - y1) * (x2 - x1):
                hull.pop()
            else:
                break
        hull.append(P)
    return hull


def trunc_q(p, N):
    """G mod tau^N: the lifted series mod tau^N depends only on this (unit derivative; Y-translation and
    the final lift do not mix tau-orders)."""
    return p.truncate(N) if p.length() > N else p


def to_S(G, K):
    return [S(K, [Gj] + [QP(0)] * (K.d - 1)) for Gj in G]


def eval_G(G, y, N):
    """G(tau, y) mod tau^N with G list of S (exact) and y an S series."""
    acc = G[-1].trunc(N)
    for j in range(len(G) - 2, -1, -1):
        acc = (acc * y).trunc(N) + G[j].trunc(N)
    return acc


def deriv_G(G):
    return [G[j].scalar(j) for j in range(1, len(G))]


def newton_lift(G, K, N):
    """unique y(tau) in K[[tau]] with y(0) = 0, G(tau, y) = 0, given G(0,0)=0, G_Y(0,0) unit."""
    assert G[0].val() >= 1
    dG = deriv_G(G)
    assert dG[0].val() == 0, 'not a simple root'
    y = S.zero(K, 1)
    prec = 1
    while prec < N:
        prec = min(2 * prec, N)
        y = S(K, y.c, prec)
        num = eval_G(G, y, prec)
        den = eval_G(dG, y, prec)
        y = (y - (num * den.inv(prec)).trunc(prec)).trunc(prec)
    assert eval_G(G, y, N).val() >= N
    return y


def puiseux_at(R, x0, Nlift, logname):
    """R: list of fmpz_poly in w.  Expansion at w = x0 (0 or 1): t = w - x0.  Returns branch records."""
    if x0 == 0:
        G0 = [QP(c) for c in R]
    else:
        G0 = [QP(c(ZP([1, 1]))) for c in R]
    lc0 = G0[-1].coeffs()[0] if not G0[-1].is_zero() else 0
    log(f'[{logname}] leading Y-coefficient of R at the point: {"nonzero" if lc0 != 0 else "ZERO"}')
    assert lc0 != 0
    R0 = QP([p.coeffs()[0] if not p.is_zero() else 0 for p in G0])
    cont, facs = R0.factor()
    branches = []
    total = 0
    for phi, mu in facs:
        log(f'[{logname}] factor of R(x0,Y): degree {phi.degree()} multiplicity {mu}: {phi}')
        if phi.degree() == 1:
            cs = phi.coeffs()
            r = -Q(cs[0]) / Q(cs[1])
            G1 = taylor_shift_Q(G0, r)
            hist = [('root', str(r), mu)]
            total += cluster(G1, mu, hist, branches, Nlift, logname)
        else:
            assert mu == 1, 'nonterminal algebraic root at the first level (not implemented: fail fast)'
            K = Field(phi)
            GS = to_S([trunc_q(x, Nlift) for x in G0], K)
            a = K.elem(QP([0, 1]))
            G1 = taylor_shift_S(GS, a)
            hist = [('root-alg', str(phi), mu)]
            branches.append({'hist': hist, 'steps': [], 'E': 1, 'field': [str(x) for x in phi.coeffs()],
                             'd': K.d, 'Gfin': G1, 'Nlift': Nlift, 'K': K, 'r0': None, 'alg_r0': True})
            total += K.d
    log(f'[{logname}] total sheets accounted for: {total}')
    return branches, total


def cluster(G, mu, hist, branches, Nlift, logname, steps=None, E=1):
    steps = steps or []
    if mu == 1:
        K = Field(QP([0, 1]))
        branches.append({'hist': hist, 'steps': steps, 'E': E, 'field': ['0', '1'], 'd': 1,
                         'Gfin': to_S([trunc_q(x, Nlift) for x in G], K), 'Nlift': Nlift, 'K': K,
                         'r0': hist[0][1], 'alg_r0': False})
        log(f'[{logname}]   terminal rational simple root, path {hist}')
        return 1
    v = [pval_q(G[j]) for j in range(mu + 1)]
    assert v[mu] == 0 and all(v[j] >= 1 for j in range(mu)), ('cluster precondition', v)
    pts = [(j, v[j]) for j in range(mu + 1) if v[j] < INF]
    assert pts[0][0] == 0, 'Y divides G: a constant sheet (fail fast)'
    hull = lower_hull(pts)
    count = 0
    for (j1, v1), (j2, v2) in zip(hull[:-1], hull[1:]):
        num, den = v1 - v2, j2 - j1
        g = gcd(num, den)
        p, q = num // g, den // g
        c0 = q * v1 + p * j1
        edge = [Q(0)] * (j2 - j1 + 1)
        for j in range(j1, j2 + 1):
            if v[j] < INF and q * v[j] + p * j == c0:
                edge[j - j1] = Q(G[j].coeffs()[v[j]])
        E_poly = QP(edge)
        cont, efacs = E_poly.factor()
        Gt = transform_Q(G, p, q, c0)
        for chi, nu in efacs:
            if chi.degree() == 1 and chi.coeffs()[0] == 0:
                continue  # c = 0 is not a root of the edge polynomial (j1 coefficient nonzero)
            if chi.degree() == 1:
                cs = chi.coeffs()
                c = -Q(cs[0]) / Q(cs[1])
                G2 = taylor_shift_Q(Gt, c)
                h2 = hist + [('edge', f'{p}/{q}', str(c), nu)]
                count += cluster(G2, nu, h2, branches, Nlift, logname, steps + [(p, q, ('Q', str(c)))], E * q)
            else:
                assert nu == 1, f'nonterminal algebraic edge root: {chi} mult {nu} (fail fast)'
                K = Field(chi)
                GS = to_S([trunc_q(x, Nlift) for x in Gt], K)
                a = K.elem(QP([0, 1]))
                G2 = taylor_shift_S(GS, a)
                h2 = hist + [('edge', f'{p}/{q}', str(chi), nu)]
                branches.append({'hist': h2, 'steps': steps + [(p, q, ('K', None))], 'E': E * q,
                                 'field': [str(x) for x in chi.coeffs()], 'd': K.d, 'Gfin': G2, 'Nlift': Nlift,
                                 'K': K, 'r0': hist[0][1], 'alg_r0': False})
                log(f'[{logname}]   terminal branch: path {h2}, field degree {K.d}, e = {E * q}')
                count += K.d
    assert count == mu, ('sheet count mismatch in cluster', count, mu, hist)
    return count


def parseQ(s):
    return Q(*map(int, s.split('/'))) if '/' in s else Q(int(s))


def assemble_Y(br):
    """Y(tau) as an S series over the branch field: Y = r0 + tau^{p1 Q2}(c1 + tau^{p2 Q3}(c2 + ... + y_tail))."""
    K = br['K']
    if 'y_tail' not in br:
        br['y_tail'] = newton_lift(br['Gfin'], K, br['Nlift'])
    y = br['y_tail']
    steps = br['steps']
    qs = [st[1] for st in steps]
    for k in range(len(steps) - 1, -1, -1):
        p, q, (kind, cval) = steps[k]
        Qrest = 1
        for qq in qs[k + 1:]:
            Qrest *= qq
        if kind == 'Q':
            cel = [parseQ(cval)] + [Q(0)] * (K.d - 1)
        else:
            cel = K.elem(QP([0, 1]))
        y = (S.const(K, cel) + y).shift(p * Qrest)
    if br['alg_r0']:
        r0 = K.elem(QP([0, 1]))
    else:
        r0 = [parseQ(br['r0'])] + [Q(0)] * (K.d - 1)
    return S.const(K, r0) + y


if __name__ == '__main__':
    D, res = load_D(sys.argv[1])
    R, info = residual(D)
    log('residual data:', info)
    lcR = R[-1]
    log('lc_Y R: degree', lcR.degree(), ' ord at 0:', ordw(lcR, 0), ' ord at 1:', ordw(lcR, 1))
    # H_g from the top coefficient of D (= det M(w,h))
    top = D[-1]
    log('det M(w,h): degree', top.degree(), 'ord_0', ordw(top, 0), 'ord_1', ordw(top, 1))
    Nlift = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    out = {'R': [[int(x) for x in c.coeffs()] for c in R], 'info': info}
    for x0 in (0, 1):
        brs, tot = puiseux_at(R, x0, Nlift, f'w={x0}')
        assert tot == 40
        out[x0] = [{k: v for k, v in b.items() if k not in ('K', 'y_tail', 'Gfin')} for b in brs]
    pickle.dump(out, open(sys.argv[2], 'wb'))
    log('written', sys.argv[2])
