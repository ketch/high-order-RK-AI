"""Construction of realization/nonlinear/PROOF.md, steps 2-5, with the triangular-front refinement.

Modified copy (check A of realization/checks/cgpt_count_bound/CLAIM.md) of the independent implementation
realization/checks/nonlinear/build.py of the earlier check. Changes: the parameter mode of the dense part,
  'proof'     : as written in PROOF.md (pool of q+1 evaluations, rho + theta*eps, a free stage at every new front),
  'tri'       : refinement: free stage only at triangular fronts q < f < K, as an evaluation stage (m' = 0);
                at the other fronts f < K the null row eps is taken from the surplus of the 1 + T(r_f) rows;
                no free stage and no eps at the front K,
  'trigen'    : as 'tri', but the free stage has a generic m' (random combination of rows of order f-1),
  'trinofree' : control: as 'tri' without the free stages (eps = None after a triangular front),
  'plain'     : the earlier check's plain construction (no extra pool stage, no free stages, no eps);
and, in every layer that has an eps, the check of the z != 0 argument of PROOF.md step 3: the derivative of z_u
with respect to theta is computed and asserted to equal -phi(x_u)/prod_{v<u}(x_u - x_v) and to be nonzero.
The endpoint (step 5) and its second system are unchanged (as written) for all modes except 'plain'.

Arithmetic: modulo the prime P (int64 arrays), or over Q (arrays of Fractions) after setq().
All stages have the form U_s = y0 + sum a_si k_i; nodes c = A1 are asserted.
"""
import random
from fractions import Fraction
import numpy as np

P = 2147483629          # prime
MOD = True


def setq():
    global MOD
    MOD = False


def setprime():
    global MOD
    MOD = True


def dt():
    return np.int64 if MOD else object


def el(a, b=1):
    return a % P * pow(b, -1, P) % P if MOD else Fraction(a) / b


def inv(a):
    assert a != 0
    return pow(int(a), -1, P) if MOD else 1 / Fraction(a)


def red(a):
    return a % P if MOD else a


def zeros(*s):
    z = np.zeros(s, dtype=dt())
    if not MOD:
        z[...] = Fraction(0)
    return z


def matmul(a, b):
    """a (m x n) times b (n x k), reduced."""
    if not MOD:
        return a.dot(b)
    out = np.zeros((a.shape[0], b.shape[1]), dtype=np.int64)
    for i in range(a.shape[0]):
        nz = np.nonzero(a[i])[0]
        if len(nz):
            out[i] = ((a[i, nz][:, None] * b[nz]) % P).sum(0) % P
    return out


def vecmat(v, b):
    return matmul(v[None, :], b)[0]


def dot(a, b):
    if MOD:
        return int(((a * b) % P).sum() % P)
    return sum((x * y for x, y in zip(a, b)), Fraction(0))


def vinv(a):
    if MOD:
        assert np.all(a % P != 0)
        # pow P-2 by repeated squaring
        r = np.ones_like(a)
        b = a % P
        e = P - 2
        while e:
            if e & 1:
                r = r * b % P
            b = b * b % P
            e >>= 1
        return r
    return np.array([1 / Fraction(x) for x in a], dtype=object)


def rnd(rng):
    """random nonzero field element"""
    if MOD:
        return rng.randrange(1, P)
    return Fraction(rng.choice([-1, 1]) * rng.randint(1, 40), rng.randint(1, 5))


def inverse_pick(F):
    """F (m x k), rank k. Returns X (k x m) with X F = I, using k independent rows. Asserts the rank."""
    m, k = F.shape
    M = F.copy()
    E = zeros(m, m)
    for i in range(m):
        E[i, i] = el(1)
    piv = []
    for col in range(k):
        r = next((i for i in range(m) if i not in piv and M[i, col] != 0), None)
        assert r is not None, "functionals do not span"
        t = inv(M[r, col])
        M[r] = red(M[r] * t)
        E[r] = red(E[r] * t)
        for i in range(m):
            if i != r and M[i, col] != 0:
                t = M[i, col]
                M[i] = red(M[i] - t * M[r])
                E[i] = red(E[i] - t * E[r])
        piv.append(r)
    X = E[piv]
    return X


# ---- polynomials: lists of coefficients, low degree first
def pmul(a, b):
    r = [el(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] = red(r[i + j] + x * y)
    return r


def pder(a):
    return [red(i * a[i]) for i in range(1, len(a))]


def left_kernel(F):
    """F (m x k). Returns a basis (list of vectors of length m) of {v : v F = 0}."""
    m, k = F.shape
    M = F.copy()
    E = zeros(m, m)
    for i in range(m):
        E[i, i] = el(1)
    piv = []
    for col in range(k):
        r = next((i for i in range(m) if i not in piv and M[i, col] != 0), None)
        if r is None:
            continue
        t = inv(M[r, col])
        M[r] = red(M[r] * t)
        E[r] = red(E[r] * t)
        for i in range(m):
            if i != r and M[i, col] != 0:
                t = M[i, col]
                M[i] = red(M[i] - t * M[r])
                E[i] = red(E[i] - t * E[r])
        piv.append(r)
    ker = [E[i] for i in range(m) if i not in piv]
    for i in range(m):
        if i not in piv:
            assert all(x == 0 for x in M[i])
    return ker


def is_tri(f):
    r = 0
    while r * (r + 1) // 2 < f:
        r += 1
    return r * (r + 1) // 2 == f


def ntri(q, K):
    """number of triangular numbers f with q < f < K"""
    return sum(1 for f in range(q + 1, K) if is_tri(f))


def R(i):
    """least r with r(r+1)/2 >= i"""
    r = 0
    while r * (r + 1) // 2 < i:
        r += 1
    return r


def T(m):
    return m * (m + 1) // 2


def Delta(q, K):
    return sum(R(i) for i in range(q + 1, K + 1)) + T(R(K) - 1)


class Tableau:
    def __init__(self, nmax):
        self.A = zeros(nmax, nmax)
        self.c = zeros(nmax)
        self.n = 1              # stage 1: U = y0
        self.nmax = nmax
        self.badv = set()       # stages that must not be used in m' (inaccurate)

    def unit(self, s):
        v = zeros(self.nmax)
        v[s] = el(1)
        return v

    def add(self, row, node):
        s = self.n
        assert all(x == 0 for x in row[s:])
        self.A[s] = row
        self.c[s] = node
        assert red(sum(int(x) if MOD else x for x in row) - node) == 0, "row sum"
        self.n += 1
        return s

    def lemmaA(self, nu, x, g, mp):
        """nu: values on 1..t^j; returns (s, z, r). mp = m' of order j-1."""
        supp = [i for i in range(self.n) if mp[i] != 0]
        assert not (set(supp) & self.badv), "inaccurate stage in m'"
        m = zeros(self.nmax)
        if supp:
            m[supp] = red(mp[supp] * vinv(red(self.c[supp] - x)))
        m1 = red(sum(int(a) if MOD else a for a in m))
        z = red(nu[0] + m1)
        assert z != 0, "z = 0"
        row = red(red(g + vecmat(m, self.A)) * inv(z))
        s = self.add(row, x)
        r = red(-m)
        r[s] = z
        return s, z, r


def pipeline(tab, q, K, rng, start, eps, used, mode='proof', stats=None):
    """Pipeline of Theorem 1 from the front q to the front K.
    start: list of (row, functional on P_q) of order q, the first one is stage 1 (functional f(0)).
    eps: null row of order q or None. mode: see the module docstring.
    Returns B (rows for the coefficients on P_K) and the last free row (nonzero at all stages of the system), eps."""
    assert mode in ('proof', 'tri', 'trigen', 'trinofree', 'plain')
    nmax = tab.nmax
    h = K + R(K) - 1
    nu = [rnd(rng) for _ in range(h + 1)]

    def psi(n, pol, j):
        """values of psi_n*pol on 1..t^j, psi_n = nu J^(h-n)"""
        out = []
        for d in range(j + 1):
            s = el(0)
            for i, a in enumerate(pol):
                if a != 0:
                    v = nu[d + i + h - n]
                    den = 1
                    for u in range(d + i + 1, d + i + h - n + 1):
                        den = den * u % P if MOD else den * u
                    s = red(s + a * red(v * inv(den)))
            out.append(s)
        return out

    def newnode():
        while True:
            x = rnd(rng)
            if x not in used:
                used.add(x)
                return x

    def basis(rows, f):
        F = zeros(len(rows), f + 1)
        for i, (_, fu) in enumerate(rows):
            F[i] = fu[:f + 1]
        X = inverse_pick(F)
        return matmul(X, np.array([r for r, _ in rows], dtype=dt()))

    def fromB(B, fu):
        return vecmat(np.array(fu, dtype=dt()), B)

    def arr(x):
        return np.array(x, dtype=dt())

    delta1 = start[0][0]
    B = basis(start, q)
    f = q
    layers = {}
    # rows that together are nonzero at every stage (property (U))
    cover = [r for r, _ in start]
    zs = []
    for n in range(q + 1, h + 1):
        count = sum(1 for i in range(1, n + 1) if i + R(i) - 1 <= n)
        fn = max(q, count)
        idx = list(range(f + 1, n + 1))
        # nodes first, with eps(C-x)^(-1)1 != 0
        xs = {}
        supp = [i for i in range(nmax) if eps is not None and eps[i] != 0]
        for i in idx:
            x = newnode()
            if eps is not None:
                assert dot(eps[supp], vinv(red(tab.c[supp] - x))) != 0
            xs[i] = x
        pol = {n: [el(1)]}
        for i in range(n, f, -1):
            pol[i - 1] = pmul(pol[i], [red(-xs[i]), el(1)])
        rho = fromB(B, psi(n, pol[f], f))
        dprev = None
        if eps is not None:
            rho = red(rho + rnd(rng) * eps)
            dprev = eps.copy()             # derivative of rho with respect to theta
        prev = rho
        L = {}
        for i in idx:
            o = min(i, K)
            fu = psi(n, pol[i], o)
            # g: functional psi_n p_i J of order o-1
            if i - 1 == f:
                tmp = [red(fu[d + 1] * inv(d + 1)) for d in range(o)]
                g = fromB(B, tmp[:f + 1])
            else:
                g = zeros(nmax)
                qu = pol[i]
                u = 0
                tot = [el(0)] * o
                while qu:
                    n1 = n - 1 - u
                    rest = list(qu)          # expand in the p_{i'} of layer n1, i' >= i-1
                    while rest:
                        d = len(rest) - 1
                        co = rest[-1]
                        if co != 0:
                            i1 = n1 - d
                            assert i1 >= i - 1
                            r1, o1, p1, _ = layers[n1][i1]
                            assert o1 >= o - 1
                            g = red(g + co * r1)
                            for e in range(d + 1):
                                rest[e] = red(rest[e] - co * p1[e])
                        rest.pop()
                    tot = [red(a + b) for a, b in zip(tot, psi(n1, qu, o - 1))]
                    qu = pder(qu)
                    u += 1
                for d in range(o):
                    assert red(tot[d] - fu[d + 1] * inv(d + 1)) == 0
            if dprev is not None:
                # z != 0 argument of PROOF.md step 3: dz/dtheta = -phi(x_u)/prod_{v<u}(x_u-x_v) != 0
                sp = [k for k in range(nmax) if dprev[k] != 0]
                dm = zeros(nmax)
                dm[sp] = red(-dprev[sp] * vinv(red(tab.c[sp] - xs[i])))
                dz = red(sum((int(a) if MOD else a) for a in dm[sp]))
                phi = dot(eps[supp], vinv(red(tab.c[supp] - xs[i])))
                den = el(1)
                for v in idx:
                    if v < i:
                        den = red(den * red(xs[i] - xs[v]))
                assert red(dz + phi * inv(den)) == 0, "slope formula"
                assert dz != 0, "slope 0"
                if stats is not None:
                    stats['slopes'] = stats.get('slopes', 0) + 1
            elif stats is not None and not (q == 0 and n == 1):
                stats['no_eps_layers'] = stats.get('no_eps_layers', 0) + 1
            s, z, r = tab.lemmaA(fu, xs[i], g, red(-prev))
            if dprev is not None:
                dr = red(-dm)
                dr[s] = dz
                dprev = dr
            zs.append(z)
            L[i] = (r, o, pol[i], fu)
            prev = r
        layers[n] = L
        cover.append(prev)
        if fn > f:
            assert fn == f + 1
            f = fn
            rows = [(delta1, [el(1)] + [el(0)] * f)]
            for n1 in layers:
                for i1, (r1, o1, _, fu1) in layers[n1].items():
                    if i1 >= f:
                        assert o1 >= f
                        rows.append((r1, fu1))
            Bnew = basis(rows, f)
            if mode in ('tri', 'trigen', 'trinofree'):
                Fm = zeros(len(rows), f + 1)
                for k1, (_, fu1) in enumerate(rows):
                    Fm[k1] = fu1[:f + 1]
                ker = left_kernel(Fm)
                assert len(rows) == 1 + T(R(f))
                assert len(ker) == len(rows) - (f + 1), "functionals do not span P_f^*"
                if stats is not None:
                    stats.setdefault('fronts', []).append((q, K, f, len(rows), len(ker)))
                if f < K and is_tri(f):
                    assert len(ker) == 0
                    if mode == 'trinofree':
                        eps = None
                    else:
                        x = newnode()
                        if mode == 'tri':
                            mp = zeros(nmax)                 # evaluation stage at x
                            fu = [el(1)]
                            for d in range(f):
                                fu.append(red(fu[d] * x))
                        else:
                            mp = zeros(nmax)                 # generic m' of order f-1
                            for k1 in range(B.shape[0]):
                                mp = red(mp + rnd(rng) * B[k1])
                            if eps is not None:
                                mp = red(mp + rnd(rng) * eps)
                            pw = zeros(nmax)
                            pw[:tab.n] = el(1)
                            mf = []
                            for d in range(f):
                                mf.append(dot(mp, pw))
                                pw = red(pw * tab.c)
                            fu = [rnd(rng)]
                            for d in range(f):
                                fu.append(red(x * fu[d] - mf[d]))
                        g = fromB(B, [red(fu[d + 1] * inv(d + 1)) for d in range(f)])
                        s, z, r = tab.lemmaA(fu, x, g, mp)
                        if mode == 'tri':
                            assert z == el(1)
                        eps = red(r - fromB(Bnew, fu))
                        assert eps[s] != 0
                        if stats is not None:
                            stats['free'] = stats.get('free', 0) + 1
                elif f < K:
                    assert len(ker) > 0
                    co = zeros(len(rows))
                    for v in ker:
                        co = red(co + rnd(rng) * v)
                    eps = vecmat(co, np.array([r1 for r1, _ in rows], dtype=dt()))
                    if stats is not None:
                        stats['surplus'] = stats.get('surplus', 0) + 1
                else:
                    eps = None
                if eps is not None:
                    # eps != 0, functional 0 on P_f computed from the nodes (R1), only accurate stages
                    assert any(x != 0 for x in eps)
                    assert not ({k for k in range(nmax) if eps[k] != 0} & tab.badv)
                    pw = zeros(nmax)
                    pw[:tab.n] = el(1)
                    for d in range(f + 1):
                        assert dot(eps, pw) == 0
                        pw = red(pw * tab.c)
            elif mode == 'proof':
                # free stage of order f, generic m' among the good rows of order f-1
                mp = zeros(nmax)
                for r1 in cover:
                    mp = red(mp + rnd(rng) * r1)
                # functional of m' on P_(f-1): all rows in cover have order >= f-1; computed from (R1)
                pw = zeros(nmax)
                pw[:tab.n] = el(1)
                mf = []
                for d in range(f):
                    mf.append(dot(mp, pw))
                    pw = red(pw * tab.c)
                x = newnode()
                fu = [rnd(rng)]
                for d in range(f):
                    fu.append(red(x * fu[d] - mf[d]))
                g = fromB(B, [red(fu[d + 1] * inv(d + 1)) for d in range(f)])
                s, z, r = tab.lemmaA(fu, x, g, mp)
                eps = red(r - fromB(Bnew, fu))
                assert eps[s] != 0
                cover = [r]
            B = Bnew
    assert f == K
    if stats is not None:
        stats.setdefault('pipelines', []).append((q, K, len(zs)))
    return B, cover, eps


def generation(tab, B, q, K, rng, mode='proof', extra_bad=None, stats=None):
    """Theorem 1: from dense order q (B: k-rows for the coefficients on P_(q-1)) to dense order K+1."""
    proof = mode != 'plain'
    used = {el(0)}
    old = tab.n
    tab.badv = set(range(1, old))
    d1 = tab.unit(0)
    start = [(d1, [el(1)] + [el(0)] * q)]
    for _ in range(q + 1 if proof else q):
        x = rnd(rng)
        while x in used:
            x = rnd(rng)
        used.add(x)
        co = []
        pw = x
        for d in range(q):
            co.append(red(pw * inv(d + 1)))
            pw = red(pw * x)
        s = tab.add(vecmat(np.array(co, dtype=dt()), B), x)
        fu = [el(1)]
        for d in range(q):
            fu.append(red(fu[-1] * x))
        start.append((tab.unit(s), fu))
    eps = None
    if proof:
        idx = [0] + list(range(old, old + q + 1))
        eps = zeros(tab.nmax)
        for a in idx:
            t = el(1)
            for b in idx:
                if b != a:
                    t = red(t * red(tab.c[a] - tab.c[b]))
            eps[a] = inv(t)
    B, cover, eps = pipeline(tab, q, K, rng, start, eps, used, mode, stats)
    return B


def Dcount(n, mode='proof'):
    if n <= 2:
        return n
    K, q = n - 1, (n + 1) // 2 - 1
    extra = {'proof': (q + 1) + (K - q), 'tri': (q + 1) + ntri(q, K), 'trigen': (q + 1) + ntri(q, K),
             'trinofree': q + 1, 'plain': q}[mode]
    return Dcount(q, mode) + Delta(q, K) + extra


def acount(p, mode='proof'):
    n = (p - 1) // 2
    e = p - n - 2
    proof = mode != 'plain'
    return Dcount(n, mode) + n + 1 + (Delta(0, e) if e else 0) + (e if proof else 0)


def dense(n, rng, mode='proof', nmax=None, log=None, stats=None):
    """Theorem 2. Returns tableau and B (rows for the coefficients of y' on P_(n-1))."""
    if nmax is None:
        nmax = Dcount(n, mode)
    if n <= 2:
        tab = Tableau(nmax)
        B = zeros(n, nmax)
        if n == 1:
            B[0, 0] = el(1)
        else:
            x = rnd(rng)
            row = zeros(nmax)
            row[0] = x
            tab.add(row, x)
            B[0, 0] = el(1)
            B[1, 0] = red(-inv(x))
            B[1, 1] = inv(x)
    else:
        q = (n + 1) // 2 - 1
        tab, B = dense(q, rng, mode, nmax, log, stats)
        before = tab.n
        B = generation(tab, B, q, n - 1, rng, mode, stats=stats)
        if log is not None:
            log.append((q, n, tab.n - before, tab.n, B.copy()))
    assert tab.n == Dcount(n, mode)
    return tab, B


def linear_system(e, rng, proof=True):
    """System of ORDINARY.md: pipeline from the front 0. Returns tableau, B, cover, eps."""
    nmax = 1 + (Delta(0, e) if e else 0) + (e if proof else 0)
    tab = Tableau(nmax)
    d1 = tab.unit(0)
    if e == 0:
        return tab, d1[None, :], [d1], None
    B, cover, eps = pipeline(tab, 0, e, rng, [(d1, [el(1)])], None, {el(0), el(1)}, 'proof' if proof else 'plain')
    assert tab.n == nmax
    return tab, B, cover, eps


def endpoint(tab, B, n, e, rng, proof=True, allow_any_e=False):
    """Theorem E with I = 0 and n new nodes. tab has room for n + n2 more stages. Returns weights b."""
    assert allow_any_e or 0 <= e <= n
    N = tab.nmax
    t2, Bt, cover, eps = linear_system(e, rng, proof)
    n2 = t2.n
    used = {red(1 - x) for x in t2.c} | {el(0)}

    def Yrow(x):
        co, pw = [], x
        for d in range(n):
            co.append(red(pw * inv(d + 1)))
            pw = red(pw * x)
        return vecmat(np.array(co, dtype=dt()), B)

    def dYrow(x):
        co, pw = [], el(1)
        for d in range(n):
            co.append(pw)
            pw = red(pw * x)
        return vecmat(np.array(co, dtype=dt()), B)

    xs, st = [el(0)], [0]
    # stages s at which every row in Bt vanishes: (H3), second case, their nodes 1-ct_s must be among the x_i
    zero = [s for s in range(n2) if all(Bt[d, s] == 0 for d in range(e + 1))]
    forced = [] if proof else [red(1 - t2.c[s]) for s in zero]
    assert len(forced) <= n and el(0) not in forced
    for _ in range(n):
        x = forced.pop() if forced else rnd(rng)
        while not (x in [red(1 - t2.c[s]) for s in zero] and not proof) and x in used:
            x = rnd(rng)
        used.add(x)
        xs.append(x)
        st.append(tab.add(Yrow(x), x))
    g = n + 1
    pi = [el(1)]
    for x in xs:
        pi = pmul(pi, [red(-x), el(1)])
    # F_pi: coefficient rows Fp[j], j <= n, over the stages
    V = zeros(g, g)                       # V[i,j] = x_i^j
    for i, x in enumerate(xs):
        w = el(1)
        for j in range(g):
            V[i, j] = w
            w = red(w * x)
    Vi = inverse_pick(V)                  # Vi V = I, so coefficients = Vi * values
    vals = zeros(g, N)
    for i, (x, s) in enumerate(zip(xs, st)):
        vals[i] = red(tab.unit(s) - dYrow(x))
    Fp = matmul(Vi, vals)
    # moments <(1-t)^d t^j> = d! j!/(d+j+1)!
    fac = [1]
    for i in range(1, 4 * (n + e) + 10):
        fac.append(fac[-1] * i)

    def beta(d, j):
        return el(fac[d] * fac[j], fac[d + j + 1])
    # psi(s^d) = <pi(t)(1-t)^d>
    psi = [red(sum(red(a * beta(d, j)) for j, a in enumerate(pi))) for d in range(e + 1)]
    rho = vecmat(np.array(psi, dtype=dt()), Bt)
    if proof:
        # add a generic null row: row nonzero everywhere minus the basis row with the same functional
        if e > 0:
            rr = cover[0]
            pw = zeros(n2) + el(1)
            fu = []
            for d in range(e + 1):
                fu.append(dot(rr, pw))
                pw = red(pw * t2.c)
            null = red(rr - vecmat(np.array(fu, dtype=dt()), Bt))
            rho = red(rho + rnd(rng) * null + rnd(rng) * eps)
    rev = list(range(n2 - 1, -1, -1))
    A2 = t2.A.T[np.ix_(rev, rev)]
    X2 = red(1 - t2.c[rev])
    rhor = rho[rev]
    z = zeros(n2)
    for s in range(n2):
        v = el(0)
        for a in reversed(pi):
            v = red(v * X2[s] + a)
        if proof:
            assert rhor[s] != 0 and v != 0, "rho_s = 0"
        if rhor[s] == 0:
            assert v == 0, "(H3) violated"
            z[s] = el(1)
        else:
            assert v != 0, "(H3) violated"
            z[s] = red(rhor[s] * inv(v))
    # y(J F_pi)_s = sum_d <(1-t)^d J F_pi> (Bt_d)_s reversed; J F_pi = sum_j Fp[j] t^(j+1)/(j+1)
    mom = zeros(e + 1, N)
    for d in range(e + 1):
        co = np.array([red(beta(d, j + 1) * inv(j + 1)) for j in range(g)], dtype=dt())
        mom[d] = vecmat(co, Fp)
    yJF = matmul(Bt[:, rev].T.copy(), mom)          # n2 x N
    G = zeros(n2, N)
    for s in range(n2):
        w = red(yJF[s] + vecmat(A2[s], G))
        row = red(Yrow(X2[s]) + w * inv(z[s]))
        # node: Y(X2) has row sum X2_s; w has row sum 0 since F vanishes for constant f
        k = tab.add(row, X2[s])
        Fx = zeros(N)
        pw = el(1)
        for j in range(g):
            Fx = red(Fx + pw * Fp[j])
            pw = red(pw * X2[s])
        G[s] = red(z[s] * red(tab.unit(k) - dYrow(X2[s]) - Fx))
    b = red(Yrow(el(1)) + vecmat(np.array([inv(j + 1) for j in range(g)], dtype=dt()), Fp)
            + vecmat(np.array([el(1)] * n2, dtype=dt()), G))
    assert tab.n == N
    return b


def method(p, seed=1, mode='proof', log=None, stats=None):
    """Theorem 3: explicit method of classical order p >= 3."""
    rng = random.Random(seed)
    n = (p - 1) // 2
    e = p - n - 2
    N = acount(p, mode)
    tab, B = dense(n, rng, mode, N, log, stats)
    b = endpoint(tab, B, n, e, rng, mode != 'plain')
    return tab.A, tab.c, b, n, e
