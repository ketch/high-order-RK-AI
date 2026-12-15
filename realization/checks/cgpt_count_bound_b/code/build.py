"""Check B, claim 4: builds the construction of realization/nonlinear/PROOF.md (steps 2-5) literally, as written and
with the triangular-front refinement, over Z/P or over Q. Own code (not derived from realization/nonlinear/build/ or
realization/checks/nonlinear/; no cgpt code).

What is built, following PROOF.md:
  D(1): stage 1 only. D(2): one evaluation stage of order 1 (Lemma 2 with m' = 0).
  D(n), n >= 3: q = floor((n-1)/2), K = n-1. Pool: q+1 stages U = Y(x) (Y the dense output of D(q)). Step 3 in the
  nonlinear sense: layers n' = q+1..h', h' = K + r_K - 1, stage i of layer n' has order min(i,K) and functional
  psi_n' p_i; m' of the first stage of a layer is -(rho + theta eps_f) with eps_f the null row of property (c) at the
  front f = f_{n'-1}; the other m' are -r_{i-1}. theta is chosen after the z's are known as affine functions of theta.
  Free stages and the null rows eps_f:
    written : a free stage (generic m' of order f-1) at every front f = q+1..K; eps_f = (free row) - (older row
              with the same functional).
    refined : free stage only at triangular f with q < f < K ('generic' as in PROOF.md, or 'eval': m' = 0, the
              evaluation stage of cgpt/lower-bound-slack-constructions.md); at non-triangular q < f < K, eps_f is
              computed as a null combination of delta_1 and the T(r_f) rows of the stages i >= f in layers f..f+r_f-1.
  Endpoint (step 5): second system by step 3 in the linear sense, q = 0, K = e, free stages at every front 1..e
  (unchanged in both variants), rho = (row of order e for psi) + generic null row; then the stages of step 5.
Every Lemma 2 call checks z != 0, the node (row sum) and (R1) of the new row; the z's of each layer are checked to be
affine in theta with the slope -phi(x_u)/prod_{v<u}(x_u - x_v) of PROOF.md.
"""
import random
from fractions import Fraction
from math import comb

BIG = 10 ** 9


class Fail(Exception):
    pass


# ----------------------------------------------------------------------------------------------------------- fields
class ModP:
    def __init__(self, P, seed):
        self.P = P
        self.rnd = random.Random(seed)
        self.zero, self.one = 0, 1

    def c(self, a, b=1):           # the element a/b
        return a * pow(b, -1, self.P) % self.P

    def add(self, a, b): return (a + b) % self.P
    def sub(self, a, b): return (a - b) % self.P
    def mul(self, a, b): return a * b % self.P
    def neg(self, a): return (-a) % self.P

    def inv(self, a):
        if a % self.P == 0:
            raise Fail("inverse of 0")
        return pow(a, -1, self.P)

    def isz(self, a): return a % self.P == 0
    def rand(self): return self.rnd.randrange(1, self.P)


class Q:
    def __init__(self, seed, H=20):
        self.rnd = random.Random(seed)
        self.H = H
        self.zero, self.one = Fraction(0), Fraction(1)

    def c(self, a, b=1): return Fraction(a, b)
    def add(self, a, b): return a + b
    def sub(self, a, b): return a - b
    def mul(self, a, b): return a * b
    def neg(self, a): return -a

    def inv(self, a):
        if a == 0:
            raise Fail("inverse of 0")
        return 1 / a

    def isz(self, a): return a == 0

    def rand(self):
        while True:
            a = Fraction(self.rnd.randint(-self.H, self.H), self.rnd.randint(1, self.H))
            if a != 0:
                return a


# --------------------------------------------------------------------------------------------------- linear algebra
def rref(K, M, ncols):
    """in place; returns pivot columns"""
    piv = []
    r = 0
    for col in range(ncols):
        pr = next((i for i in range(r, len(M)) if not K.isz(M[i][col])), None)
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        iv = K.inv(M[r][col])
        M[r] = [K.mul(iv, a) for a in M[r]]
        for i in range(len(M)):
            if i != r and not K.isz(M[i][col]):
                f = M[i][col]
                M[i] = [K.sub(a, K.mul(f, b)) for a, b in zip(M[i], M[r])]
        piv.append(col)
        r += 1
        if r == len(M):
            break
    return piv


def left_solve(K, Fm, t):
    """y with sum_k y_k Fm[k] = t (Fm: R rows of length L); None if impossible. Free variables 0."""
    R, L = len(Fm), len(t)
    M = [[Fm[k][d] for k in range(R)] + [t[d]] for d in range(L)]
    piv = rref(K, M, R + 1)
    if R in piv:
        return None
    y = [K.zero] * R
    for i, col in enumerate(piv):
        y[col] = M[i][R]
    return y


def left_null(K, Fm, L):
    """basis of {y: sum_k y_k Fm[k][:L] = 0}"""
    R = len(Fm)
    M = [[Fm[k][d] for k in range(R)] for d in range(L)]
    piv = rref(K, M, R)
    free = [j for j in range(R) if j not in piv]
    basis = []
    for fj in free:
        y = [K.zero] * R
        y[fj] = K.one
        for i, col in enumerate(piv):
            y[col] = K.neg(M[i][fj])
        basis.append(y)
    return basis


def rank(K, Fm, L):
    M = [list(r[:L]) for r in Fm]
    return len(rref(K, M, L))


# ----------------------------------------------------------------------------------------------------------- helpers
def T(j): return j * (j + 1) // 2


def rr(i):
    j = 0
    while T(j) < i:
        j += 1
    return j


def polymul_lin(K, p, x):
    """p(t) (t - x), coefficient lists"""
    out = [K.zero] * (len(p) + 1)
    for k, a in enumerate(p):
        out[k + 1] = K.add(out[k + 1], a)
        out[k] = K.sub(out[k], K.mul(x, a))
    return out


def peval(K, p, x):
    s = K.zero
    for a in reversed(p):
        s = K.add(K.mul(s, x), a)
    return s


class Method:
    """stages 0..S-1, A rows (lists of length s), nodes c"""

    def __init__(self, K):
        self.K = K
        self.A = [[]]
        self.c = [K.zero]
        self.log = []

    @property
    def S(self): return len(self.c)

    def pad(self, v):
        return v + [self.K.zero] * (self.S - len(v))

    def unit(self, s):
        v = [self.K.zero] * self.S
        v[s] = self.K.one
        return v

    def add_stage(self, arow, x, allow_repeat=False):
        K = self.K
        s = self.S
        arow = self.pad(arow)[:s]
        tot = K.zero
        for a in arow:
            tot = K.add(tot, a)
        assert K.isz(K.sub(tot, x)), "row sum differs from the node"
        if not allow_repeat and any(K.isz(K.sub(x, cu)) for cu in self.c):
            raise Fail("node repeated")
        self.A.append(arow)
        self.c.append(x)
        return s

    def rowmulA(self, m):
        """(m A) as a row over the current stages"""
        K = self.K
        out = [K.zero] * self.S
        for u, mu in enumerate(m):
            if not K.isz(mu):
                for k, a in enumerate(self.A[u]):
                    if not K.isz(a):
                        out[k] = K.add(out[k], K.mul(mu, a))
        return out

    def check_R1(self, r, nu, o):
        """r C^d 1 = nu(t^d), d = 0..o"""
        K = self.K
        r = self.pad(r)
        cur = list(r)
        for d in range(o + 1):
            s = K.zero
            for a in cur:
                s = K.add(s, a)
            assert K.isz(K.sub(s, nu[d])), "R1 fails"
            cur = [K.mul(a, cc) for a, cc in zip(cur, self.c)]


class Rows:
    """rows of one generation: (order, functional list, vector)"""

    def __init__(self, meth):
        self.m = meth
        self.L = []

    def add(self, o, nu, v):
        self.L.append((o, list(nu), list(v)))

    def find(self, j, t, exclude=()):
        """a row of order j with functional t (length j+1): combination of rows of order >= j"""
        K = self.m.K
        cand = [(k, x) for k, x in enumerate(self.L) if x[0] >= j and k not in exclude]
        Fm = [x[1][:j + 1] for _, x in cand]
        y = left_solve(K, Fm, t[:j + 1])
        if y is None:
            raise Fail("functional not available at order %d" % j)
        out = [K.zero] * self.m.S
        for yk, (_, x) in zip(y, cand):
            if not K.isz(yk):
                v = self.m.pad(x[2])
                out = [K.add(a, K.mul(yk, b)) for a, b in zip(out, v)]
        return out

    def generic(self, j):
        """a random combination of all rows of order >= j, with its functional on P_j"""
        K = self.m.K
        out = [K.zero] * self.m.S
        fn = [K.zero] * (j + 1)
        for o, nu, v in self.L:
            if o >= j:
                a = K.rand()
                v = self.m.pad(v)
                out = [K.add(p, K.mul(a, b)) for p, b in zip(out, v)]
                fn = [K.add(p, K.mul(a, b)) for p, b in zip(fn, nu[:j + 1])]
        return out, fn

    def front_ok(self, j):
        K = self.m.K
        Fm = [x[1][:j + 1] for x in self.L if x[0] >= j]
        return rank(K, Fm, j + 1) == j + 1


def lemma2(meth, rows, x, o, nu, mprime):
    """Lemma 2 of PROOF.md: adds the stage, returns (stage index, row r, z)"""
    K = meth.K
    gfun = [K.mul(nu[d + 1], K.c(1, d + 1)) for d in range(o)]           # nu(J t^d)
    g = rows.find(o - 1, gfun) if o >= 1 else [K.zero] * meth.S
    mp = meth.pad(mprime)
    m = [K.zero] * meth.S
    for u, a in enumerate(mp):
        if not K.isz(a):
            d = K.sub(meth.c[u], x)
            if K.isz(d):
                raise Fail("node on the support of m'")
            m[u] = K.mul(a, K.inv(d))
    z = nu[0]
    for a in m:
        z = K.add(z, a)
    if K.isz(z):
        raise Fail("z = 0")
    mA = meth.rowmulA(m)
    iz = K.inv(z)
    arow = [K.mul(iz, K.add(a, b)) for a, b in zip(meth.pad(g), mA)]
    s = meth.add_stage(arow, x)
    r = [K.neg(a) for a in m] + [z]
    meth.check_R1(r, nu, o)
    return s, r, z


def dense_rows(meth, rows, Kp):
    """B_d, d = 0..Kp: rows of order Kp for the coefficient of t^d (dense order Kp+1)"""
    K = meth.K
    B = []
    for d in range(Kp + 1):
        t = [K.zero] * (Kp + 1)
        t[d] = K.one
        B.append(rows.find(Kp, t))
    return B


def Yrow(meth, B, x):
    """row of Y(x) - y0 = sum_d x^{d+1}/(d+1) B_d k"""
    K = meth.K
    out = [K.zero] * meth.S
    xp = x
    for d, b in enumerate(B):
        coef = K.mul(xp, K.c(1, d + 1))
        b = meth.pad(b)
        out = [K.add(a, K.mul(coef, bb)) for a, bb in zip(out, b)]
        xp = K.mul(xp, x)
    return out


def Ydrow(meth, B, x):
    K = meth.K
    out = [K.zero] * meth.S
    xp = K.one
    for b in B:
        b = meth.pad(b)
        out = [K.add(a, K.mul(xp, bb)) for a, bb in zip(out, b)]
        xp = K.mul(xp, x)
    return out


def newnode(meth, used=()):
    K = meth.K
    while True:
        x = K.rand()
        if all(not K.isz(K.sub(x, c)) for c in list(meth.c) + list(used)):
            return x


# -------------------------------------------------------------------------------------------------------- step 3
def pipeline(meth, rows, q, Kp, variant, freekind, eps, stats, linear=False):
    """step 3; rows: rows of the generation with (a) at q; eps: dict front -> null row (contains q if q >= 1)"""
    K = meth.K
    if Kp == q:
        return
    hp = Kp + rr(Kp) - 1

    def front(n):
        return max(q, sum(1 for i in range(1, Kp + 1) if i + rr(i) - 1 <= n))

    nu = [K.rand() for _ in range(hp + 1)]

    def psi(n):
        """psi_n = nu J^{h'-n} on P_n: psi_n(t^d) = nu(t^{d+h'-n}) d!/(d+h'-n)!"""
        k = hp - n
        out = []
        for d in range(n + 1):
            num = 1
            for a in range(d + 1, d + k + 1):
                num *= a
            out.append(K.mul(nu[d + k], K.c(1, num)))
        return out

    f = q
    layer_rows = {}                                   # layer n -> {i: (order, functional, row)}
    for n in range(q + 1, hp + 1):
        ps = psi(n)
        I = list(range(f + 1, n + 1))
        xs = {}
        for i in I:
            xs[i] = newnode(meth, xs.values())
        # p_i = prod_{u=i+1}^n (t - x_u)
        pol = {n: [K.one]}
        for i in range(n - 1, f - 1, -1):
            pol[i] = polymul_lin(K, pol[i + 1], xs[i + 1])
        o_of = {i: min(i, Kp) for i in I}
        nus = {}
        for i in I:
            o = o_of[i]
            nus[i] = [sum_poly(K, ps, pol[i], d) for d in range(o + 1)]
        # functional of m' for the first stage: -psi_n p_f on P_f; rho from the claim at f
        i0 = I[0]
        o0 = o_of[i0]
        assert o0 - 1 == f, (o0, f)
        tf = [sum_poly(K, ps, pol[f], d) for d in range(f + 1)]
        # consistency with Lemma 2: -nu_{i0}((t-x)t^d) = -(nu[d+1] - x nu[d]) must equal -tf[d]
        for d in range(f + 1):
            assert K.isz(K.sub(K.sub(nus[i0][d + 1], K.mul(xs[i0], nus[i0][d])), tf[d]))
        rho = rows.find(f, tf)
        S0 = meth.S
        sidx = {i: S0 + k for k, i in enumerate(I)}
        cext = list(meth.c) + [xs[i] for i in I]
        Stot = S0 + len(I)
        # affine computation of rows and z in theta: r = r0 + theta r1
        if f in eps:
            e1 = meth.pad(eps[f]) + [K.zero] * len(I)
        else:
            assert q == 0 and f == 0 and n == 1, "no null row at front %d" % f
            e1 = [K.zero] * Stot
        prev0 = [K.neg(a) for a in meth.pad(rho)] + [K.zero] * len(I)       # m'_0 = -rho
        prev1 = [K.neg(a) for a in e1]
        zs = {}
        for i in I:
            x = xs[i]
            m0 = [K.zero] * Stot
            m1 = [K.zero] * Stot
            for u in range(Stot):
                if not (K.isz(prev0[u]) and K.isz(prev1[u])):
                    dd = K.sub(cext[u], x)
                    if K.isz(dd):
                        raise Fail("node on the support of m'")
                    iv = K.inv(dd)
                    m0[u] = K.mul(prev0[u], iv)
                    m1[u] = K.mul(prev1[u], iv)
            z0 = nus[i][0]
            z1 = K.zero
            for a, b in zip(m0, m1):
                z0 = K.add(z0, a)
                z1 = K.add(z1, b)
            zs[i] = (z0, z1)
            r0 = [K.neg(a) for a in m0]
            r1 = [K.neg(a) for a in m1]
            r0[sidx[i]] = K.add(r0[sidx[i]], z0)
            r1[sidx[i]] = K.add(r1[sidx[i]], z1)
            prev0 = [K.neg(a) for a in r0]
            prev1 = [K.neg(a) for a in r1]
        if f in eps:
            # PROOF.md: z'_u = -phi(x_u)/prod_{f<v<u}(x_u - x_v), phi(x) = eps (C-x)^{-1} 1
            ep = meth.pad(eps[f])
            for i in I:
                x = xs[i]
                phi = K.zero
                for u, a in enumerate(ep):
                    if not K.isz(a):
                        phi = K.add(phi, K.mul(a, K.inv(K.sub(meth.c[u], x))))
                den = K.one
                for v in I:
                    if v < i:
                        den = K.mul(den, K.sub(x, xs[v]))
                pred = K.neg(K.mul(phi, K.inv(den)))
                assert K.isz(K.sub(pred, zs[i][1])), "slope formula for z' fails"
                if K.isz(zs[i][1]):
                    stats["zero_slope"] += 1
                    raise Fail("phi(x_u) = 0")
            stats["slope_checks"] += len(I)
        # choose theta with all z != 0
        for _ in range(100):
            th = K.rand() if f in eps else K.zero
            if all(not K.isz(K.add(z0, K.mul(th, z1))) for z0, z1 in zs.values()):
                break
        else:
            raise Fail("no theta")
        mprime = [K.neg(K.add(a, K.mul(th, b))) for a, b in zip(meth.pad(rho), meth.pad(eps.get(f, [])))]
        layer_rows[n] = {}
        for i in I:
            o = o_of[i]
            s, r, z = lemma2(meth, rows, xs[i], o, nus[i], mprime)
            assert s == sidx[i]
            assert K.isz(K.sub(z, K.add(zs[i][0], K.mul(th, zs[i][1])))), "z differs from its affine prediction"
            rows.add(o, nus[i], r)
            layer_rows[n][i] = (o, nus[i], r)
            mprime = [K.neg(a) for a in r]
            stats["stages_layers"] += 1
        fn = front(n)
        assert fn in (f, f + 1)
        if fn == f + 1:
            f = fn
            if not rows.front_ok(f):
                raise Fail("front claim (a) fails at %d" % f)
            # the T(r_f) rows of stages i >= f in layers f..n, plus delta_1
            cand = [layer_rows[mm][i] for mm in range(max(f, q + 1), n + 1) if mm in layer_rows
                    for i in layer_rows[mm] if i >= f]
            assert n == f + rr(f) - 1 and len(cand) == T(rr(f)), (n, f, len(cand))
            cand = [(BIG, [K.one] + [K.zero] * (f + 1), meth.unit(0))] + cand
            nb = left_null(K, [x[1][:f + 1] for x in cand], f + 1)
            tri = T(rr(f)) == f
            assert len(nb) == T(rr(f)) - f, ("null space of the T(r_f)+1 rows", f, len(nb), T(rr(f)) - f)
            want_free = (variant == "written") or (q < f < Kp and tri)
            role = "free" if want_free else ("auto" if f < Kp else "final")
            stats["fronts"].append((q, Kp, f, tri, len(nb), role))
            if want_free:
                eps[f] = free_stage(meth, rows, f, freekind if variant != "written" else "generic", stats,
                                    check_b=(variant == "written"))
                stats["free"] += 1
            elif f < Kp:
                assert nb, "no automatic null row at a non-triangular front"
                y = [K.zero] * len(cand)
                for b in nb:
                    a = K.rand()
                    y = [K.add(p, K.mul(a, bb)) for p, bb in zip(y, b)]
                v = [K.zero] * meth.S
                for yk, x in zip(y, cand):
                    if not K.isz(yk):
                        v = [K.add(p, K.mul(yk, bb)) for p, bb in zip(v, meth.pad(x[2]))]
                assert any(not K.isz(a) for a in v), "null row is zero"
                meth.check_R1(v, [K.zero] * (f + 1), f)
                eps[f] = v
    assert f == Kp


def sum_poly(K, ps, pol, d):
    """psi(t^d p) for the polynomial p with coefficients pol"""
    s = K.zero
    for k, a in enumerate(pol):
        if not K.isz(a):
            s = K.add(s, K.mul(a, ps[d + k]))
    return s


def free_stage(meth, rows, f, kind, stats, check_b):
    """free stage of order f; returns the null row eps_f"""
    K = meth.K
    x = newnode(meth)
    if kind == "generic":
        mp, mf = rows.generic(f - 1)
        beta = K.rand()
        nup = [beta]
        for d in range(f):
            nup.append(K.sub(K.mul(x, nup[d]), mf[d]))      # nu'((t-x) t^d) = -m'(t^d)
    elif kind == "eval":
        mp = [K.zero] * meth.S
        beta = K.rand()
        nup = []
        xp = beta
        for d in range(f + 1):
            nup.append(xp)
            xp = K.mul(xp, x)
    else:
        raise ValueError(kind)
    s, r, z = lemma2(meth, rows, x, f, nup, mp)
    if kind == "eval":
        assert all(K.isz(a) for a in r[:-1])
    old = rows.find(f, nup)                 # an older row with the same functional, by (a) at f
    rows.add(f, nup, r)
    eps = [K.sub(a, b) for a, b in zip(meth.pad(r), meth.pad(old))]
    assert not K.isz(eps[s])
    meth.check_R1(eps, [K.zero] * (f + 1), f)
    if check_b:            # property (b): the new row is nonzero at every stage of the generation
        stats["b_checks"] += 1
        if any(K.isz(a) for u, a in enumerate(meth.pad(r)) if u in stats["gen_stages"] or u >= stats["gen_start"]):
            stats["b_fail"] += 1
    return eps


# ------------------------------------------------------------------------------------------------- step 4 and D(n)
def dense(meth, n, variant, freekind, stats):
    """builds dense order n on meth (which has only stage 1); returns B (rows for front n-1)"""
    K = meth.K
    if n == 1:
        return [meth.unit(0)]
    if n == 2:
        rows = Rows(meth)
        rows.add(BIG, [K.one] + [K.zero] * 4, meth.unit(0))
        x = newnode(meth)
        s, r, z = lemma2(meth, rows, x, 1, [K.one, x], [])
        rows.add(1, [K.one, x], r)
        return dense_rows(meth, rows, 1)
    q, Kp = (n - 1) // 2, n - 1
    Bq = dense(meth, q, variant, freekind, stats)
    stats["gens"].append((q, Kp))
    rows = Rows(meth)
    rows.add(BIG, [K.one] + [K.zero] * (2 * n + 5), meth.unit(0))
    stats["gen_start"] = meth.S
    stats["gen_stages"] = {0}
    pool = []
    for _ in range(q + 1):
        x = newnode(meth)
        yr = Yrow(meth, Bq, x)
        s = meth.add_stage(yr, x)
        pool.append(s)
        xp = [K.one]
        for d in range(q):
            xp.append(K.mul(xp[-1], x))
        rows.add(q, xp, meth.unit(s))
    # property (c) at q: the divided difference
    Fm = [x[1][:q + 1] for x in rows.L]
    nb = left_null(K, Fm, q + 1)
    assert len(nb) == 1 and all(not K.isz(a) for a in nb[0])
    eps0 = [K.zero] * meth.S
    for yk, x in zip(nb[0], rows.L):
        eps0 = [K.add(p, K.mul(yk, bb)) for p, bb in zip(eps0, meth.pad(x[2]))]
    eps = {q: eps0}
    pipeline(meth, rows, q, Kp, variant, freekind, eps, stats)
    return dense_rows(meth, rows, Kp)


# ---------------------------------------------------------------------------------------------------- step 5
def linear_system(K, e, seed_stats):
    """step 3 in the linear sense, q = 0, S = {stage 1}, K' = e, free stages at every front (as written)"""
    lm = Method(K)
    rows = Rows(lm)
    rows.add(BIG, [K.one] + [K.zero] * (2 * e + 5), lm.unit(0))
    seed_stats["gen_start"] = 0
    seed_stats["gen_stages"] = {0}
    if e >= 1:
        pipeline(lm, rows, 0, e, "written", "generic", {}, seed_stats, linear=True)
    return lm, rows


def integ01(K, poly):
    s = K.zero
    for k, a in enumerate(poly):
        s = K.add(s, K.mul(a, K.c(1, k + 1)))
    return s


def pmul(K, a, b):
    out = [K.zero] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if not K.isz(x):
            for j, y in enumerate(b):
                out[i + j] = K.add(out[i + j], K.mul(x, y))
    return out


def one_minus_t_pow(K, d):
    return [K.c(comb(d, k) * (-1) ** k) for k in range(d + 1)]


def build_method(p, variant, freekind, K, verbose=False):
    """the whole method of classical order p (step 5 with the dense part of step 4); returns (A, b, stats)"""
    stats = {"gens": [], "free": 0, "fronts": [], "stages_layers": 0, "slope_checks": 0, "zero_slope": 0,
             "b_checks": 0, "b_fail": 0}
    n = (p - 1) // 2
    e = p - n - 2
    meth = Method(K)
    B = dense(meth, n, variant, freekind, stats)
    D = meth.S
    stats["D"] = D
    # second system
    lstats = {"gens": [], "free": 0, "fronts": [], "stages_layers": 0, "slope_checks": 0, "zero_slope": 0,
              "b_checks": 0, "b_fail": 0}
    lm, lrows = linear_system(K, e, lstats)
    n2 = lm.S
    stats["n2"] = n2
    stats["lin_b_fail"] = lstats["b_fail"]
    # nodes of the endpoint
    xs = [K.zero]
    while len(xs) < n + 1:
        x = newnode(meth, xs)
        if any(K.isz(K.sub(x, K.sub(K.one, ct))) for ct in lm.c):
            continue
        xs.append(x)
    for x in xs[1:]:
        meth.add_stage(Yrow(meth, B, x), x)
    idx = [0] + list(range(D, D + n))
    pi = [K.one]
    for x in xs:
        pi = polymul_lin(K, pi, x)
    # psi(t^d) = int pi(t) (1-t)^d
    psi = [integ01(K, pmul(K, pi, one_minus_t_pow(K, d))) for d in range(e + 1)]
    # rows of the linear system of order e: Bt_d and rho
    Bt = dense_rows(lm, lrows, e) if e >= 0 else []
    rho = lrows.find(e, psi)
    cand = [x for x in lrows.L if x[0] >= e]
    nb = left_null(K, [x[1][:e + 1] for x in cand], e + 1)
    for b in nb:
        a = K.rand()
        for yk, x in zip(b, cand):
            if not K.isz(yk):
                rho = [K.add(pp, K.mul(K.mul(a, yk), bb)) for pp, bb in zip(rho, lm.pad(x[2]))]
    if any(K.isz(a) for a in rho):
        raise Fail("rho has a zero entry (H3)")
    # the stages of step 5
    T0 = meth.S
    ext = lambda v: v + [K.zero] * (T0 + n2 - len(v))
    Ftab = []
    for i, x in zip(idx, xs):
        v = [K.neg(a) for a in Ydrow(meth, B, x)]
        v[i] = K.add(v[i], K.one)
        Ftab.append(v)
    # Lagrange basis on xs
    L = []
    for j, xj in enumerate(xs):
        pol = [K.one]
        den = K.one
        for i, xi in enumerate(xs):
            if i != j:
                pol = polymul_lin(K, pol, xi)
                den = K.mul(den, K.sub(xj, xi))
        iv = K.inv(den)
        L.append([K.mul(a, iv) for a in pol])
    # y(J l_j)[a2] = sum_d <(1-t)^d J l_j> Bt_d[n2-1-a2]
    Jl = [[K.zero] + [K.mul(a, K.c(1, k + 1)) for k, a in enumerate(l)] for l in L]
    mom = [[integ01(K, pmul(K, one_minus_t_pow(K, d), Jl[j])) for d in range(e + 1)] for j in range(n + 1)]
    Bt = [lm.pad(b) for b in Bt]
    yJl = [[sum_list(K, [K.mul(mom[j][d], Bt[d][n2 - 1 - a2]) for d in range(e + 1)]) for j in range(n + 1)]
           for a2 in range(n2)]
    At = lm.A
    rho_rev = rho[::-1]
    X2 = [K.sub(K.one, lm.c[n2 - 1 - a2]) for a2 in range(n2)]
    G = []
    for a2 in range(n2):
        x = X2[a2]
        piv = peval(K, pi, x)
        z = K.mul(rho_rev[a2], K.inv(piv))
        w = [K.zero] * T0
        for j in range(n + 1):
            if not K.isz(yJl[a2][j]):
                w = [K.add(a, K.mul(yJl[a2][j], b)) for a, b in zip(w, Ftab[j][:T0])]
        w = ext(w)
        for b in range(a2):
            a2b = At[n2 - 1 - b][n2 - 1 - a2] if n2 - 1 - a2 < len(At[n2 - 1 - b]) else K.zero
            if not K.isz(a2b):
                w = [K.add(a, K.mul(a2b, g)) for a, g in zip(w, G[b])]
        iz = K.inv(z)
        yr = ext(Yrow(meth, B, x))
        arow = [K.add(a, K.mul(iz, b)) for a, b in zip(yr, w)]
        s = meth.add_stage(arow[:meth.S], x, allow_repeat=True)      # step 5 needs no new nodes here
        # G = z (e_s - Y'(x) - F_pi(x))
        v = [K.neg(a) for a in ext(Ydrow(meth, B, x))]
        v[s] = K.add(v[s], K.one)
        for j in range(n + 1):
            lv = peval(K, L[j], x)
            if not K.isz(lv):
                v = [K.sub(a, K.mul(lv, b)) for a, b in zip(v, ext(Ftab[j]))]
        G.append([K.mul(z, a) for a in v])
    bvec = ext(Yrow(meth, B, K.one))
    for j in range(n + 1):
        il = integ01(K, L[j])
        bvec = [K.add(a, K.mul(il, b)) for a, b in zip(bvec, ext(Ftab[j]))]
    for g in G:
        bvec = [K.add(a, b) for a, b in zip(bvec, g)]
    assert meth.S == T0 + n2
    return meth, bvec, stats


def sum_list(K, xs):
    s = K.zero
    for a in xs:
        s = K.add(s, a)
    return s
