"""Check A of cgpt/order60, phase 2: the preparations, the realization of all stages and the endpoint
(Theorem E), carried out in a ring that receives the exact rational data by a ring homomorphism.

  python3 ring60.py ENGINES choose OUT_PREFIX                 F_P0, P0 = 1000000007: makes the pivot choices
                                                              (as the claim does) and saves them to OUT_PREFIX.choices
  python3 ring60.py ENGINES modp P CHOICES OUT_PREFIX         F_P with the recorded choices
  python3 ring60.py ENGINES arb PREC CHOICES DECIMALS OUT_PREFIX   balls at PREC bits; compares the decimals

ENGINES is phase 1's engines60.pkl (exact data of the three stage engines, from build60.py).

Why rings.  The construction is defined over Q.  Its preparations solve square systems whose entries come
from earlier preparations, and the exact heights triple with each one (2.1e5, 6.2e5, 1.9e6 bits for the first
three; 26 preparations in all), so exact arithmetic is out of reach.  Instead:
 - modulo a prime p: if every division and every matrix inversion of the computation succeeds modulo p (all
   divisors are units), then by induction every exact quantity lies in Z_(p) and the computation modulo p is
   its image under Z_(p) -> F_p.  In particular each inverted matrix is invertible over Q (its determinant
   is nonzero modulo p, hence nonzero), each z_i is nonzero over Q, and the reduced tableau is the reduction
   of the exact rational tableau;
 - in ball arithmetic: rigorous enclosures of the exact quantities; an entry computed as the exact zero ball
   is exactly zero (used for the zero entries that Lemma A and H3 require), a ball without 0 is nonzero.
The predecessor identities of each preparation hold over Q by construction (the weights solve a square
system containing every residual equation, see the README of the claim and NOTES.md); they are rechecked
modulo p (exact equality there) and in balls (enclosures contain 0).
"""
import pickle
import sys
import time
from math import factorial

from flint import fmpq, arb, arb_mat, nmod_mat, ctx

T0 = time.time()
P0 = 1000000007
D = fmpq(23, 25)
STAT = {"inverses": 0, "inverse_sizes": [], "zero_checks": 0, "zero_failures": 0, "identity_checks": 0}


def log(*a):
    print(f"[{time.time() - T0:8.1f}s]", *a, flush=True)


# ---------------------------------------------------------------- rings

class Fp:
    def __init__(self, p):
        self.p = p

    def conv(self, q):
        q = q if isinstance(q, fmpq) else fmpq(q)
        d = int(q.denominator) % self.p
        assert d, "denominator divisible by p"
        return int(q.numerator) % self.p * pow(d, -1, self.p) % self.p

    def inv(self, x):
        assert x % self.p, "division by zero modulo p"
        return pow(x, -1, self.p)

    def norm(self, x): return x % self.p
    def is_zero(self, x): return x % self.p == 0           # necessary condition only
    def proved_zero(self, x): return None                   # cannot prove zero modulo p
    def nonzero(self, x): return x % self.p != 0            # a proof of x != 0 over Q
    def eq(self, x, y): return (x - y) % self.p == 0

    def matinv(self, M):
        n = len(M)
        X = nmod_mat([[v % self.p for v in r] for r in M], self.p)
        STAT["inverses"] += 1; STAT["inverse_sizes"].append(n)
        Y = X.inv()                                         # raises if singular modulo p
        return [[int(Y[i, j]) for j in range(n)] for i in range(n)]


class Ball:
    def conv(self, q):
        return arb(q if isinstance(q, fmpq) else fmpq(q))

    def inv(self, x):
        assert not x.contains(0), "division by a ball containing 0"
        return 1 / x

    def norm(self, x): return x
    def is_zero(self, x): return x.is_zero()
    def proved_zero(self, x): return x.is_zero()
    def nonzero(self, x): return not x.contains(0)
    def eq(self, x, y): return (x - y).contains(0)

    def matinv(self, M):
        n = len(M)
        STAT["inverses"] += 1; STAT["inverse_sizes"].append(n)
        Y = arb_mat(M).inv()                                # raises unless invertibility is certified
        return [[Y[i, j] for j in range(n)] for i in range(n)]


class QQ:
    """Exact rational arithmetic (used only for the lower predictor, to measure the growth of the heights)."""
    def conv(self, q): return q if isinstance(q, fmpq) else fmpq(q)
    def inv(self, x):
        assert x != 0
        return 1 / x
    def norm(self, x): return x
    def is_zero(self, x): return x == 0
    def proved_zero(self, x): return x == 0
    def nonzero(self, x): return x != 0
    def eq(self, x, y): return x == y

    def matinv(self, M):
        from flint import fmpq_mat
        STAT["inverses"] += 1; STAT["inverse_sizes"].append(len(M))
        X = fmpq_mat(M)
        assert X.det() != 0
        return X.inv().tolist()


def pivot_cols_modp(M, p):
    """Pivot columns of the reduced row echelon form modulo p (greedy independent columns)."""
    M = [[v % p for v in r] for r in M]
    if not M:
        return []
    piv, r = [], 0
    for c in range(len(M[0])):
        k = next((i for i in range(r, len(M)) if M[i][c]), None)
        if k is None:
            continue
        M[r], M[k] = M[k], M[r]
        inv = pow(M[r][c], -1, p)
        M[r] = [v * inv % p for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        piv.append(c)
        r += 1
        if r == len(M):
            break
    return piv


class Choices:
    def __init__(self, R, saved=None):
        self.R, self.saved, self.log, self.k = R, saved, [], 0

    def pick(self, kind, M):
        if self.saved is None:
            assert isinstance(self.R, Fp) and self.R.p == P0
            out = pivot_cols_modp(M, P0)
        else:
            k2, shape, out = self.saved[self.k]
            assert k2 == kind and shape == (len(M), len(M[0]) if M else 0), ("choice replay out of step", self.k)
        self.log.append((kind, (len(M), len(M[0]) if M else 0), out))
        self.k += 1
        return out


# ---------------------------------------------------------------- realization (Lemma A, normalized coordinates)

class Store:
    def __init__(self, R):
        self.R = R
        self.nodes, self.A, self.r, self.z = [fmpq(0)], [[]], [[R.conv(1)]], [R.conv(1)]

    def combo(self, w, n):
        R = self.R
        out = [R.conv(0)] * n
        for j, c in w:
            for l, t in enumerate(self.r[j][:n]):
                out[l] = out[l] + c * t
        return [R.norm(t) for t in out]

    def check_zero(self, t, what):
        STAT["zero_checks"] += 1
        ok = self.R.is_zero(t) if self.R.proved_zero(t) is None else self.R.proved_zero(t)
        if not ok:
            STAT["zero_failures"] += 1
            raise AssertionError(what)

    def add(self, x, f0, g, m, must_vanish=()):
        R = self.R
        i = len(self.nodes)
        G = self.combo(g, i)
        Mp = self.combo(m, i)
        for l in must_vanish:
            self.check_zero(Mp[l], ("support", i, l))
        mm = []
        for l in range(i):
            if self.nodes[l] == x:
                self.check_zero(Mp[l], ("coincident node", i, l))
                mm.append(R.conv(0))
            else:
                mm.append(R.norm(Mp[l] * R.inv(R.conv(x - self.nodes[l]))))
        z = R.norm(f0 + sum(mm, R.conv(0)))
        assert R.nonzero(z), ("z not certified nonzero", i)
        a = G[:]
        for l in range(i):
            if not R.is_zero(mm[l]):
                for q, t in enumerate(self.A[l]):
                    a[q] = a[q] + mm[l] * t
        iz = R.inv(z)
        a = [R.norm(t * iz) for t in a]
        assert R.eq(sum(a, R.conv(0)), R.conv(x)), ("row sum", i)
        self.nodes.append(x); self.A.append(a); self.z.append(z)
        self.r.append([R.norm(-t) for t in mm] + [z])
        return i


def realize_engine(st, e, begin, end, R):
    for i in range(begin, end):
        assert len(st.nodes) == i
        g = [(j, R.conv(c)) for j, c in e["g"][i]]
        m = [(j, R.conv(c)) for j, c in e["m"][i]]
        vanish = [] if e["linear"] else [l for l in range(i) if e["val"][l] < e["val"][i]]
        st.add(fmpq(e["nodes"][i]), R.conv(e["fun"][i][0]), g, m, vanish)


def Ji(R, f):
    return [R.norm(f[i + 1] * R.conv(fmpq(1, i + 1))) for i in range(len(f) - 1)]


def mult(R, f, x):
    xr = R.conv(x)
    return [R.norm(f[i + 1] - xr * f[i]) for i in range(len(f) - 1)]


def ev(x, k):
    return [x ** i for i in range(k + 1)]


def Jiq(f):
    return [f[i + 1] / (i + 1) for i in range(len(f) - 1)]


def multq(f, x):
    return [f[i + 1] - x * f[i] for i in range(len(f) - 1)]


class Realizer:
    def __init__(self, e, st, K, vmin, R, ch):
        self.st, self.K, self.R, self.ch, self.linear = st, K, R, ch, e["linear"]
        self.rows, self.deg, self.val = {}, {}, {}
        for j in range(len(e["nodes"])):
            if e["deg"][j] >= K - 1:
                assert e["val"][j] >= vmin
                self.rows[j] = [R.conv(t) for t in e["fun"][j][:min(K, e["deg"][j]) + 1]]
                self.deg[j] = e["deg"][j]
                self.val[j] = e["val"][j]
        self.allval = list(e["val"])
        self.forbidden = [j for j, v in enumerate(e["val"]) if v < vmin]
        self.evals = {}

    def basis(self, grade):
        ids = [j for j in self.rows if self.deg[j] >= grade]
        S = [self.rows[j][:grade + 1] for j in ids]
        picks = self.ch.pick("rows", [list(c) for c in zip(*S)])
        L = [S[i] for i in picks]
        cols = self.ch.pick("cols", L)
        inv = self.R.matinv([[r[c] for c in cols] for r in L])
        return [ids[i] for i in picks], L, cols, inv

    def append(self, x, k, f, g, m):
        R = self.R
        v = min([k + 1] + [self.val[j] for j, _ in m])
        if not self.linear:
            assert 2 * v >= k + 1 and v <= k + 1
        vanish = sorted(set(self.forbidden) | ({l for l in range(len(self.allval)) if self.allval[l] < v}
                                              if not self.linear else set()))
        i = self.st.add(x, f[0], g, m, vanish)
        for w, target in [(g, Ji(R, f)), (m, mult(R, f, x))]:
            for j, _ in w:
                assert j in self.rows and self.deg[j] >= k - 1
            for h in range(k):
                STAT["identity_checks"] += 1
                assert R.eq(sum((c * self.rows[j][h] for j, c in w), R.conv(0)), target[h]), ("identity", i, h)
        for j, _ in m:
            assert self.val[j] >= v
        self.rows[i] = list(f)
        self.deg[i] = k
        self.val[i] = v
        self.allval.append(v)
        return i

    def prep(self, x, T):
        R = self.R
        k = self.K
        ids, L, cols, inv = self.basis(k - 1)
        q = len(T)
        G = [Ji(R, t) for t in T]
        M = [mult(R, t, x) for t in T]
        nc = len(cols)

        def project(V):
            return [[R.norm(sum((v[cols[a]] * inv[a][b] for a in range(nc)), R.conv(0))) for b in range(nc)] for v in V]
        wg, wm = project(G), project(M)
        free = [j for j in range(k) if j not in cols]
        weights = [R.conv(1)] + [R.conv(0)] * (q - 1)
        if free:
            def resid(V, w):
                return [[R.norm(V[t][c] - sum((w[t][a] * L[a][c] for a in range(nc)), R.conv(0))) for c in free]
                        for t in range(q)]
            E, F = resid(G, wg), resid(M, wm)
            C = [list(col) for col in zip(*[e + f for e, f in zip(E, F)])]
            height = 2 * len(free)
            picks = [j + 1 for j in self.ch.pick("trial", [row[1:] for row in C])]
            assert len(picks) == height, (k, q, len(free), len(picks))
            Ci = R.matinv([[row[j] for j in picks] for row in C])
            for a, j in enumerate(picks):
                weights[j] = R.norm(-sum((Ci[a][b] * C[b][0] for b in range(height)), R.conv(0)))
        f = [R.norm(sum((weights[t] * T[t][c] for t in range(q)), R.conv(0))) for c in range(k + 1)]

        def sparse(w):
            out = []
            for a, j in enumerate(ids):
                c = R.norm(sum((weights[t] * w[t][a] for t in range(q)), R.conv(0)))
                if not (R.proved_zero(c) if isinstance(R, Ball) else c == 0):
                    out.append((j, c))
            return out
        return self.append(x, k, f, sparse(wg), sparse(wm)), weights

    def finish_predict(self, ys, nodes):
        R, k = self.R, self.K
        m = len(ys)
        ints = [[R.conv(t) for t in Jiq(ev(y, k + 1))] for y in ys]
        es = [[R.conv(t) for t in ev(y, k)] for y in ys]
        preps, it = {}, iter(nodes)
        for j in reversed(range(m)):
            preps[j] = self.prep(next(it), [ints[j]] + ints[:j] + es[:j])
        introws = []
        for j, y in enumerate(ys):
            pre, w = preps[j]
            g = {pre: R.conv(1)}
            for h in range(j):
                for a, v in introws[h].items():
                    g[a] = R.norm(g.get(a, R.conv(0)) - w[1 + h] * v)
                a = self.evals[ys[h]]
                g[a] = R.norm(g.get(a, R.conv(0)) - w[1 + j + h])
            introws.append(g)
            self.evals[y] = self.append(y, k + 1, [R.conv(t) for t in ev(y, k + 1)], list(g.items()), [])
        ids, L, cols, inv = self.basis(k)
        assert len(ids) == k + 1

    def dense(self):
        R = self.R
        ids, L, cols, inv = self.basis(self.K)
        assert cols == list(range(self.K + 1))
        n = len(self.st.nodes)
        raw = [self.st.r[j] + [R.conv(0)] * (n - len(self.st.r[j])) for j in ids]
        H = [[R.norm(sum((inv[d][a] * raw[a][l] for a in range(len(ids))), R.conv(0))) for l in range(n)]
             for d in range(self.K + 1)]
        return H, ids


# ---------------------------------------------------------------- the whole construction in R

def terminal(marks, d, high):
    W = [fmpq(1)]
    for x in marks:
        nw = [fmpq(0)] * (len(W) + 1)
        for j, b in enumerate(W):
            nw[j] += b * (1 - x)
            nw[j + 1] -= b
        W = nw
    return [sum((W[j] / (i + j + 1) for j in range(len(W))), fmpq(0)) / d ** i for i in range(high + 1)]


def build(E, R, ch):
    lo, up, co = E["lower"], E["upper"], E["correction"]
    # lower predictor
    st = Store(R)
    realize_engine(st, lo, 1, 41, R)
    rl = Realizer(lo, st, 13, 7, R, ch)
    rl.finish_predict([fmpq(i, 31) for i in range(1, 5)], [fmpq(t) for t in E["lower_prep_nodes"]])
    assert len(st.nodes) == 49 and sorted(rl.evals.values()) == [45, 46, 47, 48]
    Hl, idl = rl.dense()
    log("lower predictor realized: 49 stages; dense rows from stages", idl)
    # bridge rows
    newr = [st.r[0]]
    for j, kind in enumerate(E["kinds"], start=1):
        newr.append([R.conv(0)] * j + [R.conv(1)] if kind == "delta" else Hl[j - 1] if kind == "dense" else [])
    st.r = newr
    for j in range(1, 49):
        assert fmpq(up["nodes"][j]) == st.nodes[j]
    realize_engine(st, up, 49, 152, R)
    ru = Realizer(up, st, 28, 15, R, ch)
    g2 = up["draw"]
    prep_nodes = []
    upn = set(fmpq(t) for t in up["nodes"])
    while len(prep_nodes) < 7:                         # continue the upper grid i/181
        g2 += 1
        x = fmpq(g2, 181)
        if x not in upn:
            prep_nodes.append(x)
    ru.finish_predict([fmpq(i + 1, 37) for i in range(7)], prep_nodes)
    assert len(st.nodes) == 166
    H, idu = ru.dense()
    marks = {fmpq(0): 0, **ru.evals}
    log("upper predictor realized: 166 stages, marks", [str(t) for t in marks], "; dense rows from stages", idu)
    ms = list(marks)
    for x in [fmpq(3, 55), fmpq(8, 113)]:
        ms.append(1 - D * x)
    i = 0
    while len(ms) < 23:
        i += 1
        y = fmpq(2 * i + 1, 83)
        if y not in ms:
            ms.append(y)
    A = st.A
    idx = []
    for x in ms:
        if x in marks:
            idx.append(marks[x])
        else:
            j = len(A)
            row = [R.norm(sum((R.conv(x ** (d + 1) / (d + 1)) * H[d][l] for d in range(29)), R.conv(0))) for l in range(166)]
            A.append(row + [R.conv(0)] * (j - 166))
            assert R.eq(sum(A[j], R.conv(0)), R.conv(x))
            idx.append(j)
    pred_nodes = st.nodes + [x for x, j in zip(ms, idx) if j >= 166]
    assert len(A) == 181
    # correction
    cs = Store(R)
    realize_engine(cs, co, 1, 152, R)
    k, I = 29, 7
    rc = Realizer(co, cs, k, 0, R, ch)
    xs = [fmpq(3 * i + 7, 89) for i in range(I)]
    xp = [fmpq(3 * i + 5, 113) for i in range(I + 1)]
    ps = [terminal(ms, D, k + I)]
    for x in reversed(xs):
        ps.insert(0, multq(ps[0], x))
    fs = [ps[0][:k + 1]] + [Jiq(f[:k + 2]) for f in ps[1:]]
    C = lambda f: [R.conv(t) for t in f]
    source = {}
    for j in reversed(range(1, I + 1)):
        source[j] = rc.prep(xp[j], [C(fs[j])] + [C(f) for f in fs[:j]] + [C(f[:k + 1]) for f in ps[1:j]])
    bottom, _ = rc.prep(xp[0], [C(fs[0])])
    rep = [{bottom: R.conv(1)}]
    last, chain = bottom, []
    for j, x in enumerate(xs, 1):
        pre, w = source[j]
        g = {pre: R.conv(1)}
        for h in range(j):
            for a, v in rep[h].items():
                g[a] = R.norm(g.get(a, R.conv(0)) - w[1 + h] * v)
        for h, a in enumerate(chain):
            g[a] = R.norm(g.get(a, R.conv(0)) - w[1 + j + h])
        rep.append(g)
        last = rc.append(x, k + 1, C(ps[j][:k + 2]), list(g.items()), [(last, R.conv(1))])
        chain.append(last)
    assert len(cs.nodes) == 167 and last == 166 and chain == list(range(160, 167)) and bottom == 159
    Hc, idc = rc.dense()
    rho = cs.r[last]
    log("correction realized: 167 stages; chain", chain, "; dense rows from stages", idc)
    return dict(A=A, H=H, idx=idx, ms=ms, pred_nodes=pred_nodes, At=cs.A, z0=cs.z, rho=rho, Hc=Hc,
                cnodes=cs.nodes)


def endpoint(R, B, norm):
    """Theorem E; norm = 'hat' (unit-diagonal signed rows, zt = z) or 'N' (zt = 1)."""
    n, g, e = 29, 23, 29
    A0, H, idx, ms = B["A"], B["H"], B["idx"], B["ms"]
    n1, n2 = 181, 167
    N = n1 + n2
    z0, rho, Hc, At = B["z0"], B["rho"], B["Hc"], B["At"]
    zero = R.conv(0)
    if norm == "hat":
        iz = [R.inv(t) for t in z0]
        At = [[R.norm(z0[i] * At[i][l] * iz[l]) for l in range(i)] for i in range(n2)]
        Hc = [[R.norm(Hc[kk][l] * iz[l]) for l in range(n2)] for kk in range(e + 1)]
        rho = [R.norm(rho[l] * iz[l]) for l in range(n2)]
        zt = z0
    else:
        zt = [R.conv(1)] * n2
    # Lagrange basis on the marks (exact, small)
    from flint import fmpq_mat
    Lq = fmpq_mat([[x ** i for i in range(g)] for x in ms]).inv()
    Linv = [[R.conv(Lq[i, m]) for m in range(g)] for i in range(g)]
    Y = [[zero] * n1] + [[R.norm(H[d][l] * R.conv(fmpq(1, d + 1))) for l in range(166)] + [zero] * (n1 - 166)
                         for d in range(n)]
    pad = lambda r: r + [zero] * (n1 - len(r))
    gap = []
    for m, x in enumerate(ms):
        xr = [R.conv(x ** i) for i in range(n + 1)]
        row = pad(A0[idx[m]])
        gap.append([R.norm(row[l] - sum((xr[i] * Y[i][l] for i in range(n + 1)), zero)) for l in range(n1)])
    Yadj = [[R.norm(Y[i][l] + (sum((Linv[i][m] * gap[m][l] for m in range(g)), zero) if i < g else zero))
             for l in range(n1)] for i in range(n + 1)]
    Dc = [[R.norm(R.conv(i + 1) * Yadj[i + 1][l]) for l in range(n1)] for i in range(n)]

    def poly_at(rows, x):
        xr = [R.conv(x ** i) for i in range(len(rows))]
        return [R.norm(sum((xr[i] * rows[i][l] for i in range(len(rows))), zero)) for l in range(n1)]
    Fm = []
    for m, x in enumerate(ms):
        yp = poly_at(Dc, x)
        Fm.append([R.norm((R.conv(1) if l == idx[m] else zero) - yp[l]) for l in range(n1)])

    def Lval(x):
        return [R.conv(sum((x ** i * Lq[i, m] for i in range(g)), fmpq(0))) for m in range(g)]
    Wq = [[sum((fmpq(factorial(kk) * factorial(j), factorial(kk + j + 2)) * Lq[j, m] for j in range(g)), fmpq(0))
           for m in range(g)] for kk in range(e + 1)]
    Lint = [R.conv(sum((Lq[j, m] / (j + 1) for j in range(g)), fmpq(0))) for m in range(g)]
    jr = lambda sp: n2 - 1 - sp
    X = [1 - D * B["cnodes"][jr(sp)] for sp in range(n2)]

    def pi(t):
        r = fmpq(1)
        for y in ms:
            r *= t - y
        return r
    zc, h3 = [], []
    for sp in range(n2):
        pv, rv = pi(X[sp]), rho[jr(sp)]
        if pv == 0:
            STAT["zero_checks"] += 1
            ok = R.proved_zero(rv) if isinstance(R, Ball) else R.is_zero(rv)
            assert ok, ("H3: rho not zero where pi = 0", sp)
            zc.append(R.conv(1)); h3.append(jr(sp) + 1)
        else:
            assert R.nonzero(rv), ("H3: rho not certified nonzero", sp)
            zc.append(R.norm(rv * R.conv(1 / pv)))
    # G rows (predictor columns), y(J F_pi), w, U
    Gp = []
    for sp in range(n2):
        yp, fp = poly_at(Dc, X[sp]), None
        lv = Lval(X[sp])
        fpi = [R.norm(sum((lv[m] * Fm[m][l] for m in range(g)), zero)) for l in range(n1)]
        Gp.append([R.norm(-zc[sp] * (yp[l] + fpi[l])) for l in range(n1)])
    WF = [[R.norm(sum((R.conv(Wq[kk][m]) * Fm[m][l] for m in range(g)), zero)) for l in range(n1)] for kk in range(e + 1)]
    rows = []
    izc = [R.inv(t) for t in zc]
    for sp in range(n2):
        j = jr(sp)
        coef = [R.norm(Hc[kk][j] * R.conv(1 / D ** kk)) for kk in range(e + 1)]
        w = [R.norm(sum((coef[kk] * WF[kk][l] for kk in range(e + 1)), zero)) for l in range(n1)]
        corr = []
        for up in range(sp):
            a2 = R.norm(R.conv(D) * At[jr(up)][j])
            if not R.is_zero(a2):
                for l in range(n1):
                    w[l] = w[l] + a2 * Gp[up][l]
            corr.append(R.norm(a2 * zc[up] * izc[sp]))
        yx = poly_at(Yadj, X[sp])
        rows.append([R.norm(yx[l] + w[l] * izc[sp]) for l in range(n1)] + corr)
    A = [list(r) for r in A0] + rows
    y1 = [R.norm(sum((Yadj[i][l] for i in range(n + 1)), zero)) for l in range(n1)]
    b = []
    for l in range(n1):
        t = y1[l] + sum((Lint[m] * Fm[m][l] for m in range(g)), zero)
        for sp in range(n2):
            t = t + zt[jr(sp)] * Gp[sp][l]
        b.append(R.norm(t))
    b += [R.norm(zt[jr(sp)] * zc[sp]) for sp in range(n2)]
    nodes = B["pred_nodes"] + X
    assert len(A) == N and all(len(A[i]) == i for i in range(N)) and len(b) == N
    return A, b, nodes, sorted(h3)


def exact_lower(E, choices):
    """Lower predictor over Q with the recorded choices; prints the heights of the prepared functionals."""
    R = QQ()
    ch = Choices(R, choices)
    st = Store(R)
    lo = E["lower"]
    realize_engine(st, lo, 1, 41, R)
    log("lower engine realized over Q; max bits in a row:", max(max(int(t.numerator).bit_length(), int(t.denominator).bit_length()) for r in st.A for t in r))
    rl = Realizer(lo, st, 13, 7, R, ch)
    orig = rl.append

    def append(x, k, f, g, m):
        bits = lambda t: int(t.numerator).bit_length() + int(t.denominator).bit_length()
        t0 = time.time()
        i = orig(x, k, f, g, m)
        log("stage %d (degree %d): max bits of the functional %d, of the g weights %d, of the m weights %d; %.1fs"
            % (i, k, max(bits(t) for t in f), max([0] + [bits(c) for _, c in g]), max([0] + [bits(c) for _, c in m]), time.time() - t0))
        return i
    rl.append = append
    rl.finish_predict([fmpq(i, 31) for i in range(1, 5)], [fmpq(t) for t in E["lower_prep_nodes"]])
    log("lower predictor built over Q")


def main():
    E = pickle.load(open(sys.argv[1], "rb"))
    mode = sys.argv[2]
    if mode == "exactlower":
        return exact_lower(E, pickle.load(open(sys.argv[3], "rb")))
    if mode == "choose":
        R, ch, out = Fp(P0), Choices(Fp(P0)), sys.argv[3]
    elif mode == "modp":
        R = Fp(int(sys.argv[3]))
        ch, out = Choices(R, pickle.load(open(sys.argv[4], "rb"))), sys.argv[5]
    else:
        ctx.prec = int(sys.argv[3])
        R = Ball()
        ch, dec, out = Choices(R, pickle.load(open(sys.argv[4], "rb"))), sys.argv[5], sys.argv[6]
    B = build(E, R, ch)
    if mode == "choose":
        pickle.dump(ch.log, open(out + ".choices", "wb"))
    log("construction done:", {k: (v if k != "inverse_sizes" else (len(v), max(v))) for k, v in STAT.items()})
    for norm in ("hat", "N"):
        A, b, nodes, h3 = endpoint(R, B, norm)
        log("endpoint (%s): H3 zero entries of rho (one-based correction stages):" % norm, h3)
        s = len(A)
        if isinstance(R, Fp):
            p = R.p
            c = [sum(r) % p for r in A]
            assert c == [R.conv(x) for x in nodes]
            bush = [((kk + 1) * sum(bi * pow(ci, kk, p) for bi, ci in zip(b, c)) - 1) % p for kk in range(62)]
            print("[%s] row sums = nodes mod p; bush (k+1) b.c^k = 1 mod p for k <= 59: %s; 61 b.c^60 - 1 = %d mod p; "
                  "62 b.c^61 - 1 = %d mod p" % (norm, all(t == 0 for t in bush[:60]), bush[60], bush[61]), flush=True)
            with open("%s_%s_mod%d.txt" % (out, norm, p), "w") as fh:
                fh.write("# 348-stage order-60 tableau (check A), exact rational tableau REDUCED MODULO %d, normalization %s\n" % (p, norm))
                for i in range(s):
                    for j in range(i):
                        if A[i][j]:
                            fh.write("a %d %d %d\n" % (i + 1, j + 1, A[i][j]))
                for i in range(s):
                    if b[i]:
                        fh.write("b %d %d\n" % (i + 1, b[i]))
        else:
            ok = all((sum(A[i], arb(0)) - arb(nodes[i])).contains(0) for i in range(s))
            c = [arb(x) for x in nodes]
            for kk in range(61):
                d = (kk + 1) * sum((bi * ci ** kk for bi, ci in zip(b, c)), arb(0)) - 1
                if kk < 60:
                    assert d.contains(0), kk
            print("[%s] row sums enclose nodes: %s; bush k <= 59 enclose 0; 61 b.c^60 - 1 = %s" % (norm, ok, d.str(25)))
            maxA = max((abs(t).upper() for r in A for t in r), key=lambda u: u.mid())
            maxb = max((abs(t).upper() for t in b), key=lambda u: u.mid())
            print("[%s] max |a| <= %s, max |b| <= %s" % (norm, maxA.str(8), maxb.str(8)))
            tol = arb("1e-650")
            worst, wrad, n, bad, seen = arb(0), arb(0), 0, 0, set()
            for line in open(dec):
                p = line.split()
                if not p or p[0].startswith("#"):
                    continue
                if p[0] == "a":
                    key, x, v = ("a", int(p[1]), int(p[2])), A[int(p[1]) - 1][int(p[2]) - 1], p[3]
                else:
                    key, x, v = ("b", int(p[1])), b[int(p[1]) - 1], p[2]
                assert key not in seen
                seen.add(key)
                dv = arb(v)
                err = abs(x - dv) / max(arb(1), abs(dv))
                if not (err < tol):
                    bad += 1
                    if bad <= 3:
                        print("[%s] mismatch at %s: %s" % (norm, key, err.str(5)))
                elif err.upper().mid() > worst.upper().mid():
                    worst = err
                if arb(x.rad()).mid() > wrad.mid():
                    wrad = arb(x.rad())
                n += 1
            assert n == s * (s - 1) // 2 + s == len(seen)
            print("[%s] compared %d decimals: %d with |exact - decimal| / max(1,|decimal|) not certified < 1e-650; "
                  "largest bound among the others %s; largest enclosure radius %s" % (norm, n, bad, worst.upper().str(5), wrad.str(5)))
    log("done", {k: (v if k != "inverse_sizes" else (len(v), max(v))) for k, v in STAT.items()})


if __name__ == "__main__":
    main()
