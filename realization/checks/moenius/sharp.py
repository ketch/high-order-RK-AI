"""Section 'Sharper asymptotic constants', implemented from the text. Circuit = (X, B, E, P): lists/arrays over the field."""
import math, itertools
from core import *


def c_count(N, w, a):
    m = (N-1+w)//a
    return a*w + w*(w-1)//2 + (2*a+w-1)*(m//2) + a*(m % 2)


class Tracker:
    """linear programs: values are forms in n0 inputs and the probes; a probe is (site, input form)"""
    def __init__(s, K, n0, cap):
        s.K, s.n0, s.cap, s.sites, s.rows = K, n0, n0+cap, [], []

    def unit(s, i):
        u = s.K.zeros(s.cap); u[i] = s.K.q(1); return u

    def probe(s, x, form):
        k = len(s.rows); assert s.n0+k < s.cap and not np.any(form[s.n0+k:] != 0)
        s.sites.append(x); s.rows.append(form.copy()); return s.unit(s.n0+k)

    def EB(s):
        M = np.array(s.rows); n = len(s.rows)
        return M[:, :s.n0], M[:, s.n0:s.n0+n]


def transpose(K, alpha, beta, gamma, delta):
    """dual program z = alpha v + beta q, q_k = M^T z_k, out = gamma v + delta q  ->  program for M:
    zh = delta^T mu + beta^T p, out = gamma^T mu + alpha^T p, probes in reverse order. Returns (alpha', beta', gamma', delta')."""
    return delta.T[::-1].copy(), beta.T[::-1, ::-1].copy(), gamma.T.copy(), alpha.T[:, ::-1].copy()


def anchor_program(K, xs, r, sites):
    """Lemma 'anchor values': matrices (alpha, beta, gamma, delta, sites) from mu_{i,n} (index i*r+n) to Y(x_i) mod h^{d+r}"""
    b = len(xs); e = b+r-2; n = sum(e-j for j in range(r-1)); assert n == b*(r-1)+(r-1)*(r-2)//2
    T = Tracker(K, b, n)
    G = [K.dot(K.interp(xs), np.array([T.unit(i) for i in range(b)]))]
    for j in range(r-1):
        ys = sites[:e-j]; vals = K.ev(G[j], ys)
        Q = K.dot(K.interp(ys), np.array([T.probe(y, v) for y, v in zip(ys, vals)]))
        G.append(K.add(K.D(G[j]), Q))
    out = K.zeros(b*r, T.cap)
    for m in range(r):                          # c_m = sum_j (-1)^j binom(m,j) G_j^{(m-j)}
        c = K.zeros(1, T.cap)
        for j in range(m+1):
            d = G[j]
            for _ in range(m-j):
                d = K.D(d)
            c = K.add(c, K.red(K.q((-1)**j*math.comb(m, j))*d)) if len(d) else c
        out[[i*r+m for i in range(b)]] = K.ev(c, xs)
    al, be = T.EB()
    return transpose(K, al, be, out[:, :b], out[:, b:]) + (list(T.sites)[::-1],)


def block(K, N, w, a, sites):
    """Lemma 'local block' on Pi_N, words through length w-1. sites: distinct; the first a are the anchors"""
    r, D, xs = w+1, N-1+w, sites[:a]
    T = Tracker(K, N, c_count(N, w, a))
    f = np.array([T.unit(i) for i in range(N)])                         # coefficients of f
    # mu_{i,n} = (-x)^n/n! f(0) + int_0^x (t-x)^n/n! f'(t) dt
    g, mu = K.D(f), []
    for x in xs:
        for n in range(r):
            k = [K.q(1)]
            for _ in range(n):
                k = K.pmul(k, [K.red(-x), K.q(1)])
            v = K.ev(K.J(K.mulpoly(k, g)), [x])[0] if len(g) else K.zeros(T.cap)
            v = K.red(v + k[0]*f[0]); mu.append(K.red(v*K.q(1, math.factorial(n))))
    mu = np.array(mu)
    al, be, ga, de, ys = anchor_program(K, xs, r, sites)
    base, ps = K.dot(al, mu), K.zeros(len(ys), T.cap)
    for k, y in enumerate(ys):
        v = K.red(base[k] + (K.dot(be[k:k+1, :k], ps[:k])[0] if k else 0)); ps[k] = T.probe(y, v)
    W0 = K.red(K.dot(ga, mu) + (K.dot(de, ps) if len(ys) else 0))
    # Lemma 'paired digits'
    L = K.from_roots(xs); I = K.interp(xs); m = D//a
    dL = K.D(K.arr([[c] for c in L])); dLx = K.ev(dL, xs)[:, 0]
    U = K.dot(I, W0); Q, S, Lj, j = U, K.zeros(1, T.cap), [K.q(1)], 0

    def digit(E, Lj, j, extra=None):
        v = K.ev(K.divmod(E, Lj)[0], xs)
        if extra is not None:
            v = K.red(v+extra)
        return K.dot(I, np.array([K.red(v[i]*K.inv(K.red(K.q(j+1)*dLx[i]))) for i in range(a)]))
    while j < m:
        A = np.array([T.probe(x, v) for x, v in zip(xs, K.ev(U, xs))])
        res = K.add(K.add(g, S), K.D(Q), -1) if len(g) else K.add(S, K.D(Q), -1)
        U1 = digit(res, Lj, j, A); L1 = K.pmul(Lj, L); Q = K.add(Q, K.mulpoly(L1, U1))
        if j+1 == m:
            break
        H = K.add(U, K.mulpoly(L, U1)); new = sites[a:2*a+r-2]; allx = sites[:2*a+r-2]
        B2 = [T.probe(x, v) for x, v in zip(new, K.ev(H, new))] if new else []
        MH = K.dot(K.interp(allx), np.array(list(A)+B2))
        S = K.add(S, K.mulpoly(Lj, MH))
        res = K.add(K.add(g, S), K.D(Q), -1) if len(g) else K.add(S, K.D(Q), -1)
        U = digit(res, L1, j+1); Lj = K.pmul(L1, L); Q = K.add(Q, K.mulpoly(Lj, U)); j += 2
    assert len(T.rows) == c_count(N, w, a), (len(T.rows), c_count(N, w, a))
    out = K.D(K.add(Q[:D+1], f, -1)); P = K.zeros(N, T.cap); P[:min(N, len(out))] = out[:N]
    assert not np.any(P[:, :N] != 0), "output must vanish for M = 0"
    E, B = T.EB(); return list(T.sites), B, E, P[:, N:]


def ops(K, N):
    Z, J = K.zeros(N, N), K.zeros(N, N)
    for i in range(N-1):
        Z[i+1, i] = K.q(1); J[i+1, i] = K.q(1, i+1)
    return Z, J


def diagm(K, X):
    M = K.zeros(len(X), len(X))
    for i, x in enumerate(X):
        M[i, i] = x
    return M


def join(K, C1, C2, N, variant=None):
    X1, B1, E1, P1 = C1; X2, B2, E2, P2 = C2
    assert not set(X1) & set(X2)
    Z, J = ops(K, N); n1, n2 = len(X1), len(X2)
    Dl = K.dot(E2, K.red(K.dot(Z, P1) - P1*K.arr(X1)[None, :]))
    W = K.zeros(n2, n1)
    for i in range(n2):
        for j in range(n1):
            W[i, j] = K.red(Dl[i, j]*K.inv(K.red(X2[i]-X1[j])))
    B = K.zeros(n1+n2, n1+n2); B[:n1, :n1] = B1; B[n1:, n1:] = B2
    low = K.red(K.dot(E2, K.red(K.dot(J, P1)-K.dot(P1, B1))) - K.dot(B2, W))
    B[n1:, :n1] = low if variant == 'noKB1' else K.red(low + K.dot(W, B1))
    return X1+X2, B, np.concatenate([E1, K.dot(W, E1)]), np.concatenate([K.red(P1-K.dot(P2, W)), P2], 1)


def word_length(K, C, N, Lmax):
    """largest L <= Lmax with P w(X,B) E = w(Z,J) for all words of length <= L"""
    X, B, E, P = C; Z, J = ops(K, N); Xd = K.arr(X)[:, None]
    level = [(E, np.array(K.red(diagm(K, [K.q(1)]*N))))]
    for L in range(Lmax+1):
        if any(np.any(K.red(K.dot(P, u)-v) != 0) for u, v in level):
            return L-1
        if L < Lmax:
            level = [q for u, v in level for q in ((K.red(Xd*u), K.dot(Z, v)), (K.dot(B, u), K.dot(J, v)))]
    return Lmax


def site_source(K):
    """pairwise disjoint sets of distinct rational sites: block number n uses n + i/97, i = 1, 2, ..."""
    cnt = itertools.count(0)
    def nxt(m):
        n = next(cnt); return [K.red(K.q(n)+K.q(i, 97)) for i in range(1, m+1)]
    return nxt


_cache = {}


def driven_circuit(K, N, R, wmax=None):
    """joined blocks, words through length R-2"""
    key = (K.exact, N, R, wmax)
    if key not in _cache:
        w0 = min(math.isqrt(2*N), wmax or 10**9); a = math.isqrt((N+1)//2-1)+1 if N > 2 else 1      # ceil(sqrt(N/2))
        assert a*a*2 >= N and (a == 1 or 2*(a-1)**2 < N)
        ws = [w0]*((R-1)//w0)+([(R-1) % w0] if (R-1) % w0 else []); src = site_source(K); C = None
        for w in ws:
            Cn = block(K, N, w, a, src(2*a+w+2)); C = Cn if C is None else join(K, C, Cn, N)
        assert len(C[0]) == sum(c_count(N, w, a) for w in ws); _cache[key] = C
    return _cache[key]


def driven_solve(K, F, R, act, wmax=None):
    """Lemma 'driven solver'. act(x, v): value congruent to M(x) v"""
    f = K.J(F)
    if R == 1:
        return f
    N = len(F)+R; X, B, E, P = driven_circuit(K, N, R, wmax)
    ff = K.add(f, K.zeros(N, F.shape[1])); Ef = K.dot(E, ff); u = K.zeros(len(X), F.shape[1])
    for i, x in enumerate(X):
        u[i] = act(x, K.red(Ef[i] + (K.dot(B[i:i+1, :i], u[:i])[0] if i else 0)))
    return K.add(f, K.J(K.dot(P, u)))


def schedule(n, k, power=None):
    out = []
    while k < n:
        R = max(1, round(math.floor(k**0.75+1e-12))) if power is None else max(1, power(k))
        R = min(R, n-k); out.append(R); k += R
    return out


def fsites(K, n):
    return [K.q(i, n) for i in range(n)]


def dense_stages(K, rec, n, power=None, wmax=None):
    """Proposition 'dense', (a): returns Y - y_0 of dense order n"""
    Y = K.zeros(2, rec.cap); Y[1] = rec.call(K.zeros(rec.cap))
    for R in schedule(n, 1, power):
        k = len(Y)-1; n1 = k+R; xs = fsites(K, n1); assert R <= k+2
        S = K.dot(K.interp(xs), np.array([rec.call(v) for v in K.ev(Y, xs)]))
        F = K.add(S, K.D(Y), -1); assert len(F) == n1
        act = lambda x, v: K.red(rec.call(K.red(K.ev(Y, [x])[0]+v)) - K.ev(S, [x])[0])
        Y = K.add(Y, driven_solve(K, F, R, act, wmax))[:n1+1]
    return Y


def linear_program(K, l, cap, power=None, wmax=None):
    """Proposition 'dense', (b): V' = MV, V(0) = v. Returns sites, alpha, beta, w (deg+1, 1+probes)"""
    T = Tracker(K, 1, cap); V = T.unit(0)[None, :]
    for R in ([1]+schedule(l, 1, power) if l else []):
        k = len(V)-1; n1 = k+R; xs = fsites(K, n1)
        S = K.dot(K.interp(xs), np.array([T.probe(x, v) for x, v in zip(xs, K.ev(V, xs))]))
        F = K.add(S, K.D(V), -1) if k else S
        V = K.add(V, driven_solve(K, F, R, T.probe, wmax))[:n1+1]
    if not T.rows:
        return [], K.zeros(0, 1), K.zeros(0, 0), V[:, :1]
    al, be = T.EB(); return T.sites, al, be, V[:, :1+len(T.rows)]


def endpoint_method(K, p, cap, power=None, wmax=None, reflect=True):
    """Lemma 'endpoint correction'"""
    n = p//2; l = p-n-1; rec = Recorder(K, cap)
    Y = dense_stages(K, rec, n, power, wmax); s1 = rec.raw
    xs = fsites(K, p); S = K.dot(K.interp(xs), np.array([rec.call(v) for v in K.ev(Y, xs)]))
    F = K.add(S, K.D(Y), -1); assert len(F) == p
    ys, al, be, w = linear_program(K, l, cap, power, wmax); s2 = len(ys)
    # zeta_k = int_0^1 w_k(s) F(1-s) ds = sum_{i,j} w_{ki} F_j  int s^i (1-s)^j ds
    f = math.factorial
    M = K.arr([[K.q(f(i)*f(j), f(i+j+1)) if reflect else K.q(1, i+j+1) for j in range(p)] for i in range(len(w))])
    zeta = K.dot(w.T.copy(), K.dot(M, F))
    ps = K.zeros(s2, cap); y1 = K.red(K.ev(Y, [K.q(1)])[0] + zeta[0])
    for k in range(s2-1, -1, -1):
        z = K.red(zeta[k+1] + (K.dot(be[k+1:, k][None, :].copy(), ps[k+1:])[0] if k < s2-1 else 0))
        x = K.red(1-ys[k])
        ps[k] = K.red(rec.call(K.red(K.ev(Y, [x])[0]+z)) - K.ev(S, [x])[0])
        y1 = K.red(y1 + al[k, 0]*ps[k])
    A, B = rec.tableau(np.array([K.zeros(cap), y1]))
    return A, B[1], (s1, p, s2)


# ---- counts from the formulas of the proofs
def count_dense(n, start1=True):
    tot = 1; k = 1
    for R in schedule(n, 1):
        tot += k+R
        if R > 1:
            N = k+2*R; w0 = math.isqrt(2*N); a = math.ceil(math.sqrt(N/2)); r = R-1
            tot += (r//w0)*c_count(N, w0, a) + (c_count(N, r % w0, a) if r % w0 else 0)
        k += R
    return tot if n else 0


def count_endpoint(p):
    n = p//2; return count_dense(n)+p+count_dense(p-n-1)
