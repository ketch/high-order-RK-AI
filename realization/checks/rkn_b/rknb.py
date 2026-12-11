"""Independent RKN order checker (checker B, 2026-12-11). Written from first principles, without
reading realization/rkn/*.py.

Method: Y_i = y0 + c_i h y0' + h^2 sum_j a_ij f(t0 + c_i h, Y_j),
        y1  = y0 + h y0' + h^2 sum_i b_i f_i     (b = "bbar", weights of y)
        y1' = y0' + h sum_i d_i f_i              (d = weights of y')

Two independent checks:
 (T) trees: own derivation. Write f(Y_i) = sum_u h^{rho(u)-1} Phi_i(u) F(u)/sigma(u) over "fat-rooted"
     trees u = (k, (u_1..u_m)): a fat root with k meagre leaves (each from c_i h y0') and m meagre sons each
     carrying a fat subtree u_l (from h^2 sum_j a_ij f(Y_j)).  rho(u) = 1 + k + sum (1 + rho(u_l)).
     Phi(u) = c^k * prod_l A Phi(u_l)  (componentwise).  Exact solution: y(th) = y0 + t h y0' + h^2 (J^2 g)(t),
     g(t) = f(y(th)), J = integral from 0, so the same recursion with c -> t, A -> J^2 gives q_u(t).
     y'(h) = y0' + h int_0^1 g  ->  d.Phi(u) = int_0^1 q_u        (rho(u) <= p)
     y(h)  = y0 + h y0' + h^2 int_0^1 (1-t) g -> b.Phi(u) = int_0^1 (1-t) q_u   (rho(u) <= p-1)
 (S) series: Taylor expansion in h of the numerical and exact solutions for random non-polynomial test
     problems y'' = f(t, y) (f = sums of exponentials of random linear forms), in mpmath high precision.
     Independent of any tree theory.
"""
from fractions import Fraction as Fr
import itertools, random
import mpmath as mp

# ---------------------------------------------------------------- trees
_cache = {}

def trees_of_order(n):
    """All fat-rooted SN-trees u with rho(u) = n, canonical form (k, sorted tuple of children)."""
    if n in _cache:
        return _cache[n]
    out = []
    if n >= 1:
        rest = n - 1
        for k in range(rest + 1):
            W = rest - k  # total weight of children, each child weight 1 + rho(child) >= 2
            for ch in _multisets(W, None):
                out.append((k, ch))
    assert len(set(out)) == len(out)
    _cache[n] = sorted(out, key=repr)
    return _cache[n]

def _multisets(W, minkey):
    """Multisets of children (tuples with nondecreasing key (weight, repr)) of total weight W;
    a child t has weight 1 + rho(t) >= 2."""
    if W == 0:
        return [()]
    res = []
    for w in range(2, W + 1):
        for t in trees_of_order(w - 1):
            key = (w, repr(t))
            if minkey is not None and key < minkey:
                continue
            for rest in _multisets(W - w, key):
                res.append((t,) + rest)
    return res

def rho(u):
    k, ch = u
    return 1 + k + sum(1 + rho(v) for v in ch)

def is_caterpillar(u):
    """Relevant for linear problems y'' = M(t) y: every fat vertex has at most one fat grandson."""
    k, ch = u
    return len(ch) <= 1 and all(is_caterpillar(v) for v in ch)

# exact polynomials as lists of Fractions (coefficient of t^i)
def pmul(p, q):
    r = [Fr(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                r[i + j] += a * b
    return r

def J(p):
    return [Fr(0)] + [a / (i + 1) for i, a in enumerate(p)]

def qpoly(u):
    k, ch = u
    r = [Fr(0)] * k + [Fr(1)]
    for v in ch:
        r = pmul(r, J(J(qpoly(v))))
    return r

def integ01(p):
    return sum(a / (i + 1) for i, a in enumerate(p))

def gam_d(u):
    return integ01(qpoly(u))

def gam_b(u):
    return integ01(pmul([Fr(1), Fr(-1)], qpoly(u)))

# ---------------------------------------------------------------- methods
def read_method(path, exact=True):
    A, c, d, b = {}, {}, {}, {}
    s = 0
    for line in open(path):
        line = line.split('#')[0].split()
        if not line:
            continue
        val = Fr(line[-1]) if exact else mp.mpf(line[-1])
        if line[0] == 'a':
            A[(int(line[1]), int(line[2]))] = val
        else:
            {'c': c, 'd': d, 'b': b}[line[0]][int(line[1])] = val
            s = max(s, int(line[1]))
    zero = Fr(0) if exact else mp.mpf(0)
    Am = [[A.get((i + 1, j + 1), zero) for j in range(s)] for i in range(s)]
    for (i, j) in A:
        assert j < i, "abar must be strictly lower triangular"
    return Am, [c.get(i + 1, zero) for i in range(s)], [d.get(i + 1, zero) for i in range(s)], \
        [b.get(i + 1, zero) for i in range(s)]

def is_exact_file(path):
    for line in open(path):
        line = line.split('#')[0].split()
        if line and ('.' in line[-1] or 'e' in line[-1].lower()):
            return False
    return True

def Phi(u, A, c, memo):
    key = u
    if key in memo:
        return memo[key]
    k, ch = u
    s = len(c)
    v = [ci ** k for ci in c]
    for w in ch:
        pw = Phi(w, A, c, memo)
        Apw = [sum(A[i][j] * pw[j] for j in range(i)) for i in range(s)]
        v = [v[i] * Apw[i] for i in range(s)]
    memo[key] = v
    return v

def tree_residuals(A, c, d, b, nmax, linear_only=False):
    """Return dict order n -> (max |d-residual| over rho=n, max |b-residual| over rho=n-1)."""
    memo = {}
    out = {}
    for n in range(1, nmax + 1):
        rd = 0
        for u in trees_of_order(n):
            if linear_only and not is_caterpillar(u):
                continue
            ph = Phi(u, A, c, memo)
            r = sum(di * pi for di, pi in zip(d, ph)) - gam_d(u)
            rd = max(rd, abs(r))
        rb = 0
        if n >= 2:
            for u in trees_of_order(n - 1):
                if linear_only and not is_caterpillar(u):
                    continue
                ph = Phi(u, A, c, memo)
                r = sum(bi * pi for bi, pi in zip(b, ph)) - gam_b(u)
                rb = max(rb, abs(r))
        out[n] = (rd, rb)
    return out

# ---------------------------------------------------------------- series (Taylor) check
def smul(a, b, N):
    return [mp.fsum(a[i] * b[k - i] for i in range(k + 1)) for k in range(N + 1)]

def sexp(s, N):
    E = [mp.exp(s[0])] + [mp.mpf(0)] * N
    for k in range(1, N + 1):
        E[k] = mp.fsum(j * s[j] * E[k - j] for j in range(1, k + 1)) / k
    return E

class Problem:
    """y'' = f(t, y), y in R^m, f_r(t,y) = sum_K alpha_rK exp(beta_K . (t, y))."""
    def __init__(self, m, K, seed):
        rnd = random.Random(seed)
        R = lambda: mp.mpf(rnd.randint(-20, 20)) / 20
        self.m = m
        self.alpha = [[R() for _ in range(K)] for _ in range(m)]
        self.beta = [[R() for _ in range(m + 1)] for _ in range(K)]
        self.t0 = R()
        self.y0 = [R() for _ in range(m)]
        self.v0 = [R() for _ in range(m)]

    def f_series(self, tser, Y, N):
        K = len(self.beta)
        expo = []
        for k in range(K):
            lin = [self.beta[k][0] * tser[i] + mp.fsum(self.beta[k][r + 1] * Y[r][i] for r in range(self.m))
                   for i in range(N + 1)]
            expo.append(sexp(lin, N))
        return [[mp.fsum(self.alpha[r][k] * expo[k][i] for k in range(K)) for i in range(N + 1)]
                for r in range(self.m)]

def taylor_errors(prob, A, c, d, b, N, vec=False):
    """Coefficients of h^q, q = 0..N, of y1 - y(h) and y1' - y'(h). Returns lists of max-abs over components."""
    m = prob.m
    s = len(c)
    Z = lambda: [mp.mpf(0)] * (N + 1)
    # exact solution: fixed-point iteration on coefficients
    y = [Z() for _ in range(m)]
    for r in range(m):
        y[r][0] = prob.y0[r]
        if N >= 1:
            y[r][1] = prob.v0[r]
    tser = Z(); tser[0] = prob.t0
    if N >= 1:
        tser[1] = mp.mpf(1)
    for it in range(N):
        g = prob.f_series(tser, y, N)
        for r in range(m):
            for k in range(N - 1):
                y[r][k + 2] = g[r][k] / ((k + 1) * (k + 2))
    vex = [[(k + 1) * y[r][k + 1] for k in range(N)] + [mp.mpf(0)] for r in range(m)]  # v coeffs up to N-1
    # numerical solution
    F = []
    for i in range(s):
        Yi = [Z() for _ in range(m)]
        for r in range(m):
            Yi[r][0] = prob.y0[r]
            if N >= 1:
                Yi[r][1] = mp.mpf(c[i]) * prob.v0[r]
            for k in range(2, N + 1):
                Yi[r][k] = mp.fsum(mp.mpf(A[i][j]) * F[j][r][k - 2] for j in range(i))
        ti = Z(); ti[0] = prob.t0
        if N >= 1:
            ti[1] = mp.mpf(c[i])
        F.append(prob.f_series(ti, Yi, N))
    ey, ev = [], []
    for q in range(N + 1):
        my, mv = mp.mpf(0), mp.mpf(0)
        vy, vv = [], []
        for r in range(m):
            if q == 0:
                ny, nv = prob.y0[r], prob.v0[r]
            elif q == 1:
                ny = prob.v0[r]
                nv = mp.fsum(mp.mpf(d[i]) * F[i][r][0] for i in range(s))
            else:
                ny = mp.fsum(mp.mpf(b[i]) * F[i][r][q - 2] for i in range(s))
                nv = mp.fsum(mp.mpf(d[i]) * F[i][r][q - 1] for i in range(s))
            my = max(my, abs(ny - y[r][q]))
            vy.append(ny - y[r][q])
            if q <= N - 1:
                mv = max(mv, abs(nv - vex[r][q]))
                vv.append(nv - vex[r][q])
        if vec:
            ey.append(vy); ev.append(vv)
        else:
            ey.append(my); ev.append(mv)
    return ey, ev
