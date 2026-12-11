"""Independent check of explicit RKN methods for y'' = f(t, y) (checker A, rkn_order10_a).

Written from scratch from Hairer-Norsett-Wanner I, Section II.14 (Definitions 14.2, 14.7, 14.11,
Theorem 14.12, Table 14.3, gamma from formula (2.17)). No code of the author is used.

Method:  Y_i = y0 + c_i h y0' + h^2 sum_j abar_ij f(t0 + c_i h, Y_j),
         y1  = y0 + h y0' + h^2 sum_i bbar_i f_i,   y1' = y0' + h sum_i b_i f_i.
In the files: "a i j v" = abar_ij, "c i v", "d i v" = b_i (y' weights), "b i v" = bbar_i (y weights).

SN-tree (HNW Def. 14.11): fat root; a fat vertex has only meagre sons; a meagre vertex has at most one
son, which is fat.  Canonical form T = (m, kids): m meagre end-vertices at the root, and kids = sorted
tuple of SN-trees, each hanging from the root through one meagre vertex.
  rho(T)   = 1 + m + sum_k (1 + rho(kid_k))
  gamma(T) = rho(T) * prod_k (1 + rho(kid_k)) * gamma(kid_k)      (formula (2.17), all vertices)
  Phi_i(T) = c_i^m * prod_k sum_j abar_ij Phi_j(kid_k)              (Def. 14.7)
Order p (Thm 14.12): sum bbar_i Phi_i(T) = 1/((rho+1) gamma) for rho <= p-1,
                     sum b_i Phi_i(T)    = 1/gamma            for rho <= p.

Second, tree-free check: local error of one step as a truncated power series in h (exact Taylor
coefficients of the numerical and of the true solution) for random smooth non-autonomous f.
"""
import sys
from fractions import Fraction
from functools import lru_cache
import mpmath as mp

# ------------------------------------------------------------------ SN-trees
_by_order = {}


def trees(n):
    """All SN-trees of order n, canonical tuples (m, kids)."""
    if n in _by_order:
        return _by_order[n]
    out = []
    # pool of possible kids: trees of order < n-1, cost 1 + rho
    pool = []
    for k in range(1, n - 1):
        pool.extend(trees(k))
    pool_cost = [1 + rho(t) for t in pool]

    def multisets(budget, start):
        # multisets of pool indices >= start (nondecreasing) with total cost == budget
        if budget == 0:
            yield ()
            return
        for idx in range(start, len(pool)):
            cst = pool_cost[idx]
            if cst <= budget:
                for rest in multisets(budget - cst, idx):
                    yield (idx,) + rest

    for m in range(0, n):
        r = n - 1 - m
        for ms in multisets(r, 0):
            kids = tuple(sorted(pool[i] for i in ms))
            out.append((m, kids))
    assert len(set(out)) == len(out), "duplicate trees"
    _by_order[n] = out
    return out


@lru_cache(maxsize=None)
def rho(t):
    m, kids = t
    return 1 + m + sum(1 + rho(k) for k in kids)


@lru_cache(maxsize=None)
def gamma(t):
    m, kids = t
    g = rho(t)
    for k in kids:
        g *= (1 + rho(k)) * gamma(k)
    return g


# ------------------------------------------------------------------ method I/O
def parse_num(s):
    if '/' in s:
        f = Fraction(s)
        return mp.mpf(f.numerator) / f.denominator
    return mp.mpf(s)


def read_method(path):
    A, c, d, b = {}, {}, {}, {}
    s = 0
    for line in open(path):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        p = line.split()
        if p[0] == 'a':
            i, j = int(p[1]), int(p[2])
            assert (i, j) not in A, (path, line)
            A[(i, j)] = parse_num(p[3]); s = max(s, i, j)
        elif p[0] in 'cdb':
            i = int(p[1]); dct = {'c': c, 'd': d, 'b': b}[p[0]]
            assert i not in dct, (path, line)
            dct[i] = parse_num(p[2]); s = max(s, i)
        else:
            raise ValueError('unknown line: ' + line)
    for (i, j) in A:
        assert j < i, f"not strictly lower: a {i} {j} in {path}"
    for dct in (c, d, b):
        assert sorted(dct) == list(range(1, s + 1)), f"missing c/d/b entries in {path}"
    Am = [[A.get((i + 1, j + 1), mp.mpf(0)) for j in range(s)] for i in range(s)]
    return dict(s=s, A=Am, c=[c[i] for i in range(1, s + 1)], d=[d[i] for i in range(1, s + 1)],
                b=[b[i] for i in range(1, s + 1)])


# ------------------------------------------------------------------ order conditions
def residuals(M, pmax):
    """Residuals per order: dict rho -> (max |d.Phi - 1/gamma|, max |bbar.Phi - 1/((rho+1)gamma)|,
    max gamma-scaled d residual, count)."""
    s, A, c, d, b = M['s'], M['A'], M['c'], M['d'], M['b']
    phi_cache = {}

    def Phi(t):
        if t in phi_cache:
            return phi_cache[t]
        m, kids = t
        v = [c[i] ** m for i in range(s)]
        for k in kids:
            pk = Phi(k)
            w = [mp.fsum(A[i][j] * pk[j] for j in range(i)) for i in range(s)]
            v = [v[i] * w[i] for i in range(s)]
        phi_cache[t] = v
        return v

    out = {}
    for n in range(1, pmax + 1):
        rd = rb = rg = mp.mpf(0)
        worst = None
        for t in trees(n):
            ph = Phi(t)
            g = gamma(t)
            ed = mp.fsum(d[i] * ph[i] for i in range(s)) - mp.mpf(1) / g
            eb = mp.fsum(b[i] * ph[i] for i in range(s)) - mp.mpf(1) / ((n + 1) * g)
            if abs(ed) > rd:
                rd = abs(ed); worst = t
            rb = max(rb, abs(eb))
            rg = max(rg, abs(ed) * g, abs(eb) * (n + 1) * g)
        out[n] = (rd, rb, rg, len(trees(n)), worst)
    return out


def order_report(M, p):
    """max residual of all conditions of order <= p and of the next order (p+1)."""
    r = residuals(M, p + 1)
    inside = max(max(r[n][0] for n in range(1, p + 1)), max(r[n][1] for n in range(1, p)))
    nxt = max(r[p + 1][0], r[p][1])
    return r, inside, nxt


# ------------------------------------------------------------------ power-series (tree-free) check
def s_mul(x, y, N):
    return [mp.fsum(x[k] * y[n - k] for k in range(n + 1)) for n in range(N + 1)]


def s_exp(x, N):
    e = [mp.exp(x[0])] + [mp.mpf(0)] * N
    for n in range(1, N + 1):
        e[n] = mp.fsum(k * x[k] * e[n - k] for k in range(1, n + 1)) / n
    return e


def make_f(seed, dim, L):
    """f_k(t, y) = sum_l W[k][l] exp(U[l].y + V[l] t + Z[l]) + P[k] t^2 y_0 ... random, smooth."""
    import random
    R = random.Random(seed)
    rnd = lambda: mp.mpf(R.randint(-1000, 1000)) / 2000
    U = [[rnd() for _ in range(dim)] for _ in range(L)]
    V = [rnd() for _ in range(L)]
    Z = [rnd() for _ in range(L)]
    W = [[rnd() for _ in range(L)] for _ in range(dim)]

    def f(tser, yser, N):
        # tser: series of t; yser: list (dim) of series
        out = [[mp.mpf(0)] * (N + 1) for _ in range(dim)]
        for l in range(L):
            arg = [Z[l] + V[l] * tser[n] + mp.fsum(U[l][k] * yser[k][n] for k in range(dim)) if n == 0 else
                   V[l] * tser[n] + mp.fsum(U[l][k] * yser[k][n] for k in range(dim)) for n in range(N + 1)]
            e = s_exp(arg, N)
            for k in range(dim):
                for n in range(N + 1):
                    out[k][n] += W[k][l] * e[n]
        # a polynomial term with y-y and t-y coupling
        for k in range(dim):
            pr = s_mul(yser[k], yser[(k + 1) % dim], N)
            pr = s_mul(pr, tser, N)
            for n in range(N + 1):
                out[k][n] += pr[n] / 3
        return out
    return f


def series_local_error(M, f, dim, N, t0, y0, yp0):
    s, A, c, d, b = M['s'], M['A'], M['c'], M['d'], M['b']
    z = lambda: [mp.mpf(0)] * (N + 1)
    # numerical solution
    F = []
    for i in range(s):
        Y = []
        for k in range(dim):
            ser = z(); ser[0] = y0[k]; ser[1] = c[i] * yp0[k]
            for j in range(i):
                if A[i][j] != 0:
                    for n in range(N - 1):
                        ser[n + 2] += A[i][j] * F[j][k][n]
            Y.append(ser)
        tser = z(); tser[0] = t0; tser[1] = c[i]
        F.append(f(tser, Y, N))
    y1 = []; y1p = []
    for k in range(dim):
        ser = z(); ser[0] = y0[k]; ser[1] = yp0[k]
        serp = z(); serp[0] = yp0[k]
        for i in range(s):
            for n in range(N - 1):
                ser[n + 2] += b[i] * F[i][k][n]
            for n in range(N):
                serp[n + 1] += d[i] * F[i][k][n]
        y1.append(ser); y1p.append(serp)
    # exact solution y(t0 + h) as a series
    Y = [z() for _ in range(dim)]
    for k in range(dim):
        Y[k][0] = y0[k]; Y[k][1] = yp0[k]
    tser = z(); tser[0] = t0; tser[1] = mp.mpf(1)
    for n in range(0, N - 1):
        Fx = f(tser, Y, N)        # coefficient n of Fx depends only on Y[0..n]
        for k in range(dim):
            Y[k][n + 2] = Fx[k][n] / ((n + 1) * (n + 2))
    Yp = [[(n + 1) * Y[k][n + 1] for n in range(N)] + [mp.mpf(0)] for k in range(dim)]
    ey = [max(abs(y1[k][n] - Y[k][n]) for k in range(dim)) for n in range(N + 1)]
    eyp = [max(abs(y1p[k][n] - Yp[k][n]) for k in range(dim)) for n in range(N)]
    return ey, eyp


# ------------------------------------------------------------------ structure
def structure(M, tol):
    s, A, c, d, b = M['s'], M['A'], M['c'], M['d'], M['b']
    info = {}
    # used stages: backward reachability from nonzero weights
    used = [False] * s
    for k in range(s - 1, -1, -1):
        if abs(d[k]) > tol or abs(b[k]) > tol or any(used[i] and abs(A[i][k]) > tol for i in range(k + 1, s)):
            used[k] = True
    info['unused'] = [k + 1 for k in range(s) if not used[k]]
    # equal node pairs
    info['equal_nodes'] = [(i + 1, j + 1) for i in range(s) for j in range(i + 1, s) if abs(c[i] - c[j]) < tol]
    # S-reducibility: coarsest partition with equal c and equal class sums of abar rows
    cls = [0] * s
    while True:
        groups = sorted(set(cls))
        keys = [[c[i]] + [mp.fsum(A[i][j] for j in range(s) if cls[j] == g) for g in groups] for i in range(s)]
        newcls = []
        for i in range(s):
            lab = None
            for j in range(i):
                if cls[j] == cls[i] and all(abs(x - y) < tol for x, y in zip(keys[i], keys[j])):
                    lab = newcls[j]; break
            newcls.append(lab if lab is not None else i)
        if len(set(newcls)) == len(set(cls)):
            break
        cls = newcls
    info['stage_classes'] = cls
    info['n_classes'] = len(set(cls))
    # FSAL: is stage s equal to y1 (c_s = 1 and abar_s = bbar)?
    info['fsal_defect'] = max([abs(c[s - 1] - 1)] + [abs(A[s - 1][j] - b[j]) for j in range(s)])
    info['min_abs_d_nonzero'] = min(abs(x) for x in d if abs(x) > tol) if any(abs(x) > tol for x in d) else None
    info['max_entry'] = max([abs(x) for row in A for x in row] + [abs(x) for x in d + b + c])
    info['bbar_minus_d(1-c)'] = max(abs(b[i] - d[i] * (1 - c[i])) for i in range(s))
    info['rowsum_minus_c2/2'] = max(abs(mp.fsum(A[i]) - c[i] ** 2 / 2) for i in range(s))
    return info
