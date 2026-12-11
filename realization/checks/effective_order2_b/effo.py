"""Independent effective-order verifier (checker B, round 2, 2026-12-11).

Written from the definition, without reading the author's code.

Conventions (realization/effective_order/NOTES.md, Section 1):
  * tree = tuple of child trees, sorted (canonical); the one-vertex tree is ().
  * character chi: dict tree -> number; chi(empty) = 1.
  * product chi*psi = "chi first, then psi":
        (chi*psi)(t) = chi(t) + sum over root-keeping admissible cuts (F, R) of t of chi(F) psi(R),
    where the root-keeping cuts include the empty cut (F = {}, R = t), chi(F) = product over the trees of F.
    (Checked against the composition of two B-series by hand for [o,o].)
  * RK character alpha(t) = b^T Phi(t), Phi(o) = 1, Phi([t1..tk]) = prod_j (A Phi(t_j)) (componentwise).
  * exact flow e(t) = 1/gamma(t).
  * effective order p: there is beta with (alpha*beta)(t) = (beta*e)(t) for |t| <= p.
    Equivalent (truncated group) to beta' alpha beta'^-1 = e with beta' = beta^-1 in the other
    order convention; existence is the same.  beta(o) = 0 WLOG (beta -> beta*e^theta).
  * beta is solved order by order: the order-n equations are affine in beta on order n-1
    (with beta of order n set to 0: it cancels), with an integer matrix L_n computed here from the
    cut enumeration.  We solve on a set S of T_{n-1} rows that is nonsingular (chosen by elimination
    modulo a prime, exact), and test the remaining rows; then the full residual is re-evaluated
    without linearization.
"""
import itertools, sys
from fractions import Fraction
from functools import lru_cache
from collections import Counter
import mpmath as mp

# ---------------------------------------------------------------- trees
def canon(ch):
    return tuple(sorted(ch))

@lru_cache(None)
def order(t):
    return 1 + sum(order(c) for c in t)

@lru_cache(None)
def gamma(t):
    g = order(t)
    for c in t:
        g *= gamma(c)
    return g

def _add_leaf(t):
    out = [canon(t + ((),))]
    for i, c in enumerate(t):
        for nc in _add_leaf(c):
            out.append(canon(t[:i] + (nc,) + t[i + 1:]))
    return out

def trees_by_order(N):
    by = {1: [()]}
    for n in range(2, N + 1):
        S = set()
        for t in by[n - 1]:
            S.update(_add_leaf(t))
        by[n] = sorted(S)
    return by

def is_caterpillar(t):
    """every vertex has at most one non-leaf child (trees that survive for y' = M(t) y)."""
    nonleaf = [c for c in t if c != ()]
    if len(nonleaf) > 1:
        return False
    return all(is_caterpillar(c) for c in nonleaf)

def tall(n):
    t = ()
    for _ in range(n - 1):
        t = (t,)
    return t

def tstr(t):
    return '[' + ''.join(tstr(c) for c in t) + ']'

def parse_tree(s):
    pos = 0
    def rec():
        nonlocal pos
        assert s[pos] == '['
        pos += 1
        ch = []
        while s[pos] == '[':
            ch.append(rec())
        assert s[pos] == ']'
        pos += 1
        return canon(ch)
    t = rec()
    assert pos == len(s), s
    return t

# ---------------------------------------------------------------- cuts
@lru_cache(None)
def rk_cuts(t):
    """root-keeping admissible cuts of t, incl. the empty cut: Counter {(forest, trunk): multiplicity}."""
    per_child = []
    for c in t:
        opts = Counter()
        opts[((c,), None)] += 1                  # cut the edge to c
        for (f, r), m in rk_cuts(c).items():     # keep the edge, cut inside c
            opts[(f, r)] += m
        per_child.append(list(opts.items()))
    res = Counter()
    for combo in itertools.product(*per_child):
        forest, kids, mult = [], [], 1
        for (f, r), m in combo:
            forest.extend(f)
            if r is not None:
                kids.append(r)
            mult *= m
        res[(tuple(sorted(forest)), canon(kids))] += mult
    return res

def product(chi, psi, t):
    """(chi*psi)(t), chi first then psi."""
    s = chi[t]
    for (F, R), m in rk_cuts(t).items():
        v = psi[R]
        for f in F:
            v = v * chi[f]
        s += m * v
    return s

# ---------------------------------------------------------------- RK characters
def rk_character(A, b, trees):
    s = len(b)
    Phi = {}
    def phi(t):
        if t in Phi:
            return Phi[t]
        v = [mp.mpf(1)] * s
        for c in t:
            pc = phi(c)
            Ac = [mp.fsum(A[i][j] * pc[j] for j in range(i)) for i in range(s)]
            v = [v[i] * Ac[i] for i in range(s)]
        Phi[t] = v
        return v
    alpha = {}
    for t in trees:
        alpha[t] = mp.fsum(b[i] * phi(t)[i] for i in range(s))
    return alpha, Phi

def exact_flow(trees, exact=False):
    return {t: (Fraction(1, gamma(t)) if exact else mp.mpf(1) / gamma(t)) for t in trees}

# ---------------------------------------------------------------- linear algebra helpers
PR = 2**61 - 1

def pivot_rows_modp(M, ncols, p=PR):
    """rows of integer matrix M (list of lists) forming a nonsingular ncols x ncols block mod p; rank."""
    rows = [[x % p for x in r] for r in M]
    piv_rows = []
    basis = {}  # pivot col -> reduced row (as list), row index
    for i, r in enumerate(rows):
        r = r[:]
        for c in range(ncols):
            if r[c] and c in basis:
                br = basis[c]
                f = r[c]
                r = [(x - f * y) % p for x, y in zip(r, br)]
        nz = [c for c in range(ncols) if r[c]]
        if nz:
            c = nz[0]
            inv = pow(r[c], p - 2, p)
            r = [(x * inv) % p for x in r]
            # keep basis reduced w.r.t. new pivot not needed for row selection
            basis[c] = r
            piv_rows.append(i)
            if len(piv_rows) == ncols:
                break
    return piv_rows, len(piv_rows)

def rank_modp(M, ncols, p=PR):
    return pivot_rows_modp(M, ncols, p)[1]

def lu_factor(M):
    """partial-pivoting LU of a square mpf matrix (list of lists)."""
    n = len(M)
    A = [list(map(mp.mpf, r)) for r in M]
    perm = list(range(n))
    for k in range(n):
        piv = max(range(k, n), key=lambda i: abs(A[i][k]))
        if A[piv][k] == 0:
            raise ZeroDivisionError('singular')
        A[k], A[piv] = A[piv], A[k]
        perm[k], perm[piv] = perm[piv], perm[k]
        akk = A[k][k]
        rowk = A[k]
        for i in range(k + 1, n):
            if A[i][k]:
                f = A[i][k] / akk
                A[i][k] = f
                ri = A[i]
                for j in range(k + 1, n):
                    if rowk[j]:
                        ri[j] -= f * rowk[j]
    return A, perm

def lu_solve(LU, rhs):
    A, perm = LU
    n = len(A)
    y = [rhs[perm[i]] for i in range(n)]
    for i in range(n):
        y[i] = y[i] - mp.fsum(A[i][j] * y[j] for j in range(i) if A[i][j])
    for i in reversed(range(n)):
        y[i] = (y[i] - mp.fsum(A[i][j] * y[j] for j in range(i + 1, n) if A[i][j])) / A[i][i]
    return y

# ---------------------------------------------------------------- the linear part L_n
def L_matrix(rows, cols):
    """integer matrix: coefficient of beta(u), u in cols (order n-1), in (alpha*beta - beta*e)(t),
    t in rows (order n), with alpha(o) = e(o) = 1.  From the cut enumeration:
      alpha*beta: cuts with forest {o} and trunk u  (+ multiplicity)
      beta*e:     cuts with forest {u} and trunk o  (- multiplicity)"""
    ci = {u: j for j, u in enumerate(cols)}
    L = []
    for t in rows:
        r = [0] * len(cols)
        for (F, R), m in rk_cuts(t).items():
            if F == ((),) and R in ci:
                r[ci[R]] += m
            if len(F) == 1 and R == () and F[0] in ci:
                r[ci[F[0]]] -= m
        L.append(r)
    return L

class Solver:
    """order-by-order solver for beta on a cut-closed tree set (all trees or caterpillars)."""
    def __init__(self, N, cat=False):
        by = trees_by_order(N)
        if cat:
            by = {n: [t for t in ts if is_caterpillar(t)] for n, ts in by.items()}
        self.by = by
        self.N = N
        self.trees = [t for n in range(1, N + 1) for t in by[n]]
        tset = set(self.trees)
        # cut closure check
        for t in self.trees:
            for (F, R), m in rk_cuts(t).items():
                assert R in tset and all(f in tset for f in F), ('not cut-closed', t)
        self.fac = {}
        for n in range(3, N + 1):
            L = L_matrix(by[n], by[n - 1])
            S, rk = pivot_rows_modp(L, len(by[n - 1]))
            assert rk == len(by[n - 1]), ('rank L_n < T_{n-1}', n, rk)
            LU = lu_factor([L[i] for i in S])
            self.fac[n] = (L, S, LU)

    def solve(self, alpha, pmax):
        """returns beta (through order pmax-1), and per-order max |gamma*R| over all rows (after
        solving on S), and over the rows outside S (the consistency test)."""
        by = self.by
        e = exact_flow(self.trees)
        beta = {t: mp.mpf(0) for t in self.trees}
        beta[()] = mp.mpf(0)   # empty-tree convention handled by product(): psi[R] for R=() is psi(o)
        res = {}
        # note: in product(), the trunk R is never empty (root-keeping), and chi(t) is the full cut.
        for n in range(1, pmax + 1):
            rows = by[n]
            if n >= 3:
                L, S, LU = self.fac[n]
                cols = by[n - 1]
                for u in cols:
                    beta[u] = mp.mpf(0)
                r0 = [product(alpha, beta, t) - product(beta, e, t) for t in rows]
                x = lu_solve(LU, [-r0[i] for i in S])
                for u, v in zip(cols, x):
                    beta[u] = v
                Sset = set(S)
            else:
                Sset = set()
            R = [product(alpha, beta, t) - product(beta, e, t) for t in rows]
            allmax = max(abs(gamma(t) * r) for t, r in zip(rows, R))
            outS = [abs(gamma(t) * r) for i, (t, r) in enumerate(zip(rows, R)) if i not in Sset]
            res[n] = (allmax, max(outS) if outS else mp.mpf(0), len(rows), len(outS))
        return beta, res

def character_inverse(chi, trees):
    """g with chi*g = 1 (unit character), order by order."""
    g = {}
    for t in sorted(trees, key=order):
        s = chi[t]
        for (F, R), m in rk_cuts(t).items():
            if R == t:      # empty cut: contributes g(t)
                continue
            v = g[R]
            for f in F:
                v *= chi[f]
            s += m * v
        g[t] = -s
    return g

def delta(chi, v):
    """chi([v]) + chi(v o .) - chi(.)chi(v)"""
    return chi[canon((v,))] + chi[canon(v + ((),))] - chi[()] * chi[v]

# ---------------------------------------------------------------- method files
def read_method(path, dps):
    A = {}; b = {}; beta = {}
    with open(path) as f:
        for line in f:
            w = line.split()
            if not w or w[0].startswith('#'):
                continue
            if w[0] == 'a':
                A[(int(w[1]), int(w[2]))] = mp.mpf(w[3])
            elif w[0] == 'b':
                b[int(w[1])] = mp.mpf(w[2])
            elif w[0] == 'beta':
                beta[parse_tree(w[1])] = mp.mpf(w[2])
    s = max(b)
    assert sorted(b) == list(range(1, s + 1))
    for (i, j) in A:
        assert 1 <= j < i <= s, ('not explicit', i, j)
    AA = [[A.get((i + 1, j + 1), mp.mpf(0)) for j in range(s)] for i in range(s)]
    bb = [b[i + 1] for i in range(s)]
    return AA, bb, beta
