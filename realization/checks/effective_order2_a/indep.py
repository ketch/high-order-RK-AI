"""Checker A (effective_order2): independent effective-order test of a method file.

Own code (does not import the author's trees.py or checker b's eob.py):
- trees as sorted tuples of children (() = one vertex), generated from multisets of subtrees;
- admissible cuts by brute force over all subsets of edges (no cut edge below another cut edge);
- beta (beta(.) = 0) found order by order by least squares (mpmath QR): at order n the conditions
  (alpha*beta)(t) - (beta*e)(t) = 0, |t| = n, are affine in beta on order n-1; the Jacobian is taken
  column by column (exact for an affine map up to rounding); the residual norm of the least-squares
  solution is reported, so at order p+1 it is the distance from consistency (min over beta on order p);
- the g-form: g = beta^(-1), residual of (g*alpha)(t) - (e*g)(t) for |t| <= p (two different values of g
  on order p, to see that it cancels), and for D(1) methods the defects g([v]) + g(v o .) for |v| <= p-2.
Usage: python3 indep.py file p cat|all [dps]
"""
import sys, itertools
from functools import lru_cache
import mpmath as mp


def canon(ch):
    return tuple(sorted(ch))


@lru_cache(None)
def forests(n):
    """multisets of trees with total order n, as sorted tuples"""
    if n == 0:
        return [()]
    out = set()
    for k in range(1, n + 1):
        for t in trees(k):
            for f in forests(n - k):
                out.add(canon(f + (t,)))
    return sorted(out)


@lru_cache(None)
def trees(n):
    if n == 1:
        return [()]
    return sorted(set(canon(f) for f in forests(n - 1)))


def order(t):
    return 1 + sum(order(c) for c in t)


def gamma(t):
    g = order(t)
    for c in t:
        g *= gamma(c)
    return g


def is_cat(t):
    return sum(1 for c in t if c != ()) <= 1 and all(is_cat(c) for c in t)


def to_nodes(t):
    """parent array and child lists, node 0 = root"""
    par, kids = [-1], [[]]
    def rec(u, i):
        for c in u:
            j = len(par); par.append(i); kids.append([]); kids[i].append(j)
            rec(c, j)
    rec(t, 0)
    return par, kids


def subtree(kids, i, removed=frozenset()):
    return canon([subtree(kids, j, removed) for j in kids[i] if j not in removed])


@lru_cache(None)
def cuts(t):
    """all admissible cuts: list of (forest tuple, trunk or None).  Includes the empty cut
    (forest (), trunk t) and the full cut (forest (t,), trunk None)."""
    par, kids = to_nodes(t)
    nn = len(par)
    def anc(k):
        a = set(); x = par[k]
        while x != -1:
            a.add(x); x = par[x]
        return a
    ancs = [anc(k) for k in range(nn)]
    out = [((t,), None)]
    edges = list(range(1, nn))
    for r in range(0, nn):
        for S in itertools.combinations(edges, r):
            Ss = set(S)
            if any(ancs[k] & Ss for k in S):
                continue
            forest = canon([subtree(kids, k) for k in S])
            trunk = subtree(kids, 0, frozenset(S))
            out.append((forest, trunk))
    return out


def prod(chi, psi, t):
    s = mp.mpf(0)
    for f, tr in cuts(t):
        v = mp.mpf(1)
        for u in f:
            v *= chi[u]
        if tr is not None:
            v *= psi[tr]
        s += v
    return s


def read(path):
    A, b, beta = {}, {}, {}
    for line in open(path):
        w = line.split()
        if not w or w[0].startswith('#'):
            continue
        if w[0] == 'a':
            A[(int(w[1]), int(w[2]))] = mp.mpf(w[3])
        elif w[0] == 'b':
            b[int(w[1])] = mp.mpf(w[2])
        elif w[0] == 'beta':
            beta[w[1]] = mp.mpf(w[2])
    s = max(b)
    Am = [[A.get((i, j), mp.mpf(0)) for j in range(1, s + 1)] for i in range(1, s + 1)]
    for (i, j) in A:
        assert j < i, "not explicit"
    return Am, [b[i] for i in range(1, s + 1)], beta


def bracket(t):
    return '[' + ''.join(bracket(c) for c in t) + ']'


def main():
    path, p, cls = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    mp.mp.dps = int(sys.argv[4]) if len(sys.argv) > 4 else 60
    keep = is_cat if cls == 'cat' else (lambda t: True)
    A, b, betaf = read(path)
    s = len(b)
    T = {n: [t for t in trees(n) if keep(t)] for n in range(1, p + 2)}
    assert [len(trees(n)) for n in range(1, 11)] == [1, 1, 2, 4, 9, 20, 48, 115, 286, 719]
    phi = {}
    def Phi(t):
        if t not in phi:
            v = [mp.mpf(1)] * s
            for c in t:
                pc = Phi(c)
                w = [mp.fsum(A[i][j] * pc[j] for j in range(i)) for i in range(s)]
                v = [v[i] * w[i] for i in range(s)]
            phi[t] = v
        return phi[t]
    alpha = {t: mp.fsum(b[i] * Phi(t)[i] for i in range(s)) for n in T for t in T[n]}
    e = {t: mp.mpf(1) / gamma(t) for n in T for t in T[n]}
    beta = {t: mp.mpf(0) for n in T for t in T[n]}
    print("file", path.split('/')[-1], "s =", s, "p =", p, "class", cls, "dps", mp.mp.dps)
    c = [mp.fsum(r) for r in A]
    d = [mp.fsum(b[i] * A[i][j] for i in range(s)) + b[j] * c[j] - b[j] for j in range(s)]
    print("sum b - 1 = %s, max D(1) defect %s, c_s = %s" % (mp.nstr(mp.fsum(b) - 1, 3), mp.nstr(max(abs(x) for x in d), 3), mp.nstr(c[-1], 20)))
    F = lambda t: prod(alpha, beta, t) - prod(beta, e, t)
    report = {}
    for n in range(1, p + 2):
        rows = T[n]
        cols = T[n - 1] if n >= 3 else []    # beta(.) = 0 fixed; beta on order n-1 >= 2 unknown
        F0 = [F(t) for t in rows]
        if cols:
            J = mp.matrix(len(rows), len(cols))
            for k, u in enumerate(cols):
                beta[u] = mp.mpf(1)
                for r, t in enumerate(rows):
                    J[r, k] = F(t) - F0[r]
                beta[u] = mp.mpf(0)
            x, resn = mp.qr_solve(J, mp.matrix([-v for v in F0]))
            for k, u in enumerate(cols):
                beta[u] = x[k]
        Fn = [F(t) for t in rows]
        mx = max(abs(v) * gamma(t) for v, t in zip(Fn, rows))
        report[n] = mx
        print("order %2d: %4d conditions, %4d unknowns (beta on order %d); max |gamma*F| after least squares = %s"
              % (n, len(rows), len(cols), n - 1, mp.nstr(mx, 3)), flush=True)
    # compare with the file's beta (orders 2..p-1)
    diff = mp.mpf(0); nb = 0
    byname = {bracket(t): t for n in range(1, p) for t in T[n]}
    for k, v in betaf.items():
        if k in byname and 2 <= order(byname[k]) <= p - 1:
            diff = max(diff, abs(v - beta[byname[k]])); nb += 1
    print("max |beta(file) - beta(here)| on orders 2..p-1: %s over %d values" % (mp.nstr(diff, 3), nb))
    # classical order on the class
    co = 0
    for n in range(1, p + 2):
        if max(abs(alpha[t] - e[t]) * gamma(t) for t in T[n]) < mp.mpf(10) ** (-30):
            co = n
        else:
            break
    print("classical order (on the class):", co)
    # g-form
    ts = [t for n in range(1, p + 1) for t in T[n]]
    for trial in (0, 1):
        bt = dict(beta)
        for t in T[p]:
            bt[t] = mp.mpf(0) if trial == 0 else mp.mpf(1) / (1 + order(t) + len(t))
        g = {}
        for t in ts:
            g[t] = mp.mpf(0)
            g[t] = -prod(bt, g, t)       # (beta*g)(t) = 0 with g(t) = 0 on the left gives -g(t)
        mxinv = max(abs(prod(bt, g, t)) for t in ts) + max(abs(prod(g, bt, t)) for t in ts)
        mxg = max(abs(prod(g, alpha, t) - prod(e, g, t)) * gamma(t) for t in ts)
        print("g-form trial %d: |beta*g|+|g*beta| = %s, max |gamma*((g*alpha)-(e*g))| over |t|<=p: %s"
              % (trial, mp.nstr(mxinv, 3), mp.nstr(mxg, 3)))
        if trial == 0:
            dg = mp.mpf(0); db = mp.mpf(0); cnt = 0
            for n in range(1, p - 1):
                for v in T[n]:
                    t1, t2 = (v,), canon(v + ((),))
                    if t1 in g and t2 in g:
                        dg = max(dg, abs(g[t1] + g[t2] - g[()] * g[v]))
                        db = max(db, abs(beta[t1] + beta[t2] - beta[()] * beta[v])); cnt += 1
            print("H_(p-2) defects |v| <= p-2 (%d trees): max |delta_g| = %s, max |delta_beta| = %s"
                  % (cnt, mp.nstr(dg, 3), mp.nstr(db, 3)))
    A_ = [abs(x) for r in A for x in r] + [abs(x) for x in b]
    gaps = sorted((abs(c[i] - c[j]), i + 1, j + 1) for i in range(s) for j in range(i + 1, s))
    print("max |a_ij|,|b_i| = %s; min |b_i| = %s; nodes %s" % (mp.nstr(max(A_), 6), mp.nstr(min(abs(x) for x in b), 3), [mp.nstr(x, 6) for x in c]))
    print("smallest node gaps:", [(mp.nstr(g_, 3), i, j) for g_, i, j in gaps[:3]])


if __name__ == '__main__':
    main()
