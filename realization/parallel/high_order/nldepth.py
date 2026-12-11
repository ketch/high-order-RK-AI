"""Level-aware version of the nonlinear construction of realization/nonlinear/build (FINDINGS 55, 56).

The construction adds stages by Lemma A of ../../nonlinear/build/NOTES.md: the new stage has the row (g + m A)/z, where
g is a k-row of order o-1 (any rows with the right functional) and m = m'(C - x)^{-1}, m' a good row of order o-1.
The proof only needs *some* g and m' with the given functionals. The original code takes the pivot solution of one
linear solve over all rows, which creates long dependency chains. Here, for each new stage, g and m' are chosen among
rows whose supports have small levels: the new stage depends on supp(g) directly and on the predecessors of supp(m')
(through m A), so its level is at most max(1 + maxlev(supp g), maxlev(supp m')). We take the least target level L
for which both linear solves succeed (binary search; feasibility is monotone in L). Nothing else changes: the same
functionals, nodes and sequences, so the proofs of the construction apply unchanged (only the choice among valid rows
differs), and the order is retested with the project's tests (series_order, test_end).

All arithmetic modulo the prime P of game.py ([M] results). Usage: python3 nldepth.py P1 [P2 ...]
"""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
BUILD = os.path.join(HERE, '..', '..', 'nonlinear', 'build')
sys.path.insert(0, BUILD)
sys.path.insert(0, HERE)
sys.dont_write_bytecode = True
import numpy as np
import nl
from nl import NL, Fail, solve_left, mulmod, IV, P, DT
import plans
import sched as S

ORIG_STAGE = NL.stage
TL = {'t': 30}
MODE = {'on': True}


def _rowlev(s, r):
    nz = np.nonzero(r[:s.n])[0]
    return max((s.lev[u] for u in nz), default=0)


def _ensure(s):
    if not hasattr(s, 'lev'):
        s.lev = [0]
        s.rowlev = [0]


def _table(s, j, vmin, Lmax):
    G = []
    R = []
    for (o, f, r, v), rl in zip(s.rows, s.rowlev):
        if o >= j and v >= vmin and rl <= Lmax:
            g = np.zeros(j + 1, dtype=DT)
            m = min(len(f), j + 1)
            g[:m] = f[:m]
            G.append(g)
            R.append(r)
    return np.array(G).reshape(len(G), j + 1), np.array(R)


def _try(s, x, o, nu, mp, L):
    """g from rows with level <= L-1, m' from good rows with level <= L. Returns (g, mp) or None."""
    G, R = _table(s, o - 1, 0, L - 1)
    if not len(G):
        return None
    try:
        g = mulmod(solve_left(G, nu[1:o + 1] * IV[1:o + 1] % P)[None, :], R)[0]
    except AssertionError:
        return None
    if mp is None:
        T = (x * nu[:o] - nu[1:o + 1]) % P
        if T.any():
            G2, R2 = _table(s, o - 1, s.q + 1, L)
            if not len(G2):
                return None
            try:
                y = solve_left(G2, T)
            except AssertionError:
                return None
            mp = mulmod(y[None, :], R2)[0]
        else:
            mp = np.zeros(s.cap, dtype=DT)
    return g, mp


def stage(s, x, o, nu, mp=None):
    _ensure(s)
    if not MODE['on']:
        r = ORIG_STAGE(s, x, o, nu, mp)
        _after(s, r)
        return r
    lo = _rowlev(s, mp) if mp is not None else 1
    lo = max(lo, 1)
    hi = max(s.lev) + 1
    if _try(s, x, o, nu, mp, hi) is None:
        # should not happen (all rows allowed at hi); fall back to the original choice and report
        raise Fail('level-aware solve failed with all rows')
    while lo < hi:
        mid = (lo + hi) // 2
        if _try(s, x, o, nu, mp, mid) is not None:
            hi = mid
        else:
            lo = mid + 1
    g, mp2 = _try(s, x, o, nu, mp, hi)
    # replicate ORIG_STAGE with given g and mp
    m = np.zeros(s.cap, dtype=DT)
    v = o + 1
    if any((s.c[u] - x) % P == 0 for u in np.nonzero(mp2)[0]):
        raise Fail("node used")
    for u in np.nonzero(mp2)[0]:
        m[u] = int(mp2[u]) * pow(s.c[u] - x, -1, P) % P
        v = min(v, s.val[u])
    z = (int(nu[0]) + sum(int(m[u]) * s.z[u] for u in np.nonzero(m)[0])) % P
    zs = 1
    if s.linear:
        zs, z = z, 1
    if z == 0:
        raise Fail("z=0")
    n = s.n
    s.A[n] = (g + mulmod(m[None, :], s.A)[0]) % P * pow(z, -1, P) % P
    assert (sum(int(s.A[n, u]) * s.z[u] for u in range(n)) - x * zs) % P == 0 and not s.A[n, n:].any()
    assert s.linear or 2 * v >= o + 1
    r = (-m) % P
    r[n] = z
    s.c.append(x)
    s.z.append(zs)
    s.val.append(v)
    s.rows.append((o, nu[:o + 1].copy(), r, v))
    s.n += 1
    _after(s, r)
    return r


def _after(s, r):
    n = s.n - 1
    preds = np.nonzero(s.A[n, :n])[0]
    s.lev.append(1 + max((s.lev[u] for u in preds), default=-1))
    s.rowlev.append(_rowlev(s, r))


NL.stage = stage


def analyze(A, w, p, Dlist=None):
    s = len(A)
    Pg = [set(int(j) for j in np.nonzero(A[i, :i] % P)[0]) for i in range(s)]
    # prune dead stages and merge zero rows as in sched.graph
    Ad = {i: {j: 1.0 for j in Pg[i]} for i in range(s)}
    bl = [1.0 if int(x) % P else 0.0 for x in w]
    keep, PP, info = S.graph(s, Ad, bl, 0.0)
    lev = S.levels(PP)
    d = max(lev) + 1
    out = dict(p=p, stages=s, s_eff=len(PP), depth=d, sizes=[lev.count(L) for L in range(d)],
               dead=len(info['dead_removed']), zrows=len(info['zero_rows_merged']), W={})
    prev = None
    for D in sorted(Dlist or [d]):
        if D >= d:
            Wd, st, prof = S.min_width(PP, D, time_limit=TL['t'], ub_hint=prev)
            out['W'][D] = (Wd, st)
            prev = Wd
    return out


if __name__ == '__main__':
    from series import series_order
    T = plans.load()
    Dp = json.load(open(os.path.join(BUILD, 'dense_plans.json')))
    if os.environ.get('ORIG'):
        MODE['on'] = False
    for p in map(int, sys.argv[1:]):
        t = time.time()
        A, w, info = plans.method(p, T, Dp)
        t1 = time.time()
        o = [series_order(A, w, p, sd) for sd in (1, 2)]
        res = analyze(A, w, p, list(range(p, p + 31)))
        res['series_order'] = o
        res['build_s'] = round(t1 - t, 1)
        print(json.dumps(res), flush=True)
