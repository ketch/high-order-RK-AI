"""Own reimplementation (check B) of the stage-data recipe of cgpt/order60: exact-arithmetic version.

Written from cgpt/order60/README.md and from reading (not running or importing) cgpt/order60/*.py and
cgpt/order50/moments.py.  Reuses engine.py of check B for layers, extend and fits.  Provides Grid
(nodes 1/181, 2/181, ... drawn deterministically; cached spaces) and with_kinds, which build60.py uses.

Its Realizer solves the preparations EXACTLY over Q.  That is correct but slow: the heights of the
preparation data grow quickly (a single 14x14 lower preparation took 30 s, the 28x28 upper ones did not
finish in an hour), so the check uses build60.py + rrealizer.py + ringla.py instead, where the
preparations are defined implicitly by their pivot choices and evaluated in each ring.  main() here is
kept for reference; it was not used for the results.

Usage (not used for the results): python3 engine60.py OUT.json DATADIR
"""
import json
import os
import sys
import time

from flint import fmpq as Q, fmpq_mat as Mat, nmod_mat

from engine import System, Jf, tmul, evf, eta_moments, Missing, first_basis

PR = 1000000007
T0 = time.time()


def log(*a):
    print('[%7.1fs]' % (time.time() - T0), *a, flush=True)


def res(t):
    t = Q(t)
    d = int(t.q) % PR
    assert d != 0, 'denominator divisible by the selection prime'
    return int(t.p) * pow(d, -1, PR) % PR


def mod_pivots(rows):
    """Pivot columns of the reduced row echelon form modulo PR (greedy independent columns)."""
    if not rows or not rows[0]:
        return []
    M = nmod_mat([[res(t) for t in r] for r in rows], PR)
    R, rk = M.rref()
    out = []
    for i in range(rk):
        out.append(next(j for j in range(R.ncols()) if int(R[i, j]) != 0))
    return out


class Grid(System):
    """Grid nodes, and a cache of the spaces (k, v).  The lexicographically first basis of the
    qualifying rows only changes when a qualifying row is appended to a space that is not yet full,
    so a cached space is dropped exactly then (as in the recipe); results are identical to the
    uncached System methods, only faster."""

    def __init__(self, seed, linear=False):
        self.cache = {}
        super().__init__(seed, linear)
        self.draw = 0

    def _add(self, x, k, f, v, g, m):
        super()._add(x, k, f, v, g, m)
        for key in list(self.cache):
            kk, vv = key
            if k >= kk and v >= vv and self.cache[key]['rank'] < kk + 1:
                del self.cache[key]

    def space(self, k, v):
        key = (k, v)
        if key not in self.cache:
            ids = self.ids(k, v)
            rows = [self.f[i][:k + 1] for i in ids]
            basis = first_basis(rows)
            ent = {'rank': len(basis), 'rows': rows}
            if basis:
                M = Mat([rows[i] for i in basis])
                R, r = M.rref()
                cols = [next(j for j in range(k + 1) if R[i, j] != 0) for i in range(r)]
                S = Mat([[M[i, j] for j in cols] for i in range(r)])
                ent.update(ids=[ids[i] for i in basis], M=M, cols=cols, Sinv=S.inv())
            self.cache[key] = ent
        return self.cache[key]

    def fit(self, k, v, target):
        ent = self.space(k, v)
        if ent['rank'] == 0:
            if any(t != 0 for t in target):
                raise Missing()
            return []
        M, cols, r = ent['M'], ent['cols'], ent['rank']
        w = Mat([[target[j] for j in cols]]) * ent['Sinv']
        w = [w[0, i] for i in range(r)]
        for j in range(k + 1):
            if sum((w[i] * M[i, j] for i in range(r)), Q(0)) != target[j]:
                raise Missing()
        return [(ent['ids'][i], w[i]) for i in range(r) if w[i] != 0]

    def full(self, k, v):
        return self.space(k, v)['rank'] == k + 1

    def U(self, k, v):
        from engine import kernel
        ent = self.space(k, v)
        if 'U' not in ent:
            ent['U'] = kernel(ent['rows'], k + 1)
        return ent['U']

    def node(self):
        while True:
            self.draw += 1
            x = Q(self.draw, 181)
            if x not in self.x:
                return x


def matmul(a, b):
    """Product of rational matrices given as lists of lists (via fmpq_mat)."""
    if not a or not b:
        return [[] for _ in a]
    P = Mat(a) * Mat(b)
    return [[P[i, j] for j in range(P.ncols())] for i in range(P.nrows())]


def solve_right(X, Lsq):
    """W with W Lsq = X, exactly over Q; Lsq must be square and nonsingular over Q
    (fmpq_mat.solve raises ZeroDivisionError for a singular matrix)."""
    if not X:
        return []
    alg = os.environ.get('SOLVE_ALG', 'inv')
    if alg == 'inv':
        W = Mat(X) * Mat(Lsq).inv()            # inv raises ZeroDivisionError if singular
    else:
        W = Mat(Lsq).transpose().solve(Mat(X).transpose(), algorithm=None if alg == 'default' else alg).transpose()
    assert W * Mat(Lsq) == Mat(X)
    return [[W[i, j] for j in range(W.ncols())] for i in range(W.nrows())]


def inv_exact(a):
    M = Mat(a)
    W = M.inv()          # raises ZeroDivisionError if singular over Q
    return [[W[i, j] for j in range(W.ncols())] for i in range(W.nrows())], None


class Realizer:
    """Data-level version of the recipe's Realizer, exact over Q."""

    def __init__(self, s, K, vmin):
        self.s, self.K, self.vmin = s, K, vmin
        assert all(s.v[j] >= vmin for j in range(len(s.k)) if s.k[j] >= K - 1)
        self.order = [j for j in range(len(s.k)) if s.k[j] >= K - 1 and s.v[j] >= vmin]
        self.rows = {j: s.f[j][:min(K, s.k[j]) + 1] for j in self.order}
        self.evals = {}
        self.cert = []

    def basis(self, grade, need_inverse=False):
        ids = [j for j in self.order if self.s.k[j] >= grade]
        S = [self.rows[j][:grade + 1] for j in ids]
        picks = mod_pivots([list(col) for col in zip(*S)])      # independent rows (pivots of S^T)
        L = [S[i] for i in picks]
        cols = mod_pivots(L)
        Lsq = [[L[a][c] for c in cols] for a in range(len(L))]
        inv = inv_exact(Lsq)[0] if need_inverse else None
        return [ids[i] for i in picks], L, cols, Lsq, inv

    def append(self, x, k, f, g, m, kind):
        s = self.s
        v = min([k + 1] + [s.v[j] for j, _ in m])
        if not s.linear:
            assert 2 * v >= k + 1 and v >= self.vmin
        s._add(x, k, list(f), v, [(j, w) for j, w in g if w != 0], [(j, w) for j, w in m if w != 0])
        s.kind[len(s.k) - 1] = kind
        i = len(s.k) - 1
        self.order.append(i)
        self.rows[i] = list(f)
        return i

    def prep(self, x, T):
        k = self.K
        ids, L, cols, Lsq, _ = self.basis(k - 1)
        q = len(T)
        G = [Jf(t)[:k] for t in T]                         # T_t(J .) on P_{k-1}
        M = [tmul(t, x)[:k] for t in T]                    # T_t((t-x) .) on P_{k-1}
        wg = solve_right([[r[c] for c in cols] for r in G], Lsq)
        wm = solve_right([[r[c] for c in cols] for r in M], Lsq)
        free = [c for c in range(k) if c not in cols]
        a = [Q(1)] + [Q(0)] * (q - 1)
        info = {'x': str(x), 'k': k, 'q': q, 'rank': len(cols), 'free': len(free)}
        if free:
            wgL = matmul(wg, L)
            wmL = matmul(wm, L)
            E = [[G[t][c] - wgL[t][c] for c in free] for t in range(q)]
            F = [[M[t][c] - wmL[t][c] for c in free] for t in range(q)]
            C = [list(col) for col in zip(*[E[t] + F[t] for t in range(q)])]   # 2|free| x q
            h = 2 * len(free)
            picks = [j + 1 for j in mod_pivots([row[1:] for row in C])]
            assert len(picks) == h, ('certificate fails', k, q, len(free), len(picks))
            CD = Mat([[C[r][j] for j in picks] for r in range(h)])
            solm = CD.inv() * Mat([[C[r][0]] for r in range(h)])   # inv raises if singular over Q
            sol = [[solm[r, 0]] for r in range(h)]
            for t, j in enumerate(picks):
                a[j] = -sol[t][0]
            # exact: every residual equation holds
            for r in range(h):
                assert sum((C[r][j] * a[j] for j in range(q)), Q(0)) == 0
            info['CD_size'] = h
        f = [sum((a[t] * T[t][j] for t in range(q)), Q(0)) for j in range(k + 1)]
        g = [(ids[i], sum((a[t] * wg[t][i] for t in range(q)), Q(0))) for i in range(len(ids))]
        m = [(ids[i], sum((a[t] * wm[t][i] for t in range(q)), Q(0))) for i in range(len(ids))]
        idx = self.append(x, k, f, g, m, 'prep')
        self.cert.append(info)
        return idx, a

    def finish_predict(self, ys, draw):
        k = self.K
        n = len(ys)
        ints = [Jf(evf(y, k + 1)) for y in ys]
        es = [evf(y, k) for y in ys]
        preps = {}
        for j in reversed(range(n)):
            preps[j] = self.prep(draw(), [ints[j]] + ints[:j] + es[:j])
        introws = []
        for j, y in enumerate(ys):
            pre, w = preps[j]
            g = {pre: Q(1)}
            for h in range(j):
                for a, v in introws[h].items():
                    g[a] = g.get(a, Q(0)) - w[1 + h] * v
                a = self.evals[ys[h]]
                g[a] = g.get(a, Q(0)) - w[1 + j + h]
            introws.append(g)
            self.evals[y] = self.append(y, k + 1, evf(y, k + 1), list(g.items()), [], 'eval')
        ids, L, cols, Lsq, _ = self.basis(k)
        assert len(ids) == k + 1


def extend_stop(s, h, K, threshold, prev, stop):
    for n in range(h + 1, K + 12):
        nu = [Q(s.rng.randrange(1, 19))] + [(j + 1) * v for j, v in enumerate(prev)]
        fr = next(k - 1 for k in range(K + 2) if not s.full(k, threshold))
        xs = s.new_nodes(n - min(fr, K - 1))
        fs = [nu]
        for x in reversed(xs[1:]):
            fs.insert(0, tmul(fs[0], x))
        for i, (x, fn) in enumerate(zip(xs, fs)):
            if stop():
                return
            k = min(fr + 1 + i, K)
            s.stage(x, k, fn[:k + 1], threshold, i > 0)
        prev = nu


def with_kinds(s):
    s.kind = {}
    return s


def lower(datadir):
    s = with_kinds(Grid(3))
    data = json.load(open(f'{datadir}/open6.json'))
    for o, x, f, v in data['stages'][1:]:
        s.stage(Q(x), o, [Q(t) for t in f], v)
    for g in [(7, 8, 2), (8, 8, 1), (8, 9, 2), (8, 10, 3), (9, 11, 3), (9, 12, 4), (10, 13, 4), (11, 13, 4), (12, 13, 3)]:
        s.layer(*g, 7)
    assert len(s.k) == 41, len(s.k)
    r = Realizer(s, 13, 7)
    ys = [Q(i, 31) for i in range(1, 5)]
    r.finish_predict(ys, s.node)
    reuse = {Q(0): 0, **r.evals}
    ids, L, cols, Lsq, _ = r.basis(13)
    assert len(cols) == 14
    marks = [reuse[x] for x in reuse]
    log('lower: stages', len(s.k), 'marks', marks)
    return s, r, ids, marks


def upper(low, low_dense_ids, low_marks):
    s = with_kinds(Grid(31))
    s.draw = 60
    assert not set(range(1, 15)).intersection(low_marks)
    for j in range(1, len(low.k)):
        x = low.x[j]
        if j in low_marks:
            s._add(x, 14, evf(x, 14), 15, None, None); s.kind[j] = 'mark'
        elif j <= 14:
            s._add(x, 13, [Q(int(i == j - 1)) for i in range(14)], 0, None, None); s.kind[j] = 'slot'
        else:
            s._add(x, 0, [Q(0)], 0, None, None); s.kind[j] = 'unused'
    for g in [(14, 14, 3), (14, 14, 1), (15, 15, 1), (15, 15, 2), (15, 16, 2), (15, 17, 3)]:
        s.layer(*g, 15)
    assert len(s.k) == 61
    extend_stop(s, s.k[-1], 28, 15, s.f[-1], lambda: len(s.k) == 152)
    assert len(s.k) == 152
    r = Realizer(s, 28, 15)
    ys = [Q(i + 1, 37) for i in range(7)]
    r.finish_predict(ys, s.node)
    reuse = {Q(0): 0, **r.evals}
    assert len(s.k) == 166 and len(reuse) == 8
    ids, L, cols, Lsq, _ = r.basis(28)
    assert len(cols) == 29
    log('upper: stages', len(s.k), 'marks', list(reuse.values()))
    return s, r, ids, reuse


def correction_prefix(datadir):
    s = with_kinds(Grid(29, linear=True))
    data = json.load(open(f'{datadir}/initial.json'))
    for x, o, f, _ in data[1:]:
        s.stage(Q(x), o, [Q(t) for t in f], 0)
    for g in [(6, 6, 1), (6, 7, 2), (7, 7, 1), (7, 8, 2)]:
        s.layer(*g, 0)

    def stop():
        return 29 - len(first_basis([s.f[i][:29] for i in s.ids(28, 0)])) <= 6
    extend_stop(s, s.k[-1], 29, 0, s.f[-1], stop)
    log('correction prefix: stages', len(s.k))
    return s


def complete(s, ms, I):
    k = 29
    d = Q(23, 25)
    r = Realizer(s, k, 0)
    xs = [Q(3 * i + 7, 89) for i in range(I)]
    xp = [Q(3 * i + 5, 113) for i in range(I + 1)]
    assert not set(xs + xp).intersection(s.x) and len(set(xs + xp)) == 2 * I + 1
    ps = [eta_moments(ms, d, k + I)]
    for x in reversed(xs):
        ps.insert(0, tmul(ps[0], x))
    fs = [ps[0][:k + 1]] + [Jf(f[:k + 2]) for f in ps[1:]]
    source = {}
    for j in reversed(range(1, I + 1)):
        source[j] = r.prep(xp[j], [fs[j]] + fs[:j] + [f[:k + 1] for f in ps[1:j]])
    bottom, w = r.prep(xp[0], [fs[0]])
    rep = [{bottom: Q(1)}]
    last = bottom
    chain = []
    for j, x in enumerate(xs, 1):
        pre, w = source[j]
        g = {pre: Q(1)}
        for h in range(j):
            for a, v in rep[h].items():
                g[a] = g.get(a, Q(0)) - w[1 + h] * v
        for h, a in enumerate(chain):
            g[a] = g.get(a, Q(0)) - w[1 + j + h]
        rep.append(g)
        last = r.append(x, k + 1, ps[j][:k + 2], list(g.items()), [(last, Q(1))], 'chain')
        chain.append(last)
    s.kind[bottom] = 'bottom'
    ids, L, cols, Lsq, _ = r.basis(k)
    assert len(cols) == k + 1
    log('correction: stages', len(s.k), 'bottom', bottom, 'chain', chain)
    return r, ids, bottom, chain, xs, xp


def dump(s):
    def sp(c):
        return None if c is None else [[j, str(w)] for j, w in c]
    return [{'x': str(s.x[i]), 'k': s.k[i], 'f': [str(t) for t in s.f[i]], 'v': s.v[i],
             'g': sp(s.g[i]), 'm': sp(s.m[i]), 'kind': s.kind.get(i, 'stage')} for i in range(len(s.k))]


def main():
    out, datadir = sys.argv[1], sys.argv[2]
    low, rlow, low_ids, low_marks = lower(datadir)
    up, rup, up_ids, reuse = upper(low, low_ids, low_marks)
    corr = correction_prefix(datadir)
    assert len(corr.k) == 152
    d = Q(23, 25)
    ms = list(reuse)
    required = [Q(3, 55), Q(8, 113)]
    ms.extend(1 - d * x for x in required)
    for i in range(1, 100):
        if len(ms) == 30 - 7:
            break
        y = Q(2 * i + 1, 83)
        if y not in ms:
            ms.append(y)
    assert len(ms) == len(set(ms)) == 23
    rc, bt_ids, bottom, chain, xs, xp = complete(corr, ms, 7)
    assert len(corr.k) == 167
    json.dump({'lower': dump(low), 'upper': dump(up), 'correction': dump(corr),
               'lower_dense_ids': low_ids, 'lower_marks': low_marks,
               'upper_dense_ids': up_ids, 'upper_marks': list(reuse.values()),
               'pool': [str(x) for x in ms], 'bt_ids': bt_ids, 'bottom': bottom, 'chain': chain,
               'chain_nodes': [str(x) for x in xs], 'prep_nodes': [str(x) for x in xp],
               'scale': '23/25', 'n': 29, 'e': 29, 'I': 7,
               'certificates': {'lower': rlow.cert, 'upper': rup.cert, 'correction': rc.cert}},
              open(out, 'w'))
    log('wrote', out)


if __name__ == '__main__':
    if len(sys.argv) > 3 and sys.argv[3] == 'lower-only':
        lower(sys.argv[2])
    else:
        main()
