"""Check B, order 100: own implementation of the recipe of cgpt/order100/README.md (and construct.py, read but
neither run nor imported), carried out in a ring: residues modulo a prime, or real balls.

Mode 'select' works modulo 1000003 (the README's selection prime) and records every pivot decision (independent
rows, pivot columns, trial columns of the preparations, rank-gain tests).  Mode 'mod P' and mode 'arb BITS' replay
the same formulas with these decisions fixed.  The exact rational method is defined by the formulas and the
decisions; see NOTES.md for why every replay that succeeds (all divisions by units) computes its reduction
(resp. an enclosure of it).

Exact data are carried along where they are cheap: the exact nodes, the moment rows of all stages that are not
preparations or derived from a preparation, and the exact weights of all structural combinations.  Mode 'select'
checks over Q the identities that are not true by construction (section 'exact checks' of the log).

Usage:
  python3 build100.py select OUTDIR SEED.json DATADIR
  python3 build100.py mod P OUTDIR SEED.json DATADIR
  python3 build100.py arb BITS OUTDIR SEED.json DATADIR [DECIMALS FACTORS.zip]
Writes OUTDIR/choices.json (select), OUTDIR/tableau_<ring>.txt (mod), OUTDIR/state_<ring>.pkl (data for the
comparisons, arb), and prints the checks.
"""
import hashlib
import json
import os
import pickle
import sys
import time
from math import factorial
from random import Random

from flint import fmpq as Q

import compare
import engine50
from rings import ModP, Ball, pivots

SEL = 1000003
NORDER = 49
MUT = {}            # mutations for the negative controls (negative100.py); empty in all real runs
T0 = time.time()


def log(*a):
    print('[%7.1fs]' % (time.time() - T0), *a, flush=True)


# ---------------------------------------------------------------- exact helpers
def evq(x, k):
    x = Q(x)
    return [x ** i for i in range(k + 1)]


def Jq(f):
    return [f[i + 1] / (i + 1) for i in range(len(f) - 1)]


def multq(f, x):
    return [f[i + 1] - x * f[i] for i in range(len(f) - 1)]


def pmulq(a, b):
    r = [Q(0)] * (len(a) + len(b) - 1)
    for i, s in enumerate(a):
        for j, t in enumerate(b):
            r[i + j] += s * t
    return r


def psi_moments(pool, high):
    """psi(t^i) = int_0^1 pi(1-t) t^i dt, pi(t) = prod (t - y): expand pi(1-t) by repeated multiplication."""
    W = [Q(1)]
    for y in pool:
        W = pmulq(W, [1 - Q(y), Q(-1)])        # factor (1 - t) - y
    return [sum((w / (i + j + 1) for j, w in enumerate(W)), Q(0)) for i in range(high + 1)]


class NoPreparation(Exception):
    pass


class Choices:
    def __init__(self, mode, data=None):
        self.mode = mode
        self.d = {} if data is None else data
        self.used = set()

    def get(self, key, compute):
        key = json.dumps(key)
        if self.mode == 'select':
            val = compute()
            if key in self.d:
                assert self.d[key] == val, ('inconsistent choice', key)
            self.d[key] = val
        else:
            val = self.d[key]           # KeyError: replay diverged (fail fast)
        self.used.add(key)
        return val


# ---------------------------------------------------------------- the system of signed stages
class System:
    """Stages with node x (exact), degree k, valuation bound v, moment row f (ring; exact copy fq when cheap),
    combinations g (integration predecessor) and m (multiplication predecessor) of earlier signed rows."""

    def __init__(self, R, ch, linear, name):
        self.R, self.ch, self.linear, self.name = R, ch, linear, name
        self.x, self.xr, self.k, self.v = [], [], [], []
        self.f, self.fq = [], []
        self.g, self.m, self.gq, self.mq = [], [], [], []
        self.kind, self.mask, self.rows, self.z = [], [], [], []
        self.draw = 0
        self.cache = {}
        self.coincident = []
        self.exact_override = {}          # stage -> exact support mask (warm opening)
        self.nchecks = 0
        self.add(Q(0), 65, [self.R(t) for t in evq(0, 65)], 66, [], [], fq=evq(0, 65), kind='origin')

    # ---- moments in the ring
    def Ji(self, f):
        return [f[i + 1] * self.R(Q(1, i + 1)) for i in range(len(f) - 1)]

    def mult(self, f, xr):
        return [f[i + 1] - xr * f[i] for i in range(len(f) - 1)]

    def node(self):
        self.draw += 1
        return Q(self.draw, 1009)

    def add(self, x, k, f, v, g, m, fq=None, gq=None, mq=None, kind='stage'):
        R = self.R
        i = len(self.x)
        x = Q(x)
        xr = R(x)
        assert len(f) == k + 1 and (fq is None or len(fq) == k + 1)
        assert 0 < v <= k + 1 or i == 0
        assert self.linear or 2 * v >= k + 1
        for comb in (g, m):
            for j, w in comb:
                assert 0 <= j < i and self.k[j] >= k - 1, (self.name, i, j)
        if not self.linear:
            for j, w in m:
                assert self.v[j] >= v, (self.name, i, j)
        # both predecessor identities on every monomial, in the ring
        if i and k:
            for comb, target in ((g, self.Ji(f)), (m, self.mult(f, xr))):
                rep = [R.zero] * k
                for j, w in comb:
                    fj = self.f[j]
                    for h in range(k):
                        rep[h] += w * fj[h]
                assert all(R.eq(a, b) for a, b in zip(rep, target)), (self.name, i, kind, 'identity')
                self.nchecks += 1
        # structural support: the stage itself and the supports of all rows in m (zero weights included)
        support = 1 << i
        for j, w in m:
            support |= self.mask[j]
        # signed row: r_i = delta_i - mm,  mm_j = (sum_w m_w r_w)_j / (x - x_j)
        mm = [R.zero] * i
        for j, w in m:
            rj = self.rows[j]
            for h in range(len(rj)):
                t = rj[h]
                if not R.isz(t):
                    mm[h] += w * t
        for j in range(i):
            if support >> j & 1:
                if self.x[j] == x:
                    # Lemma A needs c_j != x on the support of m'; record for an exact check
                    self.coincident.append((i, j))
                    assert R.isz(mm[j]) or (R.kind == 'ball' and mm[j].contains(0))
                    mm[j] = R.zero
                else:
                    mm[j] = mm[j] * R.inv(xr - self.xr[j])
            else:
                assert R.isz(mm[j]) or (R.kind == 'ball' and mm[j].contains(0)), (self.name, i, j, 'outside support')
                mm[j] = R.zero
        zi = f[0]
        for j in range(i):
            if not R.isz(mm[j]):
                zi += mm[j] * self.z[j]
        if not self.linear and i:
            assert R.nz(zi), (self.name, i, 'z = 0')
        self.x.append(x); self.xr.append(xr); self.k.append(k); self.v.append(v)
        self.f.append(f); self.fq.append(fq)
        self.g.append(list(g)); self.m.append(list(m)); self.gq.append(gq); self.mq.append(mq)
        self.kind.append(kind); self.mask.append(support)
        self.rows.append([-t for t in mm] + [R.one]); self.z.append(zi)
        # cache: a canonical basis changes only if the new row qualifies and the basis was not full
        self.cache = {key: b for key, b in self.cache.items()
                      if key[0] > k or key[1] > v or len(b[0]) == key[0] + 1}
        return i

    # ---- the canonical basis of the rows of degree >= k and valuation >= v (chosen modulo SEL)
    def basis(self, k, v):
        if (k, v) not in self.cache:
            ids_all = [j for j in range(len(self.x)) if self.k[j] >= k and self.v[j] >= v]

            def compute():                 # mode select only: the ring is the selection ring
                S = self.R
                assert S.kind == 'mod' and S.p == SEL
                rows = [self.f[j][:k + 1] for j in ids_all]
                if not rows:
                    return [[], []]
                picks = pivots(S, [list(c) for c in zip(*rows)])
                ids = [ids_all[t] for t in picks]
                cols = pivots(S, [self.f[j][:k + 1] for j in ids])
                return [ids, cols]
            ids, cols = self.ch.get(['basis', self.name, k, v, len(self.x)], compute)
            assert set(ids) <= set(ids_all) and len(ids) == len(cols)
            b = [self.f[j][:k + 1] for j in ids]
            inv = self.R.minv([[r[c] for c in cols] for r in b]) if ids else []
            self.cache[k, v] = (ids, b, cols, inv)
        return self.cache[k, v]

    def rank(self, k, v):
        return len(self.basis(k, v)[0])

    def fit(self, target, v):
        ids, b, cols, inv = self.basis(len(target) - 1, v)
        assert len(cols) == len(target), 'fit: basis not full'
        w = self.R.mmul([[target[c] for c in cols]], inv)[0]
        return list(zip(ids, w))

    def prep(self, x, k, trials, v, advance=None, kind='prep'):
        """trials: list of (ring list, selection-ring list) of length k+1."""
        R = self.R
        xr = R(x)
        ids, L, cols, inv = self.basis(k - 1, v)
        L = [r[:k] for r in L]
        other = [c for c in range(k) if c not in cols]
        T = [t for t, ts in trials]
        G = [self.Ji(t) for t in T]
        M = [self.mult(t, xr) for t in T]
        q = len(T)
        wg = R.mmul([[r[c] for c in cols] for r in G], inv, len(ids))
        wm = R.mmul([[r[c] for c in cols] for r in M], inv, len(ids))
        a = [R.one] + [R.zero] * (q - 1)
        nst = len(self.x)
        if other:
            wgL = R.mmul(wg, L, k)
            wmL = R.mmul(wm, L, k)
            E = [[G[t][c] - wgL[t][c] for c in other] for t in range(q)]
            F = [[M[t][c] - wmL[t][c] for c in other] for t in range(q)]
            C = [list(col) for col in zip(*[E[t] + F[t] for t in range(q)])]    # 2|other| x q
            h = len(C)

            def compute():
                return [j + 1 for j in pivots(R, [row[1:] for row in C])]
            jj = self.ch.get(['prep', self.name, nst, k, str(x)], compute)
            if len(jj) != h:
                raise NoPreparation((k, len(ids), q, len(jj)))
            Cinv = R.minv([[C[r][j] for j in jj] for r in range(h)])
            u = R.mmul(Cinv, [[C[r][0]] for r in range(h)], 1)
            for t, j in enumerate(jj):
                a[j] = -u[t][0]
            for r in range(h):
                s = R.zero
                for j in range(q):
                    s += C[r][j] * a[j]
                assert R.eq(s, R.zero), 'residual equation'
        f = [R.zero] * (k + 1)
        for t in range(q):
            if not R.isz(a[t]):
                for j in range(k + 1):
                    f[j] += a[t] * T[t][j]
        if advance is not None:
            _, bas, D, inverse = self.basis(advance, v)
            y = f[:advance + 1]
            proj = R.mmul(R.mmul([[y[c] for c in D]], inverse), bas, advance + 1)[0] if D else [R.zero] * (advance + 1)
            residual = [s - t for s, t in zip(y, proj)]

            def compute():
                return any(R.nz(t) for t in residual)
            gain = self.ch.get(['gain', self.name, nst, k, advance], compute)
            if not gain:
                raise NoPreparation('no rank gain')
        g = [(ids[r], sum((a[t] * wg[t][r] for t in range(q)), R.zero)) for r in range(len(ids))]
        mm = [(ids[r], sum((a[t] * wm[t][r] for t in range(q)), R.zero)) for r in range(len(ids))]
        i = self.add(x, k, f, min(v or k + 1, k + 1), g, mm, kind=kind)
        return i, a

    def coefficients(self, k):
        ids, b, cols, inv = self.basis(k, 0)
        assert len(cols) == k + 1
        n = len(self.x)
        rows = [self.rows[j] + [self.R.zero] * (n - 1 - j) for j in ids]
        return self.R.mmul(inv, rows, n)

    def assemble(self):
        """Generalized A (rows (g + mA) with the unscaled z), by A = r^{-1} (Gw r), r unit lower triangular."""
        R = self.R
        n = len(self.x)
        full = [r + [R.zero] * (n - len(r)) for r in self.rows]
        GR = []
        for i in range(n):
            row = [R.zero] * n
            for j, w in self.g[i]:
                if R.isz(w):
                    continue
                for h, t in enumerate(self.rows[j]):
                    if not R.isz(t):
                        row[h] += w * t
            GR.append(row)
        A = tri_solve(R, full, GR)
        for i in range(n):
            for j in range(i, n):
                assert R.isz(A[i][j]) or (R.kind == 'ball' and A[i][j].contains(0))
            s = R.zero
            for j in range(i):
                s += A[i][j] * self.z[j]
            assert R.eq(s, self.z[i] * self.xr[i]), (self.name, i, 'row sum')
        return A


def tri_solve(R, L, Y):
    """Solve L X = Y with L unit lower triangular (lists), by blocks."""
    n = len(L)
    if R.kind == 'mod':
        X = R.mat(L).solve(R.mat(Y))
        return R.lists(X)

    def rec(lo, hi, rhs):
        m = hi - lo
        if m <= 16:
            out = [list(r) for r in rhs]
            for i in range(m):
                for j in range(i):
                    a = L[lo + i][lo + j]
                    if not a.is_zero():
                        out[i] = [b - a * w for b, w in zip(out[i], out[j])]
            return out
        cut = m // 2
        top = rec(lo, lo + cut, rhs[:cut])
        L21 = R.mat([r[lo:lo + cut] for r in L[lo + cut:hi]])
        low = R.mat(rhs[cut:]) - L21 * R.mat(top)
        return top + rec(lo + cut, hi, R.lists(low))
    return rec(0, n, Y)


# ---------------------------------------------------------------- the pipeline (README, item 3)
def pipeline(s, q, K, v, stop, seed, warm=None, info=None):
    R = s.R
    high = K + 12
    rng = Random(seed)
    if warm is None:
        assert not s.linear and s.k[-1] == q + 1
        h = q + 1
        fs = {h: s.f[-1]}
        qs = None
        for n in range(h + 1, high + 1):
            r = rng.randrange(1, 999)
            fs[n] = [R(r)] + [R(j + 1) * t for j, t in enumerate(fs[n - 1])]
    else:
        h = warm.k[-1]
        qs = {h: list(warm.f[-1])}
        for n in range(h + 1, high + 1):
            qs[n] = [Q(rng.randrange(1, 999))] + [(j + 1) * t for j, t in enumerate(qs[n - 1])]
        fs = {n: [R(t) for t in f] for n, f in qs.items()}
    stages = {} if warm is not None else {(h, h): (len(s.x) - 1, [Q(1)])}
    front = q
    struct_checks = 0
    for n in range(h + 1, high + 1):
        count = n - front
        xs = [s.node() for _ in range(count)]
        xr = [R(x) for x in xs]
        moments = [fs[n]]
        for x in xr[:0:-1]:
            moments.insert(0, s.mult(moments[0], x))
        if qs is not None:
            momq = [qs[n]]
            for x in xs[:0:-1]:
                momq.insert(0, multq(momq[0], x))
        pol = [Q(1)]
        ps = {}
        for i in range(n, front, -1):
            ps[i] = pol
            x = xs[i - front - 1]
            pol = [a - x * b for a, b in zip([Q(0)] + pol, pol + [Q(0)])]
        for i, x, f in zip(range(front + 1, n + 1), xs, moments):
            if stop():
                return info
            k = min(i, K)
            f = f[:k + 1]
            fq = momq[i - front - 1][:k + 1] if qs is not None else None
            gq = None
            if k - 1 <= front:
                g = s.fit(s.Ji(f), v)
                gkind = 'fit'
            elif warm is not None and front < h:
                gq = [(j, w) for j, w in warm.fit(k - 1, 0, Jq(fq))]
                g = [(j, R(w)) for j, w in gq]
                gkind = 'warmfit'
            else:
                gq = []
                der = ps[i]
                for u in range(len(ps[i])):
                    n0 = n - 1 - u
                    a = der[:]
                    combo = [Q(0)] * len(der)
                    for index in range(i - 1, n0 + 1):
                        row, b = stages[n0, index]
                        assert len(b) == len(a) and b[-1] == 1
                        coef = a[-1]
                        if MUT.get('struct') and n == MUT['struct'] and index == i - 1 and u == 0:
                            coef = 2 * coef
                        gq.append((row, coef))
                        for hh in range(len(b)):
                            combo[hh] += coef * b[hh]
                        a = [a[hh] - coef * b[hh] for hh in range(len(a) - 1)]
                    assert a == [] and combo == der     # exact: P_i^(u) = sum coef * P_{n0,index}
                    struct_checks += 1
                    der = [j * y for j, y in enumerate(der) if j]
                g = [(j, R(w)) for j, w in gq]
                gkind = 'struct'
            if i == front + 1:
                m = s.fit(s.mult(f, R(x)), v)
                mq, mkind = None, 'fit'
            else:
                m = [(last, R.one)]
                mq, mkind = [(last, Q(1))], 'prev'
            last = s.add(x, k, f, min(v or k + 1, k + 1), g, m, fq=fq, gq=gq, mq=mq,
                         kind='pipe:' + gkind + ':' + mkind)
            stages[n, i] = last, ps[i]
            if info is not None:
                info['layers'].setdefault(n, []).append(last)
            if warm is not None and front < h:
                warm._add(xs[i - front - 1], k, fq, k + 1, [], [])
        while front < K and s.rank(front + 1, v) == front + 2:
            front += 1
        if front >= h and front + 1 < K and 0 < front + 2 - s.rank(front + 1, v) <= 1 and not stop():
            for grade in range(min(n + 1, K), front + 1, -1):
                deficit = grade - s.rank(grade - 1, v)
                if 2 * deficit >= grade:
                    continue
                x = Q(s.draw + 1, 1009)
                Tq = [[Q(rng.randrange(1, 999)) for _ in range(grade + 1)]]
                Tq += [[Q(int(i == j)) for j in range(grade + 1)] for i in range(grade + 1)]
                try:
                    s.prep(x, grade, [([R(t) for t in r], None) for r in Tq], v, advance=front + 1, kind='fill')
                except NoPreparation:
                    if info is not None:
                        info['fill_failed'].append((len(s.x), grade))
                    continue
                s.draw += 1
                if info is not None:
                    info['fill'].append(len(s.x) - 1)
                while front < K and s.rank(front + 1, v) == front + 2:
                    front += 1
                break
        if info is not None:
            info['front'].append((n, front, len(s.x)))
            info['struct_checks'] = struct_checks
    raise ValueError('pipeline did not finish')


# ---------------------------------------------------------------- predictor (README rows 1-2)
def predictor(R, ch, seed_rows, m=10, cut=9):
    s = System(R, ch, False, 'forward')
    for j in range(1, len(seed_rows)):
        d = seed_rows[j]
        x = Q(d['x'])
        fq = [Q(t) for t in d['f']]
        gq = [(i, Q(w)) for i, w in d['g']]
        mq = [(i, Q(w)) for i, w in d['m']]
        s.add(x, d['k'], [R(t) for t in fq], d['v'], [(i, R(w)) for i, w in gq], [(i, R(w)) for i, w in mq],
              fq=fq, gq=gq, mq=mq, kind='seed')
    marks = [j for j, d in enumerate(seed_rows) if d['v'] >= 25]
    assert len(marks) == 6 and marks[0] == 0
    for j in marks[1:]:
        assert s.k[j] >= 24 and s.v[j] >= 25 and not seed_rows[j]['m'] and s.fq[j][0] == 1
    for i in range(7):
        x = Q(i + 1, 1031)
        fq = evq(x, 24)
        f = [R(t) for t in fq]
        s.add(x, 24, f, 25, s.fit(s.Ji(f), 0), [], fq=fq, mq=[], kind='eval24')
    rng = Random(23)
    npre = 0
    while s.rank(24, 25) < 25:
        k = 25
        Tq = [[Q(rng.randrange(1, 999)) for _ in range(k + 1)]]
        Tq += [[Q(int(i == j)) for j in range(k + 1)] for i in range(k + 1)]
        s.prep(s.node(), k, [([R(t) for t in r], None) for r in Tq], 25, kind='prep25')
        npre += 1
    log('forward: seed', len(seed_rows), 'stages; 7 evaluations; preparations at degree 25:', npre,
        '; stages', len(s.x))
    K = NORDER - 1
    info = {'layers': {}, 'fill': [], 'fill_failed': [], 'front': []}
    pipeline(s, 24, K, 25, lambda: s.rank(K - 1, 25) >= K - cut and s.rank(K, 25) + 2 * m >= K + 1, 17,
             info=info)
    prefix = len(s.x)
    log('forward prefix', prefix, 'fill stages', info['fill'], 'failed fills', info['fill_failed'],
        'structural polynomial checks', info.get('struct_checks'))
    ys = [Q(j + 1, 1033) for j in range(m)]
    E = [evq(y, K) for y in ys]
    T = [Jq(evq(y, K + 1)) for y in ys]
    pre = {}
    for j in reversed(range(m)):
        trials = [T[j]] + T[:j] + E[:j]
        pre[j] = s.prep(s.node(), K, [([R(t) for t in r], None) for r in trials], 25, kind='prep48')
    evals, reps, repsq = [], [], []
    for j, y in enumerate(ys):
        h, w = pre[j]
        g = {h: R.one}
        for coeff, rep in zip(w[1:j + 1], reps):
            for i, t in rep.items():
                g[i] = g.get(i, R.zero) - coeff * t
        for coeff, i in zip(w[j + 1:], evals):
            g[i] = g.get(i, R.zero) - coeff
        reps.append(g)
        fq = evq(y, K + 1)
        evals.append(s.add(y, K + 1, [R(t) for t in fq], K + 2, list(g.items()), [], fq=fq, mq=[], kind='eval49'))
    H = s.coefficients(K)
    log('forward: stages', len(s.x), 'evaluations', evals)
    return s, [0] + evals, {'prefix': prefix, 'pre': [pre[j][0] for j in range(m)], 'evals': evals,
                            'npre25': npre, 'info': info, 'marks_seed': marks}


# ---------------------------------------------------------------- correction (README, "Joining the two blocks")
def warm_opening(datadir):
    w = engine50.System(29, linear=True)
    data = json.load(open(os.path.join(datadir, 'initial.json')))
    for x, o, f, _ in data[1:]:
        w.stage(Q(x), o, [Q(t) for t in f], 0)
    for grp in [(6, 6, 1), (6, 7, 2), (7, 7, 1), (7, 8, 2), (8, 8, 1), (8, 9, 2), (8, 10, 3), (9, 11, 3), (9, 12, 4)]:
        w.layer(*grp, 0)
    return w


def exact_supports(w):
    """Signed rows of the warm opening over Q (Lemma A, linear form): r_i = delta_i - mm; their supports."""
    rows = [[Q(1)]]
    for i in range(1, len(w.k)):
        mm = [Q(0)] * i
        for j, a in (w.m[i] or []):
            for h, t in enumerate(rows[j]):
                mm[h] += a * t
        for j in range(i):
            if mm[j] != 0:
                assert w.x[j] != w.x[i], ('coincident node in support', i, j)
                mm[j] /= (w.x[i] - w.x[j])
        rows.append([-t for t in mm] + [Q(1)])
    return [sum(1 << j for j, t in enumerate(r) if t != 0) for r in rows], rows


def correction(R, ch, pool, datadir, I=10, cut=9, tag=''):
    s = System(R, ch, True, 'adjoint' + tag)
    k = 98 - NORDER
    warm = warm_opening(datadir)
    masks, _ = exact_supports(warm)
    for j in range(1, len(warm.k)):
        fq = list(warm.f[j])
        gq = list(warm.g[j] or [])
        mq = list(warm.m[j] or [])
        s.add(warm.x[j], warm.k[j], [R(t) for t in fq], warm.v[j], [(i, R(a)) for i, a in gq],
              [(i, R(a)) for i, a in mq], fq=fq, gq=gq, mq=mq, kind='warm')
        assert masks[j] & ~s.mask[j] == 0
        s.mask[j] = masks[j]
    nwarm = len(warm.k)
    q = next(j for j in range(k) if s.rank(j, 0) < j + 1) - 1
    info = {'layers': {}, 'fill': [], 'fill_failed': [], 'front': []}
    pipeline(s, q, k, 0, lambda: s.rank(k - 1, 0) >= k - cut and s.rank(k, 0) + 2 * I + 1 >= k + 1, 31, warm,
             info=info)
    prefix = len(s.x)
    log('adjoint: warm opening', nwarm, 'rows, dense front', q, '; prefix', prefix, 'fill', info['fill'],
        'failed fills', info['fill_failed'], 'structural polynomial checks', info.get('struct_checks'))
    xs = [Q(i + 1, 1039) for i in range(I)]
    psq = [psi_moments(pool, k + I)]
    for x in reversed(xs):
        psq.insert(0, multq(psq[0], x))
    if MUT.get('psi'):
        psq[-1][3] += 1
        for j in range(I - 1, -1, -1):
            psq[j] = multq(psq[j + 1], xs[j])
    fsq = [psq[0][:k + 1]] + [Jq(f[:k + 2]) for f in psq[1:]]
    pre = {}
    for j in reversed(range(1, I + 1)):
        trials = [fsq[j]] + fsq[:j] + [f[:k + 1] for f in psq[1:j]]
        pre[j] = s.prep(s.node(), k, [([R(t) for t in r], None) for r in trials], 0, kind='cprep')
    bottom, wb = s.prep(s.node(), k, [([R(t) for t in fsq[0]], None)], 0, kind='cbase')
    assert all(R.isz(t) for t in wb[1:]) and len(wb) == 1
    s.fq[bottom] = fsq[0]                       # a single trial without free columns: f = psi_0 exactly
    last = bottom
    reps = [{bottom: R.one}]
    chain = []
    if MUT.get('chain_node'):
        xs = [xs[0] + Q(1, 7919)] + xs[1:]
    for j, x in enumerate(xs, 1):
        h, w = pre[j]
        g = {h: R.one}
        for coeff, rep in zip(w[1:j + 1], reps):
            for i, t in rep.items():
                g[i] = g.get(i, R.zero) - coeff * t
        for coeff, i in zip(w[j + 1:], chain):
            g[i] = g.get(i, R.zero) - coeff
        reps.append(g)
        fq = psq[j][:k + 2]
        last = s.add(x, k + 1, [R(t) for t in fq], k + 2, list(g.items()), [(last, R.one)], fq=fq,
                     mq=[(last, Q(1))], kind='chain')
        chain.append(last)
    Ht = s.coefficients(k)
    zeros = [j for j in range(len(s.x)) if not (s.mask[last] >> j & 1)]
    observed = [j for j, t in enumerate(s.rows[last]) if R.isz(t)]
    if R.kind == 'mod':
        assert zeros == observed, (zeros, observed)      # every other terminal entry is a nonzero residue
    else:
        assert all(R.nz(t) for j, t in enumerate(s.rows[last]) if j not in zeros)
    return s, zeros, {'prefix': prefix, 'pre': [pre[j][0] for j in range(1, I + 1)], 'bottom': bottom,
                      'chain': chain, 'info': info, 'nwarm': nwarm, 'front0': q, 'psi': psq, 'xs': xs}


# ---------------------------------------------------------------- Theorem E (join)
def vand(R, xs, k):
    return [[R(Q(x) ** i) for i in range(k)] for x in xs]


def join(R, s, idx, pool, t):
    n, e = NORDER, 98 - NORDER
    N, L = len(s.x), len(t.x)
    TOT = N + (len(pool) - len(idx)) + L
    L1 = N + len(pool) - len(idx)
    X = [1 - x for x in t.x]
    Z = R.zero
    H = s.coefficients(n - 1)                              # 49 x N
    z = s.z
    B = [[Z] * N] + [[w * R(Q(1, d + 1)) for w in H[d]] for d in range(n)]
    B = [[w * z[j] for j, w in enumerate(row)] for row in B]                 # physical columns
    Ag = s.assemble()
    zinv = [R.inv(t) for t in z]
    a = [[Ag[i][j] * z[j] * zinv[i] for j in range(N)] for i in range(N)]
    ys = pool[:len(idx)]
    assert [s.x[i] for i in idx] == ys
    lag0 = R.minv(vand(R, ys, len(ys)))
    YV = R.mmul(vand(R, ys, n + 1), B, N)
    diff = [[a[i][j] - YV[r][j] for j in range(N)] for r, i in enumerate(idx)]
    corr = R.mmul(lag0, diff, N)
    for r in range(len(ys)):
        B[r] = [u + w for u, w in zip(B[r], corr[r])]
    newp = pool[len(idx):]
    extra = R.mmul(vand(R, newp, n + 1), B, N)
    pad = lambda row: row + [Z] * (TOT - len(row))
    B = [pad(r) for r in B]
    rowsA = [pad(r) for r in a] + [pad(r) for r in extra]
    ix = list(idx) + list(range(N, L1))
    D = [[w * R(j) for w in B[j]] for j in range(1, n + 1)]                 # Y' coefficients, 49 x TOT
    lag = R.minv(vand(R, pool, len(pool)))
    F = R.mmul(vand(R, pool, n), D, TOT)
    F = [[-w for w in row] for row in F]
    for r, c in enumerate(ix):
        F[r][c] += R.one
    VXD = R.mmul(vand(R, X, n), D, TOT)
    VXlag = R.mmul(vand(R, X, len(pool)), lag, len(pool))
    VXlagF = R.mmul(VXlag, F, TOT)
    G = [[-u - w for u, w in zip(r1, r2)] for r1, r2 in zip(VXD, VXlagF)]
    for s_ in range(L):
        G[s_][L1 + L - 1 - s_] += R.one
    rho = t.rows[L - 1]
    zeta, pis = [], []
    for s_, (x, r) in enumerate(zip(X, rho)):
        pi = Q(1)
        for y in pool:
            pi *= x - y
        pis.append(pi)
        if pi != 0:
            zeta.append(r * R.inv(R(pi)))
        else:
            assert not (t.mask[L - 1] >> s_ & 1), 'H3: pi(X_s) = 0 but rho_s not structurally zero'
            zeta.append(R.one)
        assert R.nz(zeta[-1]), ('zeta', s_)
    G = [[w * zeta[s_] for w in row] for s_, row in enumerate(G)]
    Wm = [[R(Q(factorial(i) * factorial(kk), factorial(i + kk + 2))) for kk in range(len(pool))] for i in range(e + 1)]
    W = R.mmul(Wm, lag, len(pool))
    Ht = t.coefficients(e)                                                  # 50 x L
    HtT = [list(col) for col in zip(*Ht)]                                   # L x 50
    tA = t.assemble()
    tAT = [list(col) for col in zip(*tA)]
    add = R.mmul(HtT, R.mmul(W, F, TOT), TOT)
    add2 = R.mmul(tAT, G, TOT)
    VXB = R.mmul(vand(R, X, n + 1), B, TOT)
    zi = [R.inv(w) for w in zeta]
    top = [[u + (v1 + v2) * zi[s_] for u, v1, v2 in zip(VXB[s_], add[s_], add2[s_])] for s_ in range(L)]
    A = rowsA + top[::-1]
    quadm = [[R(Q(1, kk + 1)) for kk in range(len(pool))]]
    quad = R.mmul(quadm, lag, len(pool))
    qF = R.mmul(quad, F, TOT)[0]
    tzG = R.mmul([list(t.z)], G, TOT)[0]
    b = [sum((B[r][j] for r in range(len(B))), Z) + qF[j] + tzG[j] for j in range(TOT)]
    nodes = list(s.x) + list(newp) + X[::-1]
    return A, b, nodes, {'zeta': zeta, 'pi': pis, 'X': X, 'L1': L1}


# ---------------------------------------------------------------- driver
def tableau_checks(R, A, b, nodes, order=100):
    n = len(b)
    upper = all(R.isz(A[i][j]) or (R.kind == 'ball' and A[i][j].contains(0)) for i in range(n) for j in range(i, n))
    rowsum = all(R.eq(sum(A[i][:i], R.zero), R(nodes[i])) for i in range(n))
    c = [R(x) for x in nodes]
    powers = [R.one] * n
    defects = []
    for d in range(order + 1):
        val = R(d + 1) * sum((u * w for u, w in zip(b, powers)), R.zero) - R.one
        defects.append(val)
        powers = [u * w for u, w in zip(powers, c)]
    return upper, rowsum, defects


def main():
    mode = sys.argv[1]
    if mode == 'select':
        R = ModP(SEL)
        out, seedf, datadir = sys.argv[2:5]
        ch = Choices('select')
    elif mode == 'mod':
        R = ModP(int(sys.argv[2]))
        out, seedf, datadir = sys.argv[3:6]
        ch = Choices('replay', json.load(open(os.path.join(out, 'choices.json'))))
    elif mode == 'arb':
        R = Ball(int(sys.argv[2]))
        out, seedf, datadir = sys.argv[3:6]
        ch = Choices('replay', json.load(open(os.path.join(out, 'choices.json'))))
    else:
        raise ValueError(mode)
    log('ring', R.name)
    seed_rows = json.load(open(seedf))['stages']
    # pool and the two correction runs (README: the terminal zeros decide two marks)
    m, I = 10, 10
    pool0 = [Q(0)] + [Q(j + 1, 1033) for j in range(m)]
    required = []
    for trial in range(2):
        ys = pool0 + required
        ys += [Q(j + 1, 1049) for j in range(NORDER + 1 - I - len(ys))]
        assert len(set(ys)) == len(ys) == NORDER + 1 - I
        t, zeros, cinfo = correction(R, ch, ys, datadir, I, 9, tag='-pilot' if trial == 0 else '')
        log('correction trial', trial, ': stages', len(t.x), 'structural terminal zeros (one-based, node)',
            [(j + 1, str(t.x[j])) for j in zeros])
        if all(1 - t.x[j] in ys for j in zeros):
            break
        assert trial == 0
        required = [1 - t.x[j] for j in zeros if 1 - t.x[j] not in pool0]
    pool = ys
    log('pool (40 marks):', [str(y) for y in pool])
    s, idx, pinfo = predictor(R, ch, seed_rows, m, 9)
    A, b, nodes, jinfo = join(R, s, idx, pool, t)
    upper, rowsum, defects = tableau_checks(R, A, b, nodes)
    log('stages: predictor', len(s.x), '+ evaluations', len(pool) - len(idx), '+ correction', len(t.x), '=', len(b))
    log('strictly lower triangular:', upper, '; c = A1 equals the designed nodes:', rowsum)
    if R.kind == 'mod':
        first = next((d for d, v in enumerate(defects) if not R.isz(v)), None)
        log('bush conditions (d+1) b.c^d - 1: first nonzero residue at d =', first, '; value', int(defects[first]))
        name = os.path.join(out, f'tableau_mod_{R.p}.txt')
        with open(name, 'w') as fh:
            print('# Order 100. Coefficients', f'modulo {R.p}', file=fh)
            for i, row in enumerate(A):
                for j in range(i):
                    if int(row[j]):
                        print('a', i + 1, j + 1, int(row[j]), file=fh)
            for i, w in enumerate(b):
                print('b', i + 1, int(w), file=fh)
        log('wrote', name, 'sha256', hashlib.sha256(open(name, 'rb').read()).hexdigest())
    else:
        log('bush conditions (d+1) b.c^d - 1 contain 0 for d <= 99:', all(v.contains(0) for v in defects[:100]))
        log('101 b.c^100 - 1 =', defects[100].str(25))
    # summary of the data
    summary = {
        'forward': {'kinds': s.kind, 'k': s.k, 'v': s.v, 'x': [str(x) for x in s.x], 'g': [[j for j, w in c] for c in s.g],
                    'm': [[j for j, w in c] for c in s.m], 'mask': [str(t) for t in s.mask],
                    'coincident': s.coincident, 'z_nonzero': [R.nz(t) for t in s.z],
                    'pinfo': {k_: v_ for k_, v_ in pinfo.items() if k_ != 'info'},
                    'layers': {str(k_): v_ for k_, v_ in pinfo['info']['layers'].items()},
                    'fill': pinfo['info']['fill'], 'fill_failed': pinfo['info']['fill_failed'],
                    'front': pinfo['info']['front']},
        'adjoint': {'kinds': t.kind, 'k': t.k, 'v': t.v, 'x': [str(x) for x in t.x], 'g': [[j for j, w in c] for c in t.g],
                    'm': [[j for j, w in c] for c in t.m], 'mask': [str(u) for u in t.mask],
                    'coincident': t.coincident, 'z_nonzero': [R.nz(u) for u in t.z],
                    'cinfo': {k_: (v_ if k_ not in ('psi', 'xs', 'info') else None) for k_, v_ in cinfo.items()},
                    'layers': {str(k_): v_ for k_, v_ in cinfo['info']['layers'].items()},
                    'fill': cinfo['info']['fill'], 'fill_failed': cinfo['info']['fill_failed'],
                    'front': cinfo['info']['front'], 'zeros': zeros,
                    'rho_nonzero': [R.nz(u) for u in t.rows[-1]]},
        'pool': [str(y) for y in pool], 'idx': idx, 'nodes': [str(x) for x in nodes],
        'pi_zero': [j for j, p in enumerate(jinfo['pi']) if p == 0],
    }
    tag = R.name.replace(' ', '_')
    json.dump(summary, open(os.path.join(out, f'summary_{tag}.json'), 'w'))
    if mode == 'select':
        json.dump(ch.d, open(os.path.join(out, 'choices.json'), 'w'))
        log('choices recorded:', len(ch.d))
        compare.exact_checks(s, log)
        compare.exact_checks(t, log)
        log('coincident nodes in an m-support: forward', s.coincident, 'adjoint', t.coincident)
    else:
        log('choices used:', len(ch.used), 'of', len(ch.d))
        assert len(ch.used) == len(ch.d)
    if R.kind == 'ball' and len(sys.argv) > 6:
        compare.compare_factors((s, t), sys.argv[7], log)
        compare.compare_decimals(A, b, nodes, sys.argv[6], log)
    if R.kind == 'ball' and os.environ.get('DUMP_FACTORS'):
        # own factor rows in the archive's layout (midpoints, DUMP_FACTORS significant digits) for taylor100.py
        nd = int(os.environ['DUMP_FACTORS'])
        worst = R.zero
        for side, sy, kdeg in (('forward', s, NORDER - 1), ('adjoint', t, 98 - NORDER)):
            def dd(v):
                nonlocal worst
                r = v.rad() / max(R.one, abs(v.mid()))
                if r > worst:
                    worst = r
                return v.mid().str(nd, radius=False)
            with open(os.path.join(out, f'own_{side}.moves'), 'w') as fh:
                for i in range(len(sy.x)):
                    print(json.dumps([str(sy.x[i]), dd(sy.f[i][0]), [[j, dd(w)] for j, w in sy.g[i] if not w.is_zero()],
                                      [[j, dd(w)] for j, w in sy.m[i] if not w.is_zero()]]), file=fh)
                ids, _, _, inv = sy.basis(kdeg, 0)
                print(json.dumps([ids, [[dd(w) for w in row] for row in inv]]), file=fh)
        log('dumped own factor rows with', nd, 'digits; max relative radius of the dumped values', worst.str(3))
    if R.kind == 'ball' and os.environ.get('TAYLOR'):
        # Taylor test of the rebuilt ordinary tableau (ball midpoints) in this precision, see taylor100.py
        import taylor100
        from flint import arb_mat
        seed_, deg_ = map(int, os.environ['TAYLOR'].split(':'))
        taylor100.DEG = deg_
        n = len(b)
        Am = arb_mat(n, n)
        for i in range(n):
            for j in range(i):
                Am[i, j] = A[i][j].mid()
        bm = arb_mat([[t.mid() for t in b]])
        log('Taylor test of the rebuilt ordinary tableau (midpoints), precision', R.bits)
        taylor100.report(taylor100.Ordinary(Am, bm), n, seed_, 'rebuilt ordinary tableau: ')
    if R.kind == 'ball' and False:
        state = {'A': [[t.str(int(R.bits * 0.3), radius=True) for t in row[:i]] for i, row in enumerate(A)],
                 'b': [t.str(int(R.bits * 0.3), radius=True) for t in b], 'nodes': [str(x) for x in nodes]}
        pickle.dump(state, open(os.path.join(out, f'tableau_{tag}.pkl'), 'wb'))
        stage = {}
        for name_, sy in (('forward', s), ('adjoint', t)):
            stage[name_] = [{'x': str(sy.x[i]), 'f0': sy.f[i][0].str(60), 'g': [(j, w.str(60)) for j, w in sy.g[i]],
                             'm': [(j, w.str(60)) for j, w in sy.m[i]]} for i in range(len(sy.x))]
        log('wrote ball tableau')
    log('ring checks of predecessor identities:', s.nchecks + t.nchecks, 'DONE')


if __name__ == '__main__':
    main()
