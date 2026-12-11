#!/usr/bin/env python3
"""Independent check of realization/parallel/conjecture/NOTES.md (checker A, 2026-12-11).

Own code: rooted trees, elementary weights, caterpillar (word) conditions, GBS construction,
schedule checks.  Exact rational arithmetic throughout (Fraction for the GBS tableau; the
61-digit decimal entries of the numerical tableau are exact rationals too, handled as
integers over a common power of ten).

Usage: python3 check_conj.py ../../parallel/conjecture/methods
"""
import sys
import os
import re
from fractions import Fraction
from decimal import Decimal
from itertools import product

# ---------------------------------------------------------------- reading
def read_tableau(path):
    A, b, header = {}, {}, []
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        if line.startswith('#'):
            header.append(line)
            continue
        f = line.split()
        if f[0] == 'a':
            A[(int(f[1]), int(f[2]))] = f[3]
        elif f[0] == 'b':
            b[int(f[1])] = f[2]
        else:
            raise ValueError('bad line ' + line)
    s = max(max(i for i, _ in A), max(b))
    for (i, j) in A:
        assert j < i, 'not strictly lower triangular'
    return s, A, b, header

def to_frac(x):
    if '/' in x or re.fullmatch(r'-?\d+', x):
        return Fraction(x)
    return Fraction(Decimal(x))  # exact value of the decimal string

# ---------------------------------------------------------------- rooted trees
def trees_up_to(N):
    """trees[n] = list of rooted trees with n vertices, a tree = sorted tuple of children."""
    trees = {1: [()]}
    index = {(): (1, 0)}
    def forests(total, maxkey):
        # multisets of trees with total vertices 'total', children keys (n,idx) <= maxkey, nonincreasing
        if total == 0:
            yield ()
            return
        for n in range(min(total, maxkey[0]), 0, -1):
            top = maxkey[1] if n == maxkey[0] else len(trees[n]) - 1
            for k in range(top, -1, -1):
                for rest in forests(total - n, (n, k)):
                    yield (trees[n][k],) + rest
    for n in range(2, N + 1):
        lst = []
        for f in forests(n - 1, (n - 1, len(trees[n - 1]) - 1)):
            t = tuple(sorted(f, key=lambda u: index[u]))
            lst.append(t)
        assert len(set(lst)) == len(lst)
        trees[n] = lst
        for k, t in enumerate(lst):
            index[t] = (n, k)
    return trees

def order(t):
    return 1 + sum(order(u) for u in t)

def gamma(t):
    g = order(t)
    for u in t:
        g *= gamma(u)
    return g

def is_caterpillar(t):
    # at most one non-leaf child at every vertex (the trees that survive for y' = M(t) y)
    nonleaf = [u for u in t if u != ()]
    return len(nonleaf) <= 1 and all(is_caterpillar(u) for u in t)

# ---------------------------------------------------------------- elementary weights (generic ring)
class Weights:
    def __init__(self, s, A, b, zero, one):
        self.s, self.A, self.b, self.zero, self.one = s, A, b, zero, one
        self.rows = {}
        for (i, j), v in A.items():
            self.rows.setdefault(i, []).append((j, v))
        self.memoPhi, self.memoU = {}, {}
    def matvec(self, v):
        out = [self.zero] * self.s
        for i, lst in self.rows.items():
            acc = self.zero
            for j, a in lst:
                acc += a * v[j - 1]
            out[i - 1] = acc
        return out
    def U(self, t):  # A Phi(t)
        if t not in self.memoU:
            self.memoU[t] = self.matvec(self.Phi(t))
        return self.memoU[t]
    def Phi(self, t):
        if t not in self.memoPhi:
            v = [self.one] * self.s
            for u in t:
                w = self.U(u)
                v = [x * y for x, y in zip(v, w)]
            self.memoPhi[t] = v
        return self.memoPhi[t]
    def bphi(self, t):
        acc = self.zero
        for i, bi in self.b.items():
            acc += bi * self.Phi(t)[i - 1]
        return acc

# ---------------------------------------------------------------- levels and schedules
def levels(s, A):
    lev = [0] * (s + 1)
    for i in range(1, s + 1):
        deps = [j for (ii, j) in A if ii == i]
        lev[i] = 0 if not deps else 1 + max(lev[j] for j in deps)
    return lev[1:]

def check_schedule(s, A, steps, nsteps):
    assert len(steps) == s and steps[0] == 0
    assert all(0 <= k < nsteps for k in steps)
    for (i, j) in A:
        assert steps[j - 1] < steps[i - 1], ('dependency violated', i, j)
    widths = [steps.count(k) for k in range(nsteps)]
    return widths

# ---------------------------------------------------------------- GBS built from scratch
def gbs(ns):
    """Explicit midpoint rule with n steps of size 1/n (no smoothing), extrapolated in h^2."""
    r = len(ns)
    # extrapolation weights: sum_j g_j = 1, sum_j g_j n_j^(-2k) = 0, k = 1..r-1  (exact solve)
    M = [[Fraction(1, n ** (2 * k)) for n in ns] for k in range(r)]
    rhs = [Fraction(1)] + [Fraction(0)] * (r - 1)
    g = solve_exact(M, rhs)
    s = 1 + sum(n - 1 for n in ns)
    A = {}
    b = [Fraction(0)] * (s + 1)
    nxt = 2
    for n, gj in zip(ns, g):
        h = Fraction(1, n)
        coef = {0: {}}           # coefficient dict (stage -> value) of y_m - y_0
        stage_of = {0: 1}        # stage holding y_m
        coef[1] = {1: h}
        for m in range(1, n):
            stage_of[m] = nxt
            for j, v in coef[m].items():
                if v != 0:
                    A[(nxt, j)] = v
            nxt += 1
            d = dict(coef[m - 1])
            d[stage_of[m]] = d.get(stage_of[m], 0) + 2 * h
            coef[m + 1] = d
        for j, v in coef[n].items():
            b[j] += gj * v
    return s, A, {i: b[i] for i in range(1, s + 1)}

def solve_exact(M, rhs):
    n = len(M)
    T = [row[:] + [r] for row, r in zip(M, rhs)]
    for c in range(n):
        p = next(i for i in range(c, n) if T[i][c] != 0)
        T[c], T[p] = T[p], T[c]
        for i in range(n):
            if i != c and T[i][c] != 0:
                f = T[i][c] / T[c][c]
                T[i] = [x - f * y for x, y in zip(T[i], T[c])]
    return [T[i][n] / T[i][i] for i in range(n)]

def rank_and_consistent(rows, rhs):
    """Exact Gaussian elimination; returns (rank of rows, rank of augmented)."""
    T = [list(r) + [v] for r, v in zip(rows, rhs)]
    m, n = len(T), len(T[0]) - 1
    rk, col = 0, 0
    piv_cols = []
    for col in range(n + 1):
        p = next((i for i in range(rk, m) if T[i][col] != 0), None)
        if p is None:
            continue
        T[rk], T[p] = T[p], T[rk]
        for i in range(m):
            if i != rk and T[i][col] != 0:
                f = T[i][col] / T[rk][col]
                T[i] = [x - f * y for x, y in zip(T[i], T[rk])]
        piv_cols.append(col)
        rk += 1
        if rk == m:
            break
    rankA = sum(1 for c in piv_cols if c < n)
    return rankA, rk

# ---------------------------------------------------------------- words (caterpillar conditions)
def words(maxlen):
    out = [()]
    for L in range(1, maxlen + 1):
        out += list(product('AC', repeat=L))
    return out

def quad_Q(w):
    """<Q_w>, Q_w = w(J, t) 1 (rightmost letter first): monomial coef * t^k."""
    coef, k = Fraction(1), 0
    for X in reversed(w):
        if X == 'C':
            k += 1
        else:
            coef /= (k + 1)
            k += 1
    return coef / (k + 1)

def word_tree(w):
    """The caterpillar tree whose elementary weight is b w 1."""
    t = ()
    for X in reversed(w):
        if X == 'C':
            t = tuple(sorted(t + ((),), key=repr))
        else:
            t = (t,)
    return t

# ================================================================ main
def main(mdir):
    out = []
    def say(*a):
        msg = ' '.join(str(x) for x in a)
        print(msg, flush=True)
        out.append(msg)

    NT = 11
    trees = trees_up_to(NT)
    counts = [len(trees[n]) for n in range(1, NT + 1)]
    say('rooted trees per order 1..11:', counts)
    oeis = [1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842]  # A000081, n = 1..11
    assert counts == oeis, 'tree counts differ from A000081'
    say('cumulative through order 10:', sum(counts[:10]), '; through order 11:', sum(counts))
    say('caterpillar trees per order:', [sum(is_caterpillar(t) for t in trees[n]) for n in range(1, NT + 1)])

    # ------------------------------------------------ (1) GBS(2,4,6,8,10), exact
    say('\n=== (1) s26_p10_d10_gbs246810_exact.txt ===')
    s, Araw, braw, header = read_tableau(os.path.join(mdir, 's26_p10_d10_gbs246810_exact.txt'))
    A = {k: to_frac(v) for k, v in Araw.items()}
    b = {k: to_frac(v) for k, v in braw.items()}
    assert all(v != 0 for v in A.values())
    say('stages', s, '; nonzero a_ij', len(A), '; nonzero b_i', sum(1 for v in b.values() if v != 0))
    sg, Ag, bg = gbs([2, 4, 6, 8, 10])
    same = (sg == s and Ag == A and all(bg[i] == b.get(i, 0) for i in range(1, s + 1)))
    say('identical (entry by entry, same stage order) to my own GBS(2,4,6,8,10) construction:', same)
    W = Weights(s, A, b, Fraction(0), Fraction(1))
    for n in range(1, NT + 1):
        defects = [W.bphi(t) - Fraction(1, gamma(t)) for t in trees[n]]
        nz = sum(1 for d in defects if d != 0)
        mx = max(abs(d * gamma(t)) for d, t in zip(defects, trees[n]))
        mn = min(abs(d * gamma(t)) for d, t in zip(defects, trees[n]))
        say(f'order {n:2d}: {len(trees[n]):5d} trees, conditions violated (exactly): {nz:5d}, '
            f'max |gamma b.Phi - 1| = {float(mx):.3e}, min {float(mn):.3e}')
    lev = levels(s, A)
    depth = max(lev) + 1
    say('levels by stage:', lev)
    say('level sizes:', [lev.count(k) for k in range(depth)], '; depth', depth)
    hdr = ' '.join(header)
    m = re.search(r'steps by stage \[([^\]]*)\]', hdr)
    steps = [int(x) for x in m.group(1).split(',')]
    widths = check_schedule(s, A, steps, 10)
    say('header schedule valid (every a_ij != 0 has step(j) < step(i)); widths per step 0..9:', widths,
        '; processors', max(widths))
    # my own McNaughton wrap-around for the chains (stage 1 at step 0; steps 1..9 = 9 slots per processor)
    chains = []
    starts = {2: 2, 4: 3, 6: 6, 8: 11, 10: 18}
    for n in [10, 8, 6, 4, 2]:
        chains.append(list(range(starts[n], starts[n] + n - 1)))
    T, P = 9, 3
    mysteps = [0] * s
    mysteps[0] = 0
    proc, slot = 0, 0
    assign = {}
    for ch in chains:
        L = len(ch)
        if slot + L <= T:
            for k, st in enumerate(ch):
                assign[st] = (proc, slot + k)
            slot += L
        else:
            tail = T - slot           # last 'tail' tasks at the end of this processor
            head = L - tail           # first 'head' tasks at the start of the next one
            for k in range(head):
                assign[ch[k]] = (proc + 1, k)
            for k in range(tail):
                assign[ch[head + k]] = (proc, slot + k)
            proc, slot = proc + 1, head
        if slot == T:
            proc, slot = proc + 1, 0
    for st, (pp, sl) in assign.items():
        mysteps[st - 1] = sl + 1
    assert max(pp for pp, _ in assign.values()) < P
    w2 = check_schedule(s, A, mysteps, 10)
    say('my McNaughton schedule: steps by stage', mysteps, '; widths', w2, '; processors', max(w2),
        '; equals header schedule:', mysteps == steps)
    # positive control and truncation tests (remark (3))
    say('\nTruncation tests: weights d on a prefix of the stages (exact linear algebra)')
    def trunc_test(stage_set, p_target, which):
        idx = sorted(stage_set)
        rows, rhs = [], []
        for n in range(1, p_target + 1):
            for t in trees[n]:
                if which == 'lin' and not is_caterpillar(t):
                    continue
                ph = W.Phi(t)
                rows.append([ph[i - 1] for i in idx])
                rhs.append(Fraction(1, gamma(t)))
        rA, rAug = rank_and_consistent(rows, rhs)
        return len(rows), len(idx), rA, rAug
    for maxlev, p_t, which in [(7, 8, 'cl'), (8, 9, 'cl'), (8, 9, 'lin'), (8, 8, 'cl')]:
        st = [i + 1 for i in range(s) if lev[i] <= maxlev]
        nc, ns_, rA, rAug = trunc_test(st, p_t, which)
        say(f'  stages with level <= {maxlev} ({ns_} stages), {"classical" if which=="cl" else "linear"} order {p_t}: '
            f'{nc} conditions, rank {rA}, augmented rank {rAug} -> {"solvable" if rA == rAug else "NOT solvable"}')
    for maxstep, p_t, which in [(8, 9, 'cl'), (8, 9, 'lin')]:
        st = [i + 1 for i in range(s) if steps[i] <= maxstep]
        nc, ns_, rA, rAug = trunc_test(st, p_t, which)
        say(f'  stages at schedule steps <= {maxstep} ({ns_} stages), {"classical" if which=="cl" else "linear"} order {p_t}: '
            f'{nc} conditions, rank {rA}, augmented rank {rAug} -> {"solvable" if rA == rAug else "NOT solvable"}')

    # ------------------------------------------------ (2) 28-stage linear order 10
    say('\n=== (2) s28_p10lin_d10_w333333333_gbs46810_k28.txt ===')
    s, Araw, braw, header = read_tableau(os.path.join(mdir, 's28_p10lin_d10_w333333333_gbs46810_k28.txt'))
    A = {k: to_frac(v) for k, v in Araw.items()}
    b = {k: to_frac(v) for k, v in braw.items()}
    say('stages', s, '; stored a_ij', len(A), '; zero among them', sum(1 for v in A.values() if v == 0),
        '; b_i stored', len(b))
    small = sorted((abs(v), k) for k, v in A.items())[:5]
    say('five smallest |a_ij|:', [(k, f'{float(v):.3e}') for v, k in small])
    say('max |a_ij| = %.4f, max |b_i| = %.4f' % (max(abs(float(v)) for v in A.values()),
                                                 max(abs(float(v)) for v in b.values())))
    c = [sum((v for (i, j), v in A.items() if i == r), Fraction(0)) for r in range(1, s + 1)]
    say('c (first 4):', [f'{float(x):.3e}' for x in c[:4]])
    # common power-of-ten scale: all entries are k / 10^E exactly
    E = 0
    for v in list(A.values()) + list(b.values()):
        d, a2, a5 = v.denominator, 0, 0
        while d % 2 == 0:
            d //= 2; a2 += 1
        while d % 5 == 0:
            d //= 5; a5 += 1
        assert d == 1, 'denominator not of the form 2^a 5^b'
        E = max(E, a2, a5)
    D = 10 ** E
    assert all((v * D).denominator == 1 for v in list(A.values()) + list(b.values()))
    Ai = {k: int(v * D) for k, v in A.items()}
    bi = {k: int(v * D) for k, v in b.items()}
    Wi = Weights(s, Ai, bi, 0, 1)   # integers; Phi(t) has scale D^(|t|-1), b.Phi scale D^|t|
    say(f'entries handled exactly as integers over 10^{E}')
    # linear order via words
    maxw = 10
    worst = {}
    cv = Wi.matvec([1] * s)
    for w in words(maxw):
        v = [1] * s
        for X in reversed(w):
            if X == 'A':
                v = Wi.matvec(v)
            else:
                v = [x * y for x, y in zip(cv, v)]
        val = Fraction(sum(bi[i] * v[i - 1] for i in bi), D ** (len(w) + 1))
        ex = quad_Q(w)
        assert ex == Fraction(1, gamma(word_tree(w)))
        rel = abs(val / ex - 1)
        L = len(w) + 1
        worst[L] = max(worst.get(L, 0), rel)
    for L in sorted(worst):
        say(f'linear (word) conditions of order {L:2d} ({2 ** (L - 1)} words): max |b w 1 / <Q_w> - 1| = {float(worst[L]):.3e}')
    # classical conditions (all trees)
    for n in range(1, NT + 1):
        rels = []
        for t in trees[n]:
            val = Fraction(Wi.bphi(t), D ** n)
            rels.append((abs(val * gamma(t) - 1), is_caterpillar(t)))
        mc = max(r for r, cat in rels if cat)
        nonc = [r for r, cat in rels if not cat]
        mn = max(nonc) if nonc else Fraction(0)
        nfail = sum(1 for r in nonc if r > Fraction(1, 10 ** 30))
        say(f'order {n:2d}: max rel. defect caterpillar trees {float(mc):.3e}; other trees {float(mn):.3e} '
            f'({nfail} of {len(nonc)} non-caterpillar trees above 1e-30)')
    lev = levels(s, A)
    depth = max(lev) + 1
    say('levels by stage (a_ij counted as nonzero if stored nonzero):', lev)
    say('level sizes:', [lev.count(k) for k in range(depth)], '; depth', depth)
    m = re.search(r'levels \[([^\]]*)\]', ' '.join(header))
    hl = [int(x) for x in m.group(1).split(',')]
    say('equal to header levels:', hl == lev)
    widths = check_schedule(s, A, lev, depth)
    say('levels as schedule: widths', widths, '; processors', max(widths))
    # same with a_21 treated as zero (it is 2.9e-74)
    A2 = {k: v for k, v in A.items() if abs(v) > Fraction(1, 10 ** 50)}
    lev2 = levels(s, A2)
    say('levels with entries below 1e-50 dropped:', [lev2.count(k) for k in range(max(lev2) + 1)])
    # truncation test for linear order 9 on levels <= 8 (high precision numerics, mpmath)
    import mpmath
    mpmath.mp.dps = 150
    Wm = Weights(s, {k: mpmath.mpf(Fraction(v).numerator) / Fraction(v).denominator for k, v in A.items()},
                 {k: mpmath.mpf(Fraction(v).numerator) / Fraction(v).denominator for k, v in b.items()},
                 mpmath.mpf(0), mpmath.mpf(1))
    for maxlev, p_t in [(8, 9), (7, 8)]:
        idx = [i + 1 for i in range(s) if lev[i] <= maxlev]
        rows, rhs = [], []
        for n in range(1, p_t + 1):
            for t in trees[n]:
                if is_caterpillar(t):
                    ph = Wm.Phi(t)
                    g = gamma(t)   # rows scaled: gamma(t) d.Phi(t) = 1 (relative conditions)
                    rows.append([g * ph[i - 1] for i in idx])
                    rhs.append(mpmath.mpf(1))
        M = mpmath.matrix(rows)
        U, S, V = mpmath.svd_r(M)
        Sl = [S[i] for i in range(len(S))]
        tol = Sl[0] * mpmath.mpf(10) ** -40
        k = sum(1 for x in Sl if x > tol)
        # least-squares residual with the numerical rank k (gap check printed)
        y = U.T * mpmath.matrix(rhs)
        rr = mpmath.sqrt(mpmath.mpf(0) + (mpmath.norm(mpmath.matrix(rhs)) ** 2 - sum(y[i] ** 2 for i in range(k))))
        say(f'  linear order {p_t} with weights on levels <= {maxlev} ({len(idx)} stages, {len(rows)} conditions): '
            f'numerical rank {k} (sigma_k/sigma_1 = {mpmath.nstr(Sl[k-1]/Sl[0], 3)}, '
            f'next {mpmath.nstr(Sl[k]/Sl[0], 3) if k < len(Sl) else "-"}), least-squares residual (2-norm of gamma d.Phi - 1) {mpmath.nstr(rr, 3)}, rows {len(rows)}')
    return out

if __name__ == '__main__':
    mdir = sys.argv[1] if len(sys.argv) > 1 else '../../parallel/conjecture/methods'
    main(mdir)
