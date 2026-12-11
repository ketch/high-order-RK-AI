#!/usr/bin/env python3
"""Independent order-condition check of explicit Runge-Kutta tableaux (check A of realization/explicit33).

Written for this check; uses no tree tools of the author or of the project. Reads only the method file.

Notation. s = number of stages; A = (a_ij), b = (b_i); c = A 1 (the files give no c). For a rooted tree t:
|t| = number of vertices, gamma(t) = density, Y(t) = vector of stage elementary weights (Y(leaf) = 1,
Y([t1,..,tk]) = (A Y(t1)) * ... * (A Y(tk)) componentwise), Phi(t) = b . Y(t).
Relative defect delta(t) = gamma(t) Phi(t) - 1. Cancellation factor kappa(t) = gamma(t) Phi_abs(t), where
Phi_abs is Phi computed with |A| and |b|; a relative change u in every coefficient changes gamma*Phi by at most
about |t| u kappa(t) to first order.

Arithmetic: Arb ball arithmetic (python-flint) at PREC bits. Each stored decimal is converted exactly to a
rational number (fmpq) and then to a ball that contains it, so every printed defect is a rigorous enclosure of the
exact defect of the stored decimal tableau. The code stops if a ball is too wide to give 2 digits.

Usage:
  chk33.py FILE --full N --rand M --omin 15 --omax 34 --seed S [--prec BITS] [--out PREFIX]
           [--perturb a:i:j:delta | b:i:delta] [--round DIGITS] [--nokappa]
  --full N   : all rooted trees with at most N vertices
  --rand M   : M uniform random trees per order omin..omax (Nijenhuis-Wilf RANRUT, own code) plus 5 fixed shapes
"""
import argparse, math, random, sys, time, resource
from fractions import Fraction
from flint import arb, arb_mat, fmpq, fmpq_mat, ctx

A000081 = [0, 1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842, 4766, 12486, 32973, 87811, 235381, 634847, 1721159]


def log(*a):
    print(*a, flush=True)


def rss_gb():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss  # bytes on macOS, KB on Linux
    return r / (1 << 30) if sys.platform == 'darwin' else r / (1 << 20)


# ---------------------------------------------------------------- reading the tableau
def read_tableau(path):
    a, b = {}, {}
    for ln, line in enumerate(open(path), 1):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        f = line.split()
        if f[0] == 'a':
            assert len(f) == 4, (ln, line)
            i, j = int(f[1]), int(f[2])
            assert (i, j) not in a, ('duplicate a entry', i, j)
            a[(i, j)] = f[3]
        elif f[0] == 'b':
            assert len(f) == 3, (ln, line)
            i = int(f[1])
            assert i not in b, ('duplicate b entry', i)
            b[i] = f[2]
        else:
            raise ValueError('unknown line %d: %s' % (ln, line))
    s = max(b)
    assert sorted(b) == list(range(1, s + 1)), 'b indices are not 1..s'
    upper = [(i, j) for (i, j) in a if not (1 <= j < i <= s)]
    return s, a, b, upper


def sig_digits(x):
    m = x.lstrip('+-').lower().split('e')[0].replace('.', '').lstrip('0')
    return len(m)


def round_sig(fr, digits):
    """Round a Fraction to `digits` significant decimal digits (exact result as Fraction)."""
    if fr == 0:
        return fr
    e = math.floor(math.log10(abs(float(fr)))) if abs(float(fr)) > 0 else 0
    # correct e exactly
    while abs(fr) >= Fraction(10) ** (e + 1):
        e += 1
    while abs(fr) < Fraction(10) ** e:
        e -= 1
    scale = Fraction(10) ** (digits - 1 - e)
    return Fraction(round(fr * scale)) / scale


def to_fraction_tableau(s, a, b, perturb=None, rnd=None, randpert=None, pseed=0, prows=None):
    A = [[Fraction(0)] * s for _ in range(s)]
    for (i, j), v in a.items():
        A[i - 1][j - 1] = Fraction(v)
    B = [Fraction(b[i]) for i in range(1, s + 1)]
    if rnd:
        A = [[round_sig(x, rnd) for x in row] for row in A]
        B = [round_sig(x, rnd) for x in B]
    if randpert:
        U = Fraction(randpert)
        rr = random.Random(pseed)
        R = 10**12

        def jig(x):
            return x * (1 + U * Fraction(rr.randrange(-R, R + 1), R))
        if prows:
            rows = set(int(x) for x in prows.split(','))
            A = [[jig(x) for x in row] if i + 1 in rows else row for i, row in enumerate(A)]
            log('rows %s of A multiplied entrywise by 1 + %s r, r uniform in [-1, 1] (seed %d)' % (sorted(rows), randpert, pseed))
        else:
            A = [[jig(x) for x in row] for row in A]
            B = [jig(x) for x in B]
            log('every coefficient multiplied by 1 + %s r, r uniform in [-1, 1] (seed %d)' % (randpert, pseed))
    if perturb:
        p = perturb.split(':')
        if p[0] == 'a':
            i, j, d = int(p[1]), int(p[2]), Fraction(p[3])
            log('perturb a[%d,%d] = %.3e by %s' % (i, j, float(A[i - 1][j - 1]), p[3]))
            A[i - 1][j - 1] += d
        else:
            i, d = int(p[1]), Fraction(p[2])
            log('perturb b[%d] = %.3e by %s' % (i, float(B[i - 1]), p[2]))
            B[i - 1] += d
    return A, B


def arb_of(fr):
    return arb(fmpq(fr.numerator, fr.denominator))


# ---------------------------------------------------------------- trees
# A tree is the sorted tuple of its children; the leaf is ().
_ord, _gam = {(): 1}, {(): 1}


def order(t):
    r = _ord.get(t)
    if r is None:
        r = 1 + sum(order(x) for x in t)
        _ord[t] = r
    return r


def gamma(t):
    r = _gam.get(t)
    if r is None:
        r = order(t)
        for x in t:
            r *= gamma(x)
        _gam[t] = r
    return r


def canon(children):
    return tuple(sorted(children))


def tstr(t):
    return '*' if t == () else '[' + ','.join(tstr(x) for x in t) + ']'


def all_trees(N):
    """List of lists: T[n] = all rooted trees with n vertices, n = 1..N."""
    T = [[], [()]]
    flat = [()]          # all trees ordered by order
    start = [0, 0, 1]    # flat index where order n starts: start[n]; trees of order n in flat[start[n]:start[n+1]]
    for n in range(2, N + 1):
        out = []

        def forests(rem, maxpos, acc):
            if rem == 0:
                out.append(canon(flat[p] for p in acc))
                return
            hi = min(maxpos, start[rem + 1] - 1)
            for pos in range(hi, -1, -1):
                acc.append(pos)
                forests(rem - order(flat[pos]), pos, acc)
                acc.pop()

        forests(n - 1, len(flat) - 1, [])
        assert len(out) == len(set(out)) == A000081[n], (n, len(out))
        T.append(out)
        flat.extend(out)
        start.append(len(flat))
    return T


def ranrut(n, rng):
    """Uniform random unlabeled rooted tree with n vertices (Nijenhuis and Wilf, RANRUT)."""
    if n == 1:
        return ()
    t = TCOUNT
    r = rng.randrange((n - 1) * t[n])
    acc = 0
    for d in range(1, n):
        for j in range(1, (n - 1) // d + 1):
            acc += d * t[d] * t[n - j * d]
            if r < acc:
                t1 = ranrut(n - j * d, rng)
                t2 = ranrut(d, rng)
                return canon(t1 + (t2,) * j)
    raise AssertionError('RANRUT fell through')


def tree_counts(nmax):
    """Number of rooted trees t_n, by the recurrence (n-1) t_n = sum_d sum_j d t_d t_(n-jd)."""
    t = [0, 1]
    for n in range(2, nmax + 1):
        tot = sum(d * t[d] * t[n - j * d] for d in range(1, n) for j in range(1, (n - 1) // d + 1))
        assert tot % (n - 1) == 0
        t.append(tot // (n - 1))
    return t


TCOUNT = tree_counts(40)
assert TCOUNT[1:19] == A000081[1:19]


def chain(n):
    t = ()
    for _ in range(n - 1):
        t = (t,)
    return t


def fixed_shapes(n):
    leaf = ()
    shapes = [chain(n), canon([leaf] * (n - 1)), canon([leaf, chain(n - 2)]), (canon([leaf] * (n - 2)),)]
    if n >= 3:
        k = (n - 1) // 2
        shapes.append(canon([chain(k), chain(n - 1 - k)]))
    return shapes


# ---------------------------------------------------------------- evaluator
class Evaluator:
    """Holds A Y(t) for trees (as lists of arb) and evaluates gamma*Phi - 1."""

    def __init__(self, A, B, prec, chunk=4000, exact=False):
        self.s = len(B)
        self.prec = prec
        self.exact = exact
        ctx.prec = prec
        s = self.s
        conv = (lambda fr: fmpq(fr.numerator, fr.denominator)) if exact else arb_of
        self.mat = fmpq_mat if exact else arb_mat
        self.Am = self.mat(s, s)
        for i in range(s):
            for j in range(i):
                if A[i][j]:
                    self.Am[i, j] = conv(A[i][j])
        self.b = [conv(x) for x in B]
        self.zero = fmpq(0) if exact else arb(0)
        ones = self.mat(s, 1, [1] * s)
        c = self.Am * ones
        self.AY = {(): [c[i, 0] for i in range(s)]}
        bm = self.mat(1, s, self.b)
        bA = bm * self.Am
        self.bA = [bA[0, i] for i in range(s)]   # b^T A: Phi([u]) = (b^T A) Y(u) without storing A Y(u)
        self.chunk = chunk

    def Y(self, t):
        ch = t
        if not ch:
            return None
        y = self.AY[ch[0]]
        for x in ch[1:]:
            ax = self.AY[x]
            y = [u * v for u, v in zip(y, ax)]
        return y

    def phi(self, t):
        if t == ():
            return sum(self.b, self.zero)
        if len(t) == 1 and t[0] not in self.AY:
            u = t[0]
            yu = self.Y(u) if u else [1] * self.s
            return sum((x * y for x, y in zip(self.bA, yu)), self.zero)
        y = self.Y(t)
        return sum((bi * yi for bi, yi in zip(self.b, y)), self.zero)

    def add_AY(self, trees):
        """Compute and store A Y(t) for the given trees (their children must be stored)."""
        s = self.s
        trees = [t for t in trees if t not in self.AY]
        for k0 in range(0, len(trees), self.chunk):
            part = trees[k0:k0 + self.chunk]
            M = self.mat(s, len(part))
            for col, t in enumerate(part):
                y = self.Y(t)
                for i in range(s):
                    M[i, col] = y[i]
            P = self.Am * M
            for col, t in enumerate(part):
                self.AY[t] = [P[i, col] for i in range(s)]

    def defect(self, t):
        ctx.prec = self.prec
        return gamma(t) * self.phi(t) - 1


def fmt(x):
    """Midpoint of an arb as float string, with check that the ball is narrow."""
    m = float(x.mid())
    r = float(x.rad())
    return m, r


# ---------------------------------------------------------------- structure
def structure(s, A, B, upper, a, b):
    log('== structure')
    log('stages s = %d; a entries stored %d of %d below the diagonal; entries on or above the diagonal: %d'
        % (s, len(a), s * (s - 1) // 2, len(upper)))
    sd = [sig_digits(v) for v in list(a.values()) + list(b.values())]
    log('significant digits of stored entries: min %d, max %d' % (min(sd), max(sd)))
    nz = sum(1 for i in range(s) for j in range(i) if A[i][j] != 0)
    log('nonzero a_ij: %d; b_i = 0 exactly: %s' % (nz, [i + 1 for i in range(s) if B[i] == 0]))
    tiny = [(i + 1, j + 1, float(A[i][j])) for i in range(s) for j in range(i) if A[i][j] != 0 and abs(A[i][j]) < Fraction(1, 10**60)]
    log('nonzero a_ij with |a_ij| < 1e-60: %d (largest %.2e)' % (len(tiny), max([abs(x[2]) for x in tiny], default=0)))
    tinyb = [(i + 1, float(B[i])) for i in range(s) if B[i] != 0 and abs(B[i]) < Fraction(1, 10**60)]
    log('nonzero b_i with |b_i| < 1e-60: %s' % tinyb)
    c = [sum(row) for row in A]
    maxa = max(abs(x) for row in A for x in row)
    log('max |a_ij| = %.3e, max |b_i| = %.3e, sum b - 1 = %.3e' % (float(maxa), float(max(abs(x) for x in B)), float(sum(B) - 1)))
    log('c range [%.4f, %.4f]' % (float(min(c)), float(max(c))))
    # DJ-reducibility: stages that do not influence the output (no path to a stage with b != 0), exact zeros
    used = [B[i] != 0 for i in range(s)]
    for i in range(s - 1, -1, -1):
        if used[i]:
            for j in range(i):
                if A[i][j] != 0:
                    used[j] = True
    log('DJ-reducible (unused) stages, exact zeros: %s' % [i + 1 for i in range(s) if not used[i]])
    for tol in (1e-60, 1e-30, 1e-12):
        T = Fraction(tol)
        usedt = [abs(B[i]) > T for i in range(s)]
        for i in range(s - 1, -1, -1):
            if usedt[i]:
                for j in range(i):
                    if abs(A[i][j]) > T:
                        usedt[j] = True
        log('DJ-reducible stages when entries with |x| <= %.0e count as zero: %s' % (tol, [i + 1 for i in range(s) if not usedt[i]]))
    # identical rows / duplicated stages
    rows = {}
    dup = []
    for i in range(s):
        key = tuple(A[i])
        if key in rows:
            dup.append((rows[key] + 1, i + 1))
        rows[key] = i
    log('identical rows of A (exact): %s' % dup)
    # nearest pair of rows (relative max-norm distance), nearest nodes
    fl = [[float(x) for x in row] for row in A]
    best = (1e300, None)
    for i in range(s):
        for j in range(i):
            d = max(abs(fl[i][k] - fl[j][k]) for k in range(s))
            nrm = max(1.0, max(abs(x) for x in fl[i]), max(abs(x) for x in fl[j]))
            if d / nrm < best[0]:
                best = (d / nrm, (j + 1, i + 1))
    log('closest pair of rows of A: stages %s, relative max-norm distance %.3e' % (best[1], best[0]))
    cf = sorted((float(c[i]), i + 1) for i in range(s))
    gaps = sorted((cf[k + 1][0] - cf[k][0], cf[k][1], cf[k + 1][1]) for k in range(s - 1))
    log('smallest node gaps |c_i - c_j|: %s' % ['%.2e (%d,%d)' % g for g in gaps[:12]])
    # S-reducibility with tolerance: coarsest partition with equal class row sums
    for tol in (1e-40, 1e-20, 1e-10):
        part = s_partition(fl, A, s, tol)
        big = [p for p in part if len(p) > 1]
        log('S-reducibility, relative tolerance %.0e: %d classes; classes with > 1 stage: %s' % (tol, len(part), big))
    # row scalings
    log('== row scalings: rows with largest ||a_i||_1 / max(|c_i|, 1e-300) (cancellation in c_i = sum_j a_ij)')
    info = []
    for i in range(s):
        n1 = sum(abs(x) for x in A[i])
        info.append((float(n1) / max(abs(float(c[i])), 1e-300), i + 1, float(n1), float(max(abs(x) for x in A[i])), float(c[i]), float(B[i])))
    info.sort(reverse=True)
    log('  stage  ||a_i||_1/|c_i|   ||a_i||_1   max|a_ij|   c_i        b_i')
    for r in info[:25]:
        log('  %4d   %.3e      %.3e   %.3e   %+.4f   %+.3e' % (r[1], r[0], r[2], r[3], r[4], r[5]))
    return c


def s_partition(fl, A, s, tol):
    """Coarsest partition P of stages with: for classes I, J, sum_{j in J} a_ij equal for all i in I (tolerance)."""
    part = [list(range(s))]
    while True:
        newpart = []
        for cls in part:
            # signature of each stage: sums over each current class
            sig = []
            for i in cls:
                sig.append(tuple(sum(fl[i][j] for j in J) for J in part))
            groups = []
            for idx, i in enumerate(cls):
                for g in groups:
                    ref = sig[g[0][0]]
                    if all(abs(x - y) <= tol * max(1.0, abs(x), abs(y)) for x, y in zip(sig[idx], ref)):
                        g.append((idx, i))
                        break
                else:
                    groups.append([(idx, i)])
            newpart.extend([[i for _, i in g] for g in groups])
        if len(newpart) == len(part):
            return [[i + 1 for i in p] for p in newpart]
        part = newpart


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('file')
    ap.add_argument('--full', type=int, default=8)
    ap.add_argument('--rand', type=int, default=0)
    ap.add_argument('--omin', type=int, default=15)
    ap.add_argument('--omax', type=int, default=34)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--prec', type=int, default=1400)
    ap.add_argument('--perturb', default=None)
    ap.add_argument('--round', type=int, default=None)
    ap.add_argument('--nokappa', action='store_true')
    ap.add_argument('--randpert', default=None, help='relative random perturbation of every coefficient, e.g. 1e-110')
    ap.add_argument('--pseed', type=int, default=0)
    ap.add_argument('--dropout', type=int, default=None, help='set b_k and column k of A to zero (stage k unused)')
    ap.add_argument('--prows', default=None, help='with --randpert: perturb only these rows of A (comma-separated)')
    ap.add_argument('--exact', action='store_true', help='exact rational arithmetic (fmpq) instead of balls')
    ap.add_argument('--stageorders', action='store_true', help='dense (stage) order of every stage from the full trees')
    ap.add_argument('--nostruct', action='store_true')
    ap.add_argument('--out', default=None, help='prefix for the per-tree file of the random trees')
    ap.add_argument('--maxrad', type=float, default=1e-90, help='stop if a ball radius exceeds this and 1% of |delta|')
    ap.add_argument('--relexp', type=int, default=110, help='u = 10^-relexp for the rounding estimate')
    args = ap.parse_args()
    t0 = time.time()
    log('chk33.py', ' '.join(sys.argv[1:]))
    s, a, b, upper = read_tableau(args.file)
    A, B = to_fraction_tableau(s, a, b, args.perturb, args.round, args.randpert, args.pseed, args.prows)
    if args.dropout:
        k = args.dropout - 1
        log('stage %d made unused: b_%d and column %d of A set to 0' % (k + 1, k + 1, k + 1))
        B[k] = Fraction(0)
        for i in range(s):
            A[i][k] = Fraction(0)
    if not args.nostruct:
        structure(s, A, B, upper, a, b)
    assert not upper, 'A is not strictly lower triangular'

    ev = Evaluator(A, B, args.prec, exact=args.exact)
    eva = None
    if not args.nokappa:
        Aabs = [[abs(x) for x in row] for row in A]
        Babs = [abs(x) for x in B]
        eva = Evaluator(Aabs, Babs, 64)
    u = 10.0 ** (-args.relexp)

    def evaluate(trees, label_order, rec=None):
        """Returns list of (delta_mid, delta_rad, kappa, tree)."""
        res = []
        for t in trees:
            d = ev.defect(t)
            if args.exact:
                d = arb(d)   # exact rational rounded once to a ball at PREC bits
            dm, dr = fmt(d)
            if not (dr <= 0.01 * abs(dm)) and dr > args.maxrad:
                log('UNRESOLVED ball at order %d: mid %.3e rad %.3e tree %s' % (order(t), dm, dr, tstr(t)))
                raise SystemExit('precision too low')
            if not (dr <= 0.01 * abs(dm)):   # defect below the ball radius: keep the upper bound |mid| + rad
                dm = abs(dm) + dr
            k = None
            if eva is not None:
                ctx.prec = 64
                kk = gamma(t) * eva.phi(t)
                k = float((kk.log() / arb(10).log()).mid()) if kk > 0 else float('-inf')
                ctx.prec = args.prec
            res.append((dm, dr, k, t))
        return res

    def summary(n, res, kind):
        ad = sorted(abs(r[0]) for r in res)
        mx = max(res, key=lambda r: abs(r[0]))
        med = ad[len(ad) // 2]
        line = 'order %2d %-6s trees %7d  max |delta| %.2e  median %.2e  min %.2e  max rad/|delta| %.1e' % (
            n, kind, len(res), abs(mx[0]), med, ad[0], max(r[1] / abs(r[0]) for r in res))
        if eva is not None:
            ks = [r[2] for r in res]
            lr = max([math.log10(abs(r[0])) - math.log10(order(r[3])) + args.relexp - r[2] for r in res if r[2] > -1e300])
            line += '  max log10 kappa %.1f  max log10(|delta|/(|t| u kappa)) %.1f' % (max(ks), lr)
        log(line)
        log('    worst tree: %s%s' % (tstr(mx[3])[:300], ' ...' if len(tstr(mx[3])) > 300 else ''))
        return abs(mx[0])

    # all trees through order N
    log('== all trees through order %d (prec %d bits)' % (args.full, args.prec))
    T = all_trees(args.full)
    log('tree counts: %s (A000081 checked)' % [len(x) for x in T[1:]])
    overall = {}
    stagedef = {}
    for n in range(1, args.full + 1):
        res = evaluate(T[n], n)
        overall[n] = summary(n, res, 'all')
        if n < args.full - 1:   # trees of order N need A Y only up to order N-2 (Phi([u]) = b^T A Y(u))
            ev.add_AY(T[n])
            if args.stageorders:
                ctx.prec = args.prec
                cn = [ci ** n for ci in ev.AY[()]]
                scl = [max(arb(1), abs(ci)) ** n for ci in ev.AY[()]]
                mx = [0.0] * ev.s
                for t in T[n]:
                    g = gamma(t)
                    ay = ev.AY[t]
                    for i in range(ev.s):
                        e = abs(float(((g * ay[i] - cn[i]) / scl[i]).mid()))
                        if e > mx[i]:
                            mx[i] = e
                stagedef[n] = mx
            if eva is not None:
                ctx.prec = 64
                eva.add_AY(T[n])
                ctx.prec = args.prec
        log('    time %.0f s, max RSS %.2f GB' % (time.time() - t0, rss_gb()))

    if args.stageorders:
        log('== stage (dense) orders: max over trees t with |t| = n of |gamma(t) (A Y(t))_i - c_i^n| / max(1,|c_i|)^n')
        ns = sorted(stagedef)
        for tol in (1e-60, 1e-30):
            log('  tolerance %.0e' % tol)
        log('  stage  c_i       b_i         ||a_i||_1   q(1e-60) q(1e-30)  max defect for n <= q(1e-60)  defect at n = q+1')
        for i in range(ev.s):
            def q_of(tol):
                q = 0
                for n in ns:
                    if stagedef[n][i] <= tol:
                        q = n
                    else:
                        break
                return q
            q60, q30 = q_of(1e-60), q_of(1e-30)
            inside = max([stagedef[n][i] for n in ns if n <= q60], default=0.0)
            nxt = stagedef[q60 + 1][i] if q60 + 1 in stagedef else float('nan')
            log('  %4d  %+.4f  %+.3e  %.3e   %3d      %3d       %.2e                    %.2e' % (
                i + 1, float(ev.AY[()][i].mid()) if not args.exact else float(ev.AY[()][i]), float(B[i]),
                float(sum(abs(x) for x in A[i])), q60, q30, inside, nxt))

    # random trees
    if args.rand > 0:
        rng = random.Random(args.seed)
        sample = {}
        for n in range(args.omin, args.omax + 1):
            seen = []
            setn = set()
            for t in fixed_shapes(n):
                if t not in setn:
                    setn.add(t)
                    seen.append(t)
            draws = 0
            while len(seen) < args.rand + 5 and draws < 20 * args.rand:
                t = ranrut(n, rng)
                draws += 1
                assert order(t) == n
                if t not in setn:
                    setn.add(t)
                    seen.append(t)
            sample[n] = seen
            log('order %d: %d distinct trees (%d random draws, %d fixed shapes)' % (n, len(seen), draws, 5))
        # proper subtrees that need A Y
        need = set()

        def collect(t):
            for x in t:
                if x not in ev.AY and x not in need:
                    need.add(x)
                    collect(x)

        for n in sample:
            for t in sample[n]:
                collect(t)
        byord = {}
        for x in need:
            byord.setdefault(order(x), []).append(x)
        log('proper subtrees needing A Y: %d, by order %s' % (len(need), {k: len(v) for k, v in sorted(byord.items())}))
        for k in sorted(byord):
            ev.add_AY(byord[k])
            if eva is not None:
                ctx.prec = 64
                eva.add_AY(byord[k])
                ctx.prec = args.prec
        log('    subtrees done, time %.0f s, max RSS %.2f GB' % (time.time() - t0, rss_gb()))
        fout = open(args.out + '_trees.txt', 'w') if args.out else None
        if fout:
            fout.write('# order delta (|mid|+rad if the ball contains 0) radius log10(kappa) tree\n')
        for n in sorted(sample):
            res = evaluate(sample[n], n)
            overall[n] = max(overall.get(n, 0), summary(n, res, 'sample'))
            ad = [abs(r[0]) for r in res]
            log('    trees with |delta| > 1e-30: %d of %d' % (sum(1 for x in ad if x > 1e-30), len(ad)))
            if fout:
                for r in res:
                    fout.write('%d %.3e %.1e %s %s\n' % (n, r[0], r[1], '%.1f' % r[2] if r[2] is not None else '-', tstr(r[3])))
        if fout:
            fout.close()
    log('== max |delta| by order: ' + ', '.join('%d: %.1e' % (n, overall[n]) for n in sorted(overall)))
    hi = [n for n in overall if n <= args.omax - 1]
    log('time %.0f s, max RSS %.2f GB' % (time.time() - t0, rss_gb()))


if __name__ == '__main__':
    main()
