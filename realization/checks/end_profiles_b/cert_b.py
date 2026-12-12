# Checker B (2026-12-11): ball-arithmetic lower bounds on the ranks of end spans of the EXACT method
# that lies within a known distance of a stored decimal tableau.
#
# Input: the stored tableau, a relative radius R such that every coefficient x of the exact tableau
# satisfies |x - x_stored| <= R max(1, |x_stored|) (for s20_47_a.txt (removed 2026-12-12; kept copy `search/solutions/s47_p20_cgpt.txt`; see realization/cleanup/METHODS.md) and erk23_60_a.txt (removed 2026-12-12; kept copy `search/solutions/s60_p23_cgpt.txt`; see realization/cleanup/METHODS.md):
# R = 4.8e-80 resp. 4.9e-80, certified in realization/checks/orders20_23_exact/CHECK.md, Section 1;
# we use 1e-78), and a list of (end, length L).
#
# For each (end, L): words are chosen numerically (mpmath, greedy pivoted Gram-Schmidt, threshold tau),
# then D stages by partial pivoting, and the D x D minor of the matrix of word columns is evaluated in
# FLINT balls with all coefficients as balls of radius R max(1, |x|).  If 0 is not in the ball,
# the rank of the span for the exact method is >= D.
#
# Usage: python cert_b.py METHOD_FILE R TAU end:L[:lastM] [...]     (end = start or finish)
# With :lastM the minor uses the rows of the last M stages (then the projection onto these stages is
# injective on the span, which makes the reflected last M stages a system with the same relations).
import sys
import mpmath as mp
from mpmath import mpf
import flint

mp.mp.dps = 120
flint.ctx.prec = 1600


def read(fn):
    a, b, n = {}, {}, 0
    for line in open(fn):
        s = line.split()
        if not s or s[0].startswith('#'):
            continue
        if s[0] == 'a':
            a[(int(s[1]) - 1, int(s[2]) - 1)] = s[3]; n = max(n, int(s[1]))
        elif s[0] == 'b':
            b[int(s[1]) - 1] = s[2]; n = max(n, int(s[1]))
        else:
            raise ValueError(line)
    return a, b, n


class Tab:
    def __init__(self, a, b, n, kind, R=None):
        self.n = n
        if kind == 'mp':
            num = mpf; zero = mpf(0)
        else:
            def num(s):
                x = flint.arb(s)
                r = flint.arb(R) * max(flint.arb(1), abs(x))
                return x + flint.arb(0, r.mid() * 2)    # radius >= R max(1,|x|) (factor 2 for safety)
            zero = flint.arb(0)
        self.A = [[zero] * n for _ in range(n)]
        for (i, j), s in a.items():
            self.A[i][j] = num(s)
        self.b = [num(b[i]) if i in b else zero for i in range(n)]
        self.c = [sum(self.A[i], zero) for i in range(n)]
        self.zero = zero

    def apply(self, letter, end, v):
        n, A = self.n, self.A
        if letter == 'C':
            return [ci * x for ci, x in zip(self.c, v)]
        if end == 'start':     # A v
            return [sum((A[i][j] * v[j] for j in range(i)), self.zero) for i in range(n)]
        return [sum((A[j][i] * v[j] for j in range(i + 1, n)), self.zero) for i in range(n)]   # A^T v

    def v0(self, end, one):
        return [one] * self.n if end == 'start' else list(self.b)


def choose_words(T, end, L, tau):
    words = {(): T.v0(end, mpf(1))}
    sel = [()]
    Q = []
    x = words[()]; nx = mp.sqrt(mp.fdot(x, x)); Q.append([xi / nx for xi in x])
    frontier = [()]
    minres = mpf(1)
    for lev in range(1, L + 1):
        cands = []
        for w in frontier:
            for let in ('A', 'C'):
                ww = (let,) + w
                words[ww] = T.apply(let, end, words[w])
                cands.append(ww)
        newf = []
        while True:
            best, bres, bvec = None, mpf(0), None
            for ww in cands:
                x = words[ww]; nx = mp.sqrt(mp.fdot(x, x))
                if nx == 0:
                    continue
                y = [xi / nx for xi in x]
                for _ in range(2):
                    for q in Q:
                        h = mp.fdot(q, y); y = [yi - h * qi for yi, qi in zip(y, q)]
                r = mp.sqrt(mp.fdot(y, y))
                if r > bres:
                    best, bres, bvec = ww, r, [yi / r for yi in y]
            if best is None or bres < tau:
                break
            Q.append(bvec); sel.append(best); newf.append(best); cands.remove(best)
            minres = min(minres, bres)
        frontier = newf
    return sel, words, minres


def pivot_rows(M, D):
    """partial pivoting (by columns) on the n x D matrix M (list of columns); returns D row indices."""
    n = len(M[0])
    W = [[M[j][i] for j in range(D)] for i in range(n)]   # rows
    rows = list(range(n)); piv = []
    for j in range(D):
        best = max((i for i in rows), key=lambda i: abs(W[i][j]))
        piv.append(best); rows.remove(best)
        for i in rows:
            f = W[i][j] / W[best][j]
            for l in range(j, D):
                W[i][l] -= f * W[best][l]
    return piv


def ball_vec(Tb, end, w, cache):
    if w in cache:
        return cache[w]
    if w == ():
        v = Tb.v0(end, flint.arb(1))
    else:
        v = Tb.apply(w[0], end, ball_vec(Tb, end, w[1:], cache))
    cache[w] = v
    return v


def main():
    fn, R, tau = sys.argv[1], sys.argv[2], mpf(sys.argv[3])
    a, b, n = read(fn)
    Tm = Tab(a, b, n, 'mp')
    Tb = Tab(a, b, n, 'arb', R)
    print(f'# {fn}: n = {n}; relative radius of the coefficient balls >= {R}; selection threshold {mp.nstr(tau, 3)}')
    for spec in sys.argv[4:]:
        parts = spec.split(':'); end, L = parts[0], int(parts[1])
        last = int(parts[2][4:]) if len(parts) > 2 else None      # 'lastM': use the rows of the last M stages
        sel, words, minres = choose_words(Tm, end, L, tau)
        D = len(sel)
        cols = []
        for w in sel:
            x = words[w]; nx = mp.sqrt(mp.fdot(x, x)); cols.append([xi / nx for xi in x])
        piv = pivot_rows(cols, D) if last is None else list(range(n - last, n))
        if last is not None:
            assert last == D, (last, D)
            eta_last = [abs(Tm.b[i]) for i in piv]
            print(f'   rows forced to the last {last} stages; min |b_i| there = {mp.nstr(min(eta_last), 3)}; '
                  f'nodes there: {sorted(mp.nstr(Tm.c[i], 8) for i in piv)}')
        cache = {}
        M = flint.arb_mat(D, D)
        for j, w in enumerate(sel):
            v = ball_vec(Tb, end, w, cache)
            # scale each column by the (exact rational approximation of the) numerical norm: does not change rank
            s = flint.arb(mp.nstr(1 / mp.sqrt(mp.fdot(words[w], words[w])), 30))
            for i, r in enumerate(piv):
                M[i, j] = v[r] * s
        d = M.det()
        ok = not d.contains(0)
        print(f'== {end} end, words of length <= {L}: D = {D} selected (smallest relative residual {mp.nstr(minres, 3)}), '
              f'minor det = {d.mid().str(5, radius=False)} +/- {d.rad().str(3, radius=False)}: '
              f'{"rank >= %d CERTIFIED" % D if ok else "NOT certified"}')
        print('   longest word:', ''.join(sel[-1]), ' rows:', sorted(p + 1 for p in piv)[:10], '...')


if __name__ == '__main__':
    main()
