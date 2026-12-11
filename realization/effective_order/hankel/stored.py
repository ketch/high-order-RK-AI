"""Hankel rank profiles of stored methods (../methods/), and a positive control of catlib.conjugate.
Usage: python3 stored.py <p> <file> [<file> ...]
For each method file: (1) alpha(t_w) = b w 1 from the tableau; (2) gamma = beta*e*beta^(-1) from the beta lines of
the file (caterpillar trees only); prints max |alpha - gamma| over caterpillars of order <= p (should be tiny);
(3) the profile r(j,k), j + k <= p-1, of the Hankel matrices (b u v 1) (numerical rank, mpmath 60 digits,
threshold 1e-35 relative to the largest singular value; the gap to the next singular value is printed).
"""
import sys
from mpmath import mp, mpf, matrix, svd_r
import catlib as L
mp.dps = 60


def parse_tree(s):
    """'[]' -> (), '[[][]]' -> ((),()) (trees.py convention: sorted tuple of children)."""
    pos = 0
    def rec():
        nonlocal pos
        assert s[pos] == '['
        pos += 1
        ch = []
        while s[pos] != ']':
            ch.append(rec())
        pos += 1
        return tuple(sorted(ch))
    t = rec()
    assert pos == len(s)
    return t


def tree_to_cat(t):
    """trees.py tree -> canonical caterpillar tuple, or None if t is not a caterpillar."""
    ks = []
    cur = t
    while True:
        nonleaf = [c for c in cur if c != ()]
        leaves = len(cur) - len(nonleaf)
        if len(nonleaf) > 1:
            return None
        if not nonleaf:
            ks.append(leaves)
            return L.canon(ks) if ks[-1] > 0 else tuple(ks)
        ks.append(leaves)
        cur = nonleaf[0]


def load(fn):
    a, b, beta = {}, {}, {}
    for line in open(fn):
        f = line.split()
        if not f or f[0].startswith('#'):
            continue
        if f[0] == 'a':
            a[(int(f[1]), int(f[2]))] = mpf(f[3])
        elif f[0] == 'b':
            b[int(f[1])] = mpf(f[2])
        elif f[0] == 'beta':
            beta[parse_tree(f[1])] = mpf(f[2])
    s = max(b)
    A = [[mpf(0)] * s for _ in range(s)]
    for (i, j), v in a.items():
        assert j < i <= s
        A[i - 1][j - 1] = v
    bb = [b.get(i + 1, mpf(0)) for i in range(s)]
    return A, bb, beta, s


def alpha_words(A, b, s, n):
    """dict word -> b w 1 for all words of length <= n."""
    c = [sum(A[i]) for i in range(s)]
    col = {'': [mpf(1)] * s}
    for w in L.words(n):
        if w == '':
            continue
        x = col[w[1:]]
        if w[0] == 'A':
            col[w] = [sum(A[i][j] * x[j] for j in range(i)) for i in range(s)]
        else:
            col[w] = [c[i] * x[i] for i in range(s)]
    return {w: sum(b[i] * col[w][i] for i in range(s)) for w in col}, col


def num_rank(M, tol=mpf('1e-35')):
    if not M or not M[0]:
        return 0, None
    sv = svd_r(matrix(M), compute_uv=False)
    sv = sorted([sv[i] for i in range(len(sv))], reverse=True)
    r = sum(1 for x in sv if x > tol * sv[0])
    gap = (sv[r - 1], sv[r] if r < len(sv) else mpf(0))
    return r, gap


def run(fn, p):
    A, b, betat, s = load(fn)
    aw, _ = alpha_words(A, b, s, p - 1)
    alpha = {}
    for w, v in aw.items():
        alpha[L.word_tree(w)] = v
    beta = {t: mpf(0) for t in L.all_cats(p)}
    for t, v in betat.items():
        c = tree_to_cat(t)
        if c is not None and L.corder(c) <= p - 1 and c != (0,):
            beta[c] = v
    g = L.conjugate(beta, p, one=mpf(1), zero=mpf(0))
    err = max(abs(g[t] - alpha[t]) for t in L.all_cats(p))
    errp1 = None
    print('%s  s=%d p=%d  max|alpha-gamma| on caterpillars of order <= p: %.2e' % (fn.split('/')[-1], s, p, float(err)))
    prof = {}
    worst = mpf(0)
    smallest_kept = mpf(1)
    for j in range(p):
        for k in range(p - j):
            rows = L.words(j)
            cols = [v for v in L.words(k) if not v.endswith('C')]
            M = [[alpha[L.word_tree(u + v)] for v in cols] for u in rows]
            r, gap = num_rank(M)
            prof[(j, k)] = r
            worst = max(worst, gap[1] / gap[0])
            smallest_kept = min(smallest_kept, gap[0] / max(abs(x) for row in M for x in row))
    print(L.fmt_profile(prof, p))
    print('  max over blocks of sigma_(r+1)/sigma_r: %.1e;  min of sigma_r/max|entry|: %.1e' % (float(worst), float(smallest_kept)))
    return prof


if __name__ == '__main__':
    p = int(sys.argv[1])
    groups = {}
    for fn in sys.argv[2:]:
        prof = run(fn, p)
        groups.setdefault(tuple(sorted(prof.items())), []).append(fn.split('/')[-1])
    print('\nSUMMARY: %d distinct profiles' % len(groups))
    for key, fns in groups.items():
        print('profile of %d files: %s' % (len(fns), ' '.join(fns)))
        print(L.fmt_profile(dict(key), p))
