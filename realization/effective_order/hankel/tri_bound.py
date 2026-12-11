"""Triangular rank bound for explicit realizations of a caterpillar series.

For an explicit s-stage tableau (A strictly lower triangular, c = A1, c_1 = 0), the row b u is supported on stages
1 .. s - #A(u), and the column v 1 (v nonempty, written with last letter A) on stages 1 + #A(v) .. s; the column 1
on all stages.  Hence for every block of the Hankel matrix (b u v 1), |u| <= j, |v| <= k, j + k <= p - 1:

   rank H[rows with #A(u) >= a, nonempty columns with #A(v) >= a'] <= s - a - a'      (a' >= 1)
   rank H[rows with #A(u) >= a, all columns]                       <= s - a.

So s >= T(gamma) := max over j, k, a, a' of (rank + a + a').  [P: support counting.]
Usage: python3 tri_bound.py <p> <kind> <nsamples> [seed]   (kind as in profiles.py), or imported.
"""
import sys, random
import catlib as L
from catlib import Mod
from profiles import sampler


def nA(w):
    return w.count('A')


def tri_bound(gam, p, rankf, verbose=False):
    best = (0, None)
    for j in range(p):
        for k in range(p - j):
            rows_all = L.words(j)
            cols_all = [v for v in L.words(k) if not v.endswith('C')]
            for a in range(j + 1):
                rows = [u for u in rows_all if nA(u) >= a]
                for a2 in range(0, k + 1):
                    if a2 == 0:
                        cols = cols_all
                    else:
                        cols = [v for v in cols_all if v and nA(v) >= a2]
                    if not rows or not cols:
                        continue
                    M = [[gam[L.word_tree(u + v)] for v in cols] for u in rows]
                    r = rankf(M)
                    val = r + a + a2
                    if val > best[0]:
                        best = (val, (j, k, a, a2, r, len(rows), len(cols)))
    return best


def main():
    p = int(sys.argv[1]); kind = sys.argv[2]; ns = int(sys.argv[3])
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    rng = random.Random(seed)
    draw, dim = sampler(p, kind, rng)
    for _ in range(ns):
        g = L.conjugate(draw(), p, one=Mod(1), zero=Mod(0))
        val, info = tri_bound(g, p, L.rank_mod)
        print('p=%d kind=%s: s >= %d  (block j,k=%d,%d, a=%d, a\'=%d, rank %d of %dx%d)' % ((p, kind, val) + info))



def window_bound(gam, p, rankf, amax=None):
    """W(gamma) = max over a, a' >= 0 and j + k <= p-1, j1 >= j, k1 >= k, j1 + k <= p-1, j + k1 <= p-1 of
        a + a' + r(j1, k) + r(j, k1) - r(j, k),
    where r(J, K) = rank of the Hankel block with rows |u| <= J, #A(u) >= a and columns |v| <= K, #A(v) >= a'
    (a' = 0: all columns including 1; a' >= 1: nonempty columns).  [P] s >= W for every explicit s-stage
    realization (window argument; see NOTES.md).  Returns (W, argmax)."""
    cache = {}
    def r(J, K, a, a2):
        key = (J, K, a, a2)
        if key not in cache:
            rows = [u for u in L.words(J) if nA(u) >= a]
            cols = [v for v in L.words(K) if not v.endswith('C') and (a2 == 0 or (v and nA(v) >= a2))]
            cache[key] = rankf([[gam[L.word_tree(u + v)] for v in cols] for u in rows]) if rows and cols else 0
        return cache[key]
    best = (0, None)
    for a in range(p):
        for a2 in range(p - a):
            for j in range(a, p):
                for k in range(a2, p - j):
                    rjk = r(j, k, a, a2)
                    for j1 in range(j, p - k):
                        x = r(j1, k, a, a2)
                        for k1 in range(k, p - j):
                            val = a + a2 + x + r(j, k1, a, a2) - rjk
                            if val > best[0]:
                                best = (val, (a, a2, j, k, j1, k1))
    return best


if __name__ == '__main__':
    main()
