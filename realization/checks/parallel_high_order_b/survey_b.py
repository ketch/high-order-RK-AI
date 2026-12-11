"""Survey check (check B): depth and least width W(D) of 10 stored record methods, own code.
Values are read as exact decimals; tol = threshold below which |a_ij| (and |b_i|) counts as zero.
usage: python3 survey_b.py > logs/survey_b.jsonl
"""
import json
import math
from fractions import Fraction
from rkio import read_tableau
import graph

ROOT = '../../../'
FILES = [  # (p, path) -- 10 of the record files listed in realization/parallel/high_order/records.txt
    (9, 'search/solutions/s13_p9_hpproj_moenius0_j4.txt'),
    (12, 'search/solutions/s19_p12_realization_first.txt'),
    (14, 'search/solutions/s25_p14_realization_small.txt'),
    (16, 'realization/one_more/order16_31/methods/s31_p16_first.txt'),
    (18, 'realization/moderate/explicit18two/methods/s39_p18_first.txt'),
    (20, 'realization/moderate/explicit20b/methods/s20_47_a.txt'),
    (24, 'realization/moderate/explicit7/methods/erk24_65_a.txt'),
    (28, 'realization/moderate/explicit13/methods/erk28_88_a.txt'),
    (31, 'realization/moderate/explicit13/methods/erk31_107_a.txt'),
    (33, 'realization/explicit33/methods/erk33_122_A33t_1d.txt'),
]
# author's table_records.md / NOTES.md Section 2.1: s, depth tol0, depth 1e-40, max level size, W(d), W(d+2), W(d+5),
# W(d+10), least D with W = 2
CLAIM = {
    9: (13, 13, 13, 1, 1, 1, 1, 1, 13), 12: (19, 16, 16, 2, 2, 2, 1, 1, 16), 14: (25, 22, 20, 2, 2, 2, 1, 1, 20),
    16: (31, 28, 24, 3, 3, 2, 2, 1, 25), 18: (39, 36, 28, 3, 3, 2, 2, 2, 29), 20: (47, 41, 41, 2, 2, 2, 2, 1, 41),
    24: (65, 50, 50, 3, 3, 3, 2, 2, 53), 28: (88, 60, 60, 4, 4, 4, 3, 2, 67), 31: (107, 82, 75, 4, 4, 4, 3, 2, 84),
    33: (122, 91, 80, 5, 5, 4, 3, 2, 90),
}
TOLS = [0, Fraction(1, 10**80), Fraction(1, 10**60), Fraction(1, 10**40), Fraction(1, 10**20), Fraction(1, 10**10)]


def restrict(A, b, keep):
    idx = [i for i in range(len(b)) if keep[i]]
    return [[A[i][j] for j in idx] for i in idx], [b[i] for i in idx]


def depth_info(A, b, tol):
    live = graph.live_stages(A, b, tol)
    A2, b2 = restrict(A, b, live)
    dep = graph.deps_of(A2, tol)
    lev = graph.levels(dep)
    return sum(1 for x in live if not x), 1 + max(lev), dep, lev


def main():
    for p, f in FILES:
        A, b = read_tableau(ROOT + f)
        s = len(b)
        mags = sorted(abs(A[i][j]) for i in range(s) for j in range(i) if A[i][j] != 0)
        small = [m for m in mags if m < Fraction(1, 10**10)]
        hist = {}
        for m in small:
            e = math.floor(math.log10(float(m))) if float(m) > 0 else -999
            hist[e] = hist.get(e, 0) + 1
        out = dict(p=p, file=f, s=s, small_entries_log10_hist=sorted(hist.items()))
        out['depth_by_tol'] = {}
        for tol in TOLS:
            nd, d, _, _ = depth_info(A, b, tol)
            out['depth_by_tol']['%g' % float(tol)] = (d, nd)
        nd, d, dep, lev = depth_info(A, b, Fraction(1, 10**40))
        out['dead_1e-40'] = nd
        out['depth'] = d
        out['max_level_size'] = max(lev.count(L) for L in range(d))
        W = {}
        for D in range(d, d + 11):
            w, st, _ = graph.least_width(dep, D)
            W[D] = (w, st)
        out['W'] = {D - d: W[D] for D in W}
        out['least_D_W2'] = min((D for D in W if W[D][0] <= 2), default=None)
        c = CLAIM[p]
        mine = (s - nd, out['depth_by_tol']['0'][0], d, out['max_level_size'], W[d][0], W[d + 2][0], W[d + 5][0],
                W[d + 10][0], out['least_D_W2'])
        out['mine'] = mine
        out['claim'] = c
        out['agree'] = (tuple(mine) == tuple(c))
        print(json.dumps(out), flush=True)


if __name__ == '__main__':
    main()
