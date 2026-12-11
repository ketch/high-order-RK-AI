"""Checker A: independent recount of the bound of realization/rkn/bounds/NOTES.md Section 4 (not derived from count_G.py).

Ingredients (all for a minimal generalized tableau after the START/END normalization):
  d_0 = d_1 = 0, d_2 >= [not START], d_(l+1) >= d_l, Lemma 1: d_(j+2) >= d_j + 1 (1 <= j <= p-1),
  Lemma G: d_(k+2) >= d_k + 2 (j0+3 <= k <= p-4, j0 = [START]);  the same for dh with END in place of START.
  dim E_l = l+1+d_l if 2l <= p-1 or (START and 2l <= p) (Lemma 3(a));  dim Ehat_k = k+1+dh_k if 2k <= p-1 or (END and 2k <= p).
  (I)  n >= dim E_l + [e_n] + dh_k,  [e_n] = END and (2l <= p-2 or (2l = p-1 and START))   (Lemma 3(c))
  (II) n >= d_l + dim Ehat_k + [e_1], [e_1] = START and (2k <= p-2 or (2k = p-1 and END))  (Lemma 3(d))
  with k + l = p - 1.  Theorem 3 is not used (it does not matter for p <= 107; see CHECK.md).
The least admissible sequences are computed as the least fixed point (all constraints point from lower to higher index);
the bound is min over the four branches of max over the cuts, then made nondecreasing in p.
Usage: python3 chk_count.py [pmax] [noG]
"""
import sys


def least(p, flag, useG):
    L = p + 3
    d = [0] * L
    j0 = 1 if flag else 0
    for k in range(L):
        lo = 0
        if k >= 1:
            lo = max(lo, d[k - 1])
        if k == 2 and not flag:
            lo = max(lo, 1)
        j = k - 2
        if 1 <= j <= p - 1:
            lo = max(lo, d[j] + 1)
        if useG and j0 + 3 <= j <= p - 4:
            lo = max(lo, d[j] + 2)
        d[k] = lo
    return d


def bound(p, useG=True):
    res = []
    for S in (0, 1):
        for E in (0, 1):
            d, dh = least(p, S, useG), least(p, E, useG)
            best = 0
            for l in range(p):
                k = p - 1 - l
                if 2 * l <= p - 1 or (S and 2 * l <= p):
                    en = 1 if (E and (2 * l <= p - 2 or (2 * l == p - 1 and S))) else 0
                    best = max(best, l + 1 + d[l] + en + dh[k])
                if 2 * k <= p - 1 or (E and 2 * k <= p):
                    e1 = 1 if (S and (2 * k <= p - 2 or (2 * k == p - 1 and E))) else 0
                    best = max(best, d[l] + k + 1 + dh[k] + e1)
            res.append(best)
    return min(res)


if __name__ == '__main__':
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    useG = not (len(sys.argv) > 2 and sys.argv[2] == 'noG')
    prev, bad = 0, []
    for p in range(3, pmax + 1):
        b = max(bound(p, useG), prev)
        prev = b
        f = (3 * p - 11) // 2
        if useG and p >= 11 and b != f:
            bad.append((p, b, f))
        if not useG and b != p - 1:
            bad.append((p, b, p - 1))
        print(p, b)
    print('deviations from', 'floor((3p-11)/2) (p >= 11)' if useG else 'p-1', ':', bad)
