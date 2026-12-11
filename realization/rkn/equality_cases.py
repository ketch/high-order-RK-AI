"""Enumerate the dimension vectors (d_0..d_K, dh_0..dh_K) allowed by Lemmas 1-3 and the cut inequalities (I), (II)
for a method of order p with n stages, per branch (START, END).  NOTES.md Section 3.7.
Constraints: d, dh nondecreasing; d_0 = d_1 = 0, dh_0 = 0; d_{j+2} >= d_j + 1, dh_{j+2} >= dh_j + 1 (1 <= j <= p-1);
d_2 >= 1 unless START; dh_2 >= 1 unless END; d_k, dh_k <= n; for every cut k + l = p-1 where uniqueness holds,
(I) and (II) with the extra vectors of Lemma 3.  Prints, per branch, the number of allowed vectors and, for each index,
the set of values that occur (a single value = forced).  Usage: python3 equality_cases.py p n [K]
"""
import sys
import itertools


def allowed(p, n, start, end, K):
    lo2 = 0 if start else 1
    loh2 = 0 if end else 1

    def seqs(first2, maxv):
        # nondecreasing sequences x_0..x_K with x_0 = 0, x_1 in {0} (columns) handled by caller
        out = []

        def rec(x):
            k = len(x)
            if k > K:
                out.append(tuple(x)); return
            lo = x[-1]
            if k == 2:
                lo = max(lo, first2)
            if k >= 3 and 1 <= k - 2 <= p - 1:
                lo = max(lo, x[k - 2] + 1)
            for v in range(lo, maxv + 1):
                if 2 * k <= p - 1 and k + 1 + v > n:
                    break
                if k == 2 and first2 == 1 and maxv == -1:
                    break
                rec(x + [v])
        return out, rec
    res = []
    outc, recc = seqs(lo2, n)
    recc([0, 0])
    outr, recr = seqs(loh2, n)
    for h1 in (0, 1):
        recr([0, h1])
    outc = [x for x in outc if x[2] <= 1]
    for d in outc:
        for dh in outr:
            ok = True
            for l in range(0, p):
                k = p - 1 - l
                if l > K or k > K:
                    continue
                uE = 2 * l <= p - 1 or (start and 2 * l <= p)
                uEh = 2 * k <= p - 1 or (end and 2 * k <= p)
                en = end and (2 * l <= p - 2 or (2 * l == p - 1 and start))
                e1 = start and (2 * k <= p - 2 or (2 * k == p - 1 and end))
                if uE and l + 1 + d[l] + en + dh[k] > n:
                    ok = False; break
                if uEh and d[l] + k + 1 + dh[k] + e1 > n:
                    ok = False; break
                if (not uE) and d[l] + dh[k] > n:       # trivial version of (I) with dim E_l >= d_l
                    ok = False; break
            if ok:
                res.append((d, dh))
    return res


if __name__ == '__main__':
    p, n = int(sys.argv[1]), int(sys.argv[2])
    K = int(sys.argv[3]) if len(sys.argv) > 3 else min(p - 1, 6)
    for start in (False, True):
        for end in (False, True):
            r = allowed(p, n, start, end, K)
            print(f'p={p} n={n} START={start} END={end}: {len(r)} dimension vectors')
            if r:
                for name, idx in (('d', 0), ('dh', 1)):
                    vals = [sorted(set(v[idx][k] for v in r)) for k in range(K + 1)]
                    print(f'   {name}_0..{name}_{K}:', ' '.join(str(v[0]) if len(v) == 1 else '{' + ','.join(map(str, v)) + '}' for v in vals))
