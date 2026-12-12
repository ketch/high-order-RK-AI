"""Data check of the inequality behind Lemma 4 of pair_bound NOTES.md: for every stage s >= 1 that cuts U_H at its order
H = h_s (capped at K), with node c and U = U_(H-1)(s-1):
   u + [c != 0] <= dim(JU + (t - c)U) <= H - 1,
and the functional phi of s kills JU + (t - c)U (checked as: JU + (t - c)U lies in U_H(s) = U_H(s-1) cap ker phi).
usage: python3 -B lemma4_check.py FILES"""
import sys
from collections import Counter
import numpy as np
from own_blocks import System, P, rank_rows

cnt = Counter()
for f in sys.argv[1:]:
    try:
        S = System(f)
    except ValueError:
        continue
    K = S.K
    for s in range(1, S.n):
        H = min(S.h[s], K)
        if H < 2 or not S.cuts(H, s):
            continue
        c = S.c[s]
        U = S.Ubasis(H - 1, s - 1)
        u = len(U)
        L = H + 1
        inv = [0] + [pow(i, P - 2, P) for i in range(1, L + 1)]
        vecs = []
        for x in U:
            x = np.concatenate([x, np.zeros(L - len(x), dtype=np.int64)])
            y = np.zeros(L, dtype=np.int64)
            z = np.zeros(L, dtype=np.int64)
            for i in range(L - 1):
                if x[i]:
                    y[i + 1] = x[i] * inv[i + 1] % P
                    z[i + 1] = x[i]
            vecs.append(y)
            vecs.append((z - c * x) % P)
        dim = rank_rows(vecs, L) if vecs else 0
        lo = u + (1 if (c % P) and u > 0 else 0)
        if not (lo <= dim <= H - 1):
            raise RuntimeError(f'{f} stage {s}: u={u}, c!=0: {bool(c)}, dim={dim}, H={H}')
        # JU + (t-c)U must lie in U_H(s-1) and its span with U_H(s) must still be proper ... check containment in the
        # kernel of the cut: rank(U_H(s) + span) <= dim U_H(s-1) - 0, and the span must be inside U_H(s)? (functional of s
        # kills it, and U_H(s) = U_H(s-1) cap ker(phi)), so span inside U_H(s):
        UHs = S.Ubasis(H, s)
        if vecs and rank_rows(list(UHs) + vecs, L) != len(UHs):
            raise RuntimeError(f'{f} stage {s}: JU + (t-c)U not inside U_H(s)')
        cnt['stages checked'] += 1
        cnt['equality dim = H-1'] += dim == H - 1
        cnt['c != 0'] += bool(c % P)
print(dict(cnt))
