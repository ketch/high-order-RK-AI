"""Check of the persistence lemma (NOTES.md, Lemma 2) on the stored plays.

For consecutive levels k, k+1 and every exact block B at level k and B' at level k+1, let I = the common stages of
B and B' (an interval). Lemma 2: the new stages in I are the same at both levels, and the subquotient of Q on I carries
the same operators (sigma, tau) up to isomorphism; checked here: same new stages, same rank of sigma, same rank of
sigma on every eigenspace of tau, and the matrices of sigma and tau in the bases of new stages are conjugate by a
triangular change of basis (checked through ranks of (sigma - 0), (tau - c), (sigma (tau - c)) and sigma restricted
to G_c). In the basis x_i of the new stages of a block (rows of V_(k+1) ending there), sigma and tau are upper
triangular and preserve the flag, so the subquotient on I is the principal submatrix on the new stages of I.
usage: python3 -B persist_check.py FILES
"""
import sys
from collections import Counter
import numpy as np
import pairs
import ops_base as ob

P = ob.P


def mm(X, Y):
    return np.array((X.astype(object).dot(Y.astype(object))) % P, dtype=np.int64)


def invariants(sig, tau, nodes):
    q = len(nodes)
    if q == 0:
        return ()
    I = np.eye(q, dtype=np.int64)
    out = [ob.rank(sig.T)]
    for cv in sorted(set(nodes)):
        Tc = (tau - cv * I) % P
        Gc = ob.nullspace(Tc, q)
        r = ob.rank(mm(sig, Gc.T).T) if len(Gc) > 1 else 0
        out.append((cv, len(Gc), r, ob.rank(Tc.T), ob.rank(mm(sig, Tc).T)))
    return tuple(out)


def sub(B, stages):
    idx = [B['new'].index(s) for s in stages]
    if idx != list(range(idx[0], idx[-1] + 1)):
        raise RuntimeError("new stages of I not consecutive in the block")
    i0, i1 = idx[0], idx[-1] + 1
    sig = B['sig'][i0:i1, i0:i1]
    tau = B['tau'][i0:i1, i0:i1]
    if np.any(np.tril(sig, 0) % P) or np.any(np.tril(tau, -1) % P):
        raise RuntimeError("sigma not strictly / tau not upper triangular")
    return sig, tau, B['nodes'][i0:i1]


cnt = Counter()
for f in sys.argv[1:]:
    try:
        K, n, c, h, levels = pairs.level_data(f)
    except ValueError:
        continue
    for L0, L1 in zip(levels[:-1], levels[1:]):
        for B in L0['blocks']:
            if B['q'] == 0:
                continue
            for B1 in L1['blocks']:
                lo, hi = max(B['a'], B1['a']), min(B['b'], B1['b'])
                if lo >= hi:
                    continue
                n0 = [s for s in B['new'] if lo < s <= hi]
                n1 = [s for s in B1['new'] if lo < s <= hi]
                if n0 != n1:
                    raise RuntimeError(f"{f} k={L0['k']}: new stages differ on common interval: {n0} vs {n1}")
                if not n0:
                    continue
                s0, t0, nd0 = sub(B, n0)
                s1, t1, nd1 = sub(B1, n1)
                if nd0 != nd1:
                    raise RuntimeError("nodes differ")
                i0, i1 = invariants(s0, t0, nd0), invariants(s1, t1, nd1)
                if i0 != i1:
                    raise RuntimeError(f"{f} k={L0['k']}: invariants differ on I={n0}: {i0} vs {i1}")
                cnt['common intervals with new stages'] += 1
                cnt['of these with rank sigma > 0'] += i0[0] > 0
                cnt['of these: whole block at both levels'] += (len(n0) == B['q'] and len(n1) == B1['q'])
    print(f.split('/')[-1], dict(cnt), flush=True)
print("TOTAL", dict(cnt))
