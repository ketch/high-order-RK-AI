"""Positive control for the Lemma 3 test: on windows that are NOT quiet, count how often the inclusion
J^2 A_j(k) in A_j'(k+2) fails (so the test can detect failures).  Midpoint extrapolation p = 12, McNaughton schedule."""
from run_checks import *
from mcnaughton import mcnaughton
p = 12
seq = list(range(2, p + 1, 2))
A, b, stages = gragg(seq)
g = mcnaughton(stages, seq, p, p // 4 + 1)
prof = column_profiles(A, b, g, p, p // 2, F)
fail = tot = 0
for k in range(0, p // 2 - 1):
    for j in range(1, p):
        for jp in range(j + 1, p + 1):
            quiet = all(pivE(prof, k, l) == pivE(prof, k + 2, l) and pivF(prof, k, l) == pivF(prof, k + 2, l) for l in range(j, jp))
            if quiet: continue
            U = prof[k]['Abasis'][j]
            if rank(U, F) == 0: continue
            V = prof[k + 2]['Abasis'][jp]
            J2U = [to_field(pad(pJ(pJ(P[:k + 1])), p // 2 + 1), F) for P in U]
            tot += 1
            if rank(V + J2U, F) != (rank(V, F) if V else 0):
                fail += 1
print(f"non-quiet windows with A_j(k) != 0: {tot}; inclusion fails on {fail}")
