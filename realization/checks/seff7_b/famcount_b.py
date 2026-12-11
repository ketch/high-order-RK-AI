"""Number of effective-order conditions visible on a cut-closed family (own construction of L_n from the cuts):
count_n = (number of family trees of order n) - rank L_n|family, L_n[t, u] = #cuts of t with forest {.} and trunk u
minus #cuts of t with forest {u} and trunk . (|u| = n - 1). Exact rank over Q (sympy)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eob
from sympy import Matrix
FAMS = {'all': lambda t: True, 'L3': lambda t: eob.leaves(t) <= 3, 'H3': lambda t: eob.height(t) <= 3,
        'L4': lambda t: eob.leaves(t) <= 4, 'CAT': lambda t: eob.is_cat(t)}
p = 7
lev = eob.trees_upto(p)
for name, fam in FAMS.items():
    counts = []
    for n in range(1, p + 1):
        T = [t for t in lev[n - 1] if fam(t)]
        U = [u for u in lev[n - 2] if fam(u)] if n >= 3 else []
        if not U:
            counts.append(len(T)); continue
        L = [[0] * len(U) for _ in T]
        for r, t in enumerate(T):
            for (f, tr), m in eob.cuts(t).items():
                if tr is not None and eob.order(tr) == n - 1:
                    L[r][U.index(tr)] += m
                if tr == () and len(f) == 1 and eob.order(f[0]) == n - 1:
                    L[r][U.index(f[0])] -= m
        counts.append(len(T) - Matrix(L).rank())
    print(name, 'conditions per order', counts, 'total', sum(counts))
