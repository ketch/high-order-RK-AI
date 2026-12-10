import numpy as np
from effv import *
# L_n built independently: columns = beta on order n-1, rows = equations of order n; entries from one-leaf cuts
def rank_L(n, sel):
    T = [t for t in trees_of(n) if sel(t)]; U = [u for u in trees_of(n-1) if sel(u)]
    ui = {u: k for k, u in enumerate(U)}; L = np.zeros((len(T), len(U)))
    for i, t in enumerate(T):
        for P, R in proper_cuts(t):
            if P == ((),) and order(R) == n-1: L[i, ui[R]] += 1
            if len(P) == 1 and order(P[0]) == n-1 and R == (): L[i, ui[P[0]]] -= 1
    return len(T), len(U), int(np.linalg.matrix_rank(L)), L
print("n  T_n  T_{n-1} rank(L_n) conditions=T_n-rank | caterpillars: c_n c_{n-1} rank cond  2^(n-3)")
for n in range(3, 11):
    a = rank_L(n, lambda t: True)[:3]; b = rank_L(n, is_cat)[:3]
    print(n, a[0], a[1], a[2], a[0]-a[2], "|", b[0], b[1], b[2], b[0]-b[2], 2**(n-3))
