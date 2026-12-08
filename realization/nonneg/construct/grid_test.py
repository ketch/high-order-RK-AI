"""Tests of the general construction (NOTES, Section 2).
1. Values of the proved bound N(p) = 1 + sum_{m=2}^p ceil(log sin(1/(2m)) / log cos(1/(4m))).
2. Lemma 2 on the proved grid (linear programming, double precision).
3. Largest grid steps for which geometric grids {r^i} still carry positive formulas of degree n (numerical), and
   a method of order p built on such a coarser grid, checked on all rooted trees (numerical).
Run: python3 grid_test.py"""
import math, numpy as np
from numpy.polynomial import legendre as Lg
from scipy.optimize import linprog
from trees import residuals
def K(m): return math.ceil(math.log(math.sin(1/(2*m))) / math.log(math.cos(1/(4*m))))
def N(p): return 1 + sum(K(m) for m in range(2, p + 1))
def formula(nodes, n):
    """nonnegative weights on nodes in [0, ..] exact for int_0^1 up to degree n (Legendre basis on [0,1]); None if infeasible"""
    V = Lg.legvander(2*np.asarray(nodes) - 1, n).T; e = np.zeros(n + 1); e[0] = 1
    r = linprog(np.zeros(len(nodes)), A_eq=V, b_eq=e, method='highs-ds', options=dict(primal_feasibility_tolerance=1e-10))
    return r.x if r.status == 0 and abs(V @ r.x - e).max() < 1e-9 else None
def geo(r, low): return np.r_[0, r ** np.arange(math.ceil(math.log(low)/math.log(r)), 0, -1)]
if __name__ == "__main__":
    print('proved bound N(p):', {p: N(p) for p in (2, 3, 4, 5, 6, 7, 8, 10, 20, 50, 100)})
    for p in (10, 100, 1000): print('N(p)/(p^3 log p)', p, N(p)/(p**3*math.log(p)), ' 32/3 =', 32/3)
    for p in range(2, 400): assert N(p) <= 11*p**3*math.log(p) + 40*p**3
    for m in (2, 3, 5, 8, 12, 20): assert formula(geo(math.cos(1/(4*m))**2, math.sin(1/(2*m))**2), m - 1) is not None
    print('Lemma 2 confirmed by linear programming for m = 2, 3, 5, 8, 12, 20')
    step = {}
    for n in range(1, 17):
        lo, hi = 1 - math.cos(1/(4*(n+1)))**2, .9    # step 1-r: lo works
        for _ in range(22):
            mid = math.sqrt(lo*hi)
            if formula(geo(1 - mid, 1e-3/n**2), n) is not None: lo = mid
            else: hi = mid
        step[n] = lo
        if n in (1, 2, 3, 4, 6, 8, 12, 16): print(f'degree {n}: largest step 1-r found {lo:.4f}, times (n+1)^2: {lo*(n+1)**2:.2f} (proved: {1/16:.4f})')
    for p in (4, 5, 6):
        # nodes from 1 downward are not needed: build upward from x = 1e-? and rescale so that the output is at 1
        x = [0.0, 1.0]; q = [99, 1]; A = [np.zeros(1), np.array([1.0])]
        while True:
            # largest admissible next node of order t = current order or + 1 on the ratio grid
            done = False
            for t in (q[-1] + 1, q[-1]):
                if t == 1: continue
                r = 1 - .98*step[t - 1]; y = x[-1]/r; idx = [i for i in range(len(x)) if q[i] >= t - 1]; w = formula(np.array([x[i] for i in idx])/y, t - 1)
                if w is not None: break
            else:
                t = 1; r = 1 - .98*step[1]; y = x[-1]/r; idx = [0]; w = np.array([1.0])
            row = np.zeros(len(x)); row[idx] = w*y; x.append(y); q.append(t); A.append(row)
            if t == p: break
            assert len(x) < 900
        s = len(x) - 1; M = np.zeros((s, s))
        for i in range(1, s): M[i, :len(A[i])] = A[i]/y
        b = np.zeros(s); b[:len(A[s])] = A[s]/y; res = residuals(M.tolist(), b.tolist(), p, 1.0)
        print('order', p, 'geometric-grid method with', s, 'stages; largest residual over all trees', max(abs(v) for v in res.values()), 'min entry', min(M.min(), b.min()), 'smallest node', x[1]/y)
