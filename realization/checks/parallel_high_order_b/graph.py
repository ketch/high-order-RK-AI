"""Dependency graph, depth, least width W(D), and reducibility tests (check B, own code).

Definitions used (as in the author's NOTES.md, Section 0 "Notation"):
 - stage i depends on stage j < i if |a_ij| > tol (tol = 0: exact nonzero);
 - level(1) = 0, level(i) = 1 + max level(j) over the stages j it depends on;
   depth = 1 + max level;
 - a schedule in D steps puts stage 1 at step 0 and every other stage at a step in 1..D-1, strictly
   after every stage it depends on; its width is the largest number of stages at one step;
   W(D) = least width.
"""
from fractions import Fraction
import numpy as np


def deps_of(A, tol=0):
    s = len(A)
    return [[j for j in range(i) if abs(A[i][j]) > tol] for i in range(s)]


def live_stages(A, b, tol=0):
    s = len(b)
    live = [False] * s
    for i in range(s - 1, -1, -1):
        if abs(b[i]) > tol:
            live[i] = True
        else:
            live[i] = any(live[k] and abs(A[k][i]) > tol for k in range(i + 1, s))
    return live


def levels(dep):
    s = len(dep)
    lev = [0] * s
    for i in range(1, s):
        lev[i] = 1 + max((lev[j] for j in dep[i]), default=-1)
    return lev


def tails(dep):
    s = len(dep)
    succ = [[] for _ in range(s)]
    for i in range(s):
        for j in dep[i]:
            succ[j].append(i)
    tl = [0] * s
    for i in range(s - 1, -1, -1):
        tl[i] = 1 + max((tl[k] for k in succ[i]), default=-1)
    return tl


def windows(dep, D):
    lev = levels(dep)
    tl = tails(dep)
    s = len(dep)
    ES = [0] + [max(1, lev[i]) for i in range(1, s)]
    LS = [0] + [D - 1 - tl[i] for i in range(1, s)]
    return ES, LS


def lower_bound(dep, D):
    ES, LS = windows(dep, D)
    s = len(dep)
    if any(ES[i] > LS[i] for i in range(s)):
        return None
    lb = 1
    for a in range(1, D):
        for bb in range(a, D):
            n = sum(1 for i in range(1, s) if ES[i] >= a and LS[i] <= bb)
            lb = max(lb, -(-n // (bb - a + 1)))
    return lb


def edf(dep, D, W):
    """Earliest-deadline-first list schedule; returns step list or None."""
    ES, LS = windows(dep, D)
    s = len(dep)
    step = [None] * s
    step[0] = 0
    for t in range(1, D):
        ready = [i for i in range(1, s) if step[i] is None and ES[i] <= t and
                 all(step[j] is not None and step[j] < t for j in dep[i])]
        ready.sort(key=lambda i: (LS[i], i))
        for i in ready[:W]:
            step[i] = t
        if any(step[i] is None and LS[i] <= t for i in range(1, s)):
            return None
    if any(x is None for x in step):
        return None
    return step


def check_schedule(dep, D, step):
    s = len(dep)
    assert step[0] == 0
    for i in range(1, s):
        assert 1 <= step[i] <= D - 1, (i, step[i])
        for j in dep[i]:
            assert step[j] < step[i], (i, j)
    cnt = {}
    for t in step:
        cnt[t] = cnt.get(t, 0) + 1
    return max(cnt.values())


def ilp_feasible(dep, D, W, time_limit=600):
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import lil_matrix
    ES, LS = windows(dep, D)
    s = len(dep)
    var = {}
    for i in range(1, s):
        for t in range(ES[i], LS[i] + 1):
            var[(i, t)] = len(var)
    nv = len(var)
    rows = []
    lo = []
    hi = []
    M = lil_matrix((s - 1 + (D - 1) + sum(len(d) for d in dep), nv))
    r = 0
    for i in range(1, s):
        for t in range(ES[i], LS[i] + 1):
            M[r, var[(i, t)]] = 1
        lo.append(1); hi.append(1); r += 1
    for t in range(1, D):
        for i in range(1, s):
            if (i, t) in var:
                M[r, var[(i, t)]] = 1
        lo.append(0); hi.append(W); r += 1
    for i in range(1, s):
        for j in dep[i]:
            if j == 0:
                continue
            for t in range(ES[i], LS[i] + 1):
                M[r, var[(i, t)]] += t
            for t in range(ES[j], LS[j] + 1):
                M[r, var[(j, t)]] -= t
            lo.append(1); hi.append(np.inf); r += 1
    M = M[:r]
    res = milp(c=np.zeros(nv), constraints=LinearConstraint(M.tocsr(), lo, hi), integrality=np.ones(nv),
               bounds=Bounds(0, 1), options={'time_limit': time_limit})
    if res.status == 0:
        x = res.x
        step = [0] * s
        for (i, t), k in var.items():
            if x[k] > 0.5:
                step[i] = t
        return True, step
    if res.status == 2:     # infeasible
        return False, None
    return None, None       # time limit / other: undecided


def least_width(dep, D, use_ilp=True):
    """Return (W, status, schedule). status: 'bounds' (LB = EDF), 'ilp', or 'upper' (undecided)."""
    lb = lower_bound(dep, D)
    if lb is None:
        return None, 'infeasible-depth', None
    W = lb
    while True:
        st = edf(dep, D, W)
        if st is not None:
            break
        W += 1
    w_edf = W
    best = st
    status = 'bounds' if w_edf == lb else 'upper'
    if w_edf > lb and use_ilp:
        status = 'ilp'
        for Wt in range(w_edf - 1, lb - 1, -1):
            ok, st2 = ilp_feasible(dep, D, Wt)
            if ok is None:
                status = 'upper'
                break
            if ok:
                W, best = Wt, st2
                assert check_schedule(dep, D, st2) <= Wt
            else:
                break
    assert check_schedule(dep, D, best) <= W
    return W, status, best


def dj_classes(A):
    """Coarsest partition with sum_{j in J} a_ij equal for all i in a class I, all classes J
    (Dahlquist-Jeltsch / equitable-partition reducibility); exact arithmetic."""
    s = len(A)
    cls = [0] * s
    while True:
        k = max(cls) + 1
        sig = []
        for i in range(s):
            sums = [Fraction(0)] * k
            for j in range(s):
                if A[i][j]:
                    sums[cls[j]] += A[i][j]
            sig.append((cls[i], tuple(sums)))
        keys = {}
        new = [keys.setdefault(x, len(keys)) for x in sig]
        if len(keys) == k:
            return new, k
        cls = new
