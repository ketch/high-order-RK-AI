"""Depth and least width (processors) of explicit RK tableaux, for a given number D of sequential steps.

Definitions (as in ../NOTES.md, ../NOTES2.md): the dependency graph has an edge j -> i when a_ij != 0. The level of a
stage is the length of the longest chain ending at it (stage 1: level 0); depth = 1 + largest level. A schedule in D
steps puts every stage at a step in 0..D-1 after all stages it depends on; its width is the largest number of stages
at one step. W(D) = least width over schedules in D steps (D >= depth).

Preprocessing (reported, never silent):
  * entries with |a_ij| <= tol are treated as zero (tol given; default 0 = only exact zeros);
  * "dead" stages (not reachable backward from the support of b) are removed: they do not affect the output;
  * stages other than stage 1 with an empty row (f evaluated at y0 again) are merged into stage 1.

W(D) is computed as follows: lower bound LB = max over step windows [t1, t2] of
ceil(#stages whose whole feasible interval [ES, LS] lies in the window / window length), and also >= 1;
upper bound from list scheduling (priority: latest start LS); if they differ, exact feasibility by a MILP
(scipy.optimize.milp / HiGHS) with W = LB, LB+1, ... The MILP is exact (0/1 variables x[i,t]).
"""
import sys, re, math
from fractions import Fraction
import numpy as np


def read_tableau(path):
    """Returns s, A (dict i -> dict j -> float value, 0-based), b (list of floats), header text.
    Accepts 'a i j value' / 'b i value' lines (1-based). Values parsed as float (magnitudes are what matter);
    exact values with '/' are parsed as Fraction then float; a value that underflows to 0.0 but is not exactly
    zero is kept as 1e-300 so it is not lost silently (reported via tol handling)."""
    A = {}
    b = {}
    head = []
    smax = 0
    for line in open(path):
        w = line.split()
        if not w:
            continue
        if w[0].startswith('#'):
            head.append(line)
            continue
        if w[0] == 'a':
            i, j = int(w[1]) - 1, int(w[2]) - 1
            v = parse_val(w[3])
            A.setdefault(i, {})[j] = v
            smax = max(smax, i + 1, j + 1)
        elif w[0] == 'b':
            i = int(w[1]) - 1
            b[i] = parse_val(w[2])
            smax = max(smax, i + 1)
        else:
            raise ValueError('unexpected line in %s: %r' % (path, line[:80]))
    s = smax
    bl = [b.get(i, 0.0) for i in range(s)]
    for i, row in A.items():
        for j in row:
            if not j < i:
                raise ValueError('not strictly lower triangular: a[%d][%d] in %s' % (i + 1, j + 1, path))
    return s, A, bl, ''.join(head)


def parse_val(t):
    if '/' in t:
        x = Fraction(t)
        if x == 0:
            return 0.0
        f = float(x)
        return f if f != 0.0 else 1e-300
    # decimal string: detect exact zero vs underflow
    f = float(t)
    if f == 0.0:
        m = re.match(r'^[+-]?([0-9.]+)', t)
        if m and set(m.group(1)) - set('0.'):
            return 1e-300   # nonzero but below double range
        return 0.0
    return f


def graph(s, A, b, tol=0.0, prune=True, merge_zero_rows=True):
    """Returns (stages kept (list of original 0-based indices), preds: list of sets in kept numbering, info dict)."""
    preds = [set(j for j, v in A.get(i, {}).items() if abs(v) > tol) for i in range(s)]
    info = {'s_file': s, 'tol': tol}
    # merge zero-row stages (i > 0) into stage 0
    zero_rows = [i for i in range(1, s) if not preds[i]]
    info['zero_rows_merged'] = [i + 1 for i in zero_rows] if merge_zero_rows else []
    alias = list(range(s))
    if merge_zero_rows:
        for i in zero_rows:
            alias[i] = 0
        for i in range(s):
            preds[i] = set(alias[j] for j in preds[i])
    # dead stages: not needed for output. needed = b-support closure (b with |b| > tol), after aliasing
    if prune:
        need = set(alias[i] for i in range(s) if abs(b[i]) > tol)
        need.add(0)
        stack = list(need)
        while stack:
            i = stack.pop()
            for j in preds[i]:
                if j not in need:
                    need.add(j)
                    stack.append(j)
        keep = sorted(need)
    else:
        keep = sorted(set(alias))
    info['dead_removed'] = [i + 1 for i in range(s) if alias[i] == i and i not in keep]
    idx = {o: n for n, o in enumerate(keep)}
    P = [set(idx[j] for j in preds[o]) for o in keep]
    info['s_eff'] = len(keep)
    return keep, P, info


def levels(P):
    lev = []
    for i, ps in enumerate(P):
        lev.append(max((lev[j] + 1 for j in ps), default=0))
    return lev


def heights(P):
    """h[i] = length (edges) of the longest chain starting at i going forward."""
    n = len(P)
    succ = [[] for _ in range(n)]
    for i, ps in enumerate(P):
        for j in ps:
            succ[j].append(i)
    h = [0] * n
    for i in range(n - 1, -1, -1):
        h[i] = max((h[k] + 1 for k in succ[i]), default=0)
    return h, succ


def transitive_reduction(P):
    n = len(P)
    anc = [0] * n  # bitmask of ancestors
    red = []
    for i in range(n):
        ps = sorted(P[i], reverse=True)
        a = 0
        keep = []
        # a predecessor j is redundant if j is an ancestor of another predecessor
        allanc = 0
        for j in ps:
            allanc |= anc[j]
        for j in ps:
            if not (allanc >> j) & 1:
                keep.append(j)
            a |= anc[j] | (1 << j)
        anc[i] = a
        red.append(set(keep))
    return red


def windows_lb(ES, LS, D):
    """max over 1 <= t1 <= t2 <= D-1 of ceil(count/len). Stage 0 sits alone at step 0 (not counted)."""
    n = len(ES)
    best = 1
    for t1 in range(1, D):
        for t2 in range(t1, D):
            cnt = sum(1 for i in range(1, n) if ES[i] >= t1 and LS[i] <= t2)
            if cnt:
                best = max(best, -(-cnt // (t2 - t1 + 1)))
    return best


def list_schedule(P, succ, ES, LS, D, W):
    """Greedy: at each step take up to W ready stages with smallest LS. Returns step list or None."""
    n = len(P)
    step = [None] * n
    step[0] = 0
    npred = [len(P[i]) for i in range(n)]
    done_at = {}
    ready = set()
    for k in succ[0]:
        npred[k] -= 1
    ready = set(i for i in range(1, n) if npred[i] == 0)
    t = 1
    remaining = n - 1
    while remaining:
        if t >= D:
            return None
        cand = sorted((i for i in ready), key=lambda i: (LS[i], -len(succ[i])))
        take = cand[:W]
        for i in take:
            if LS[i] < t:
                return None
            step[i] = t
            ready.discard(i)
        remaining -= len(take)
        for i in take:
            for k in succ[i]:
                npred[k] -= 1
                if npred[k] == 0:
                    ready.add(k)
        if not take and not ready:
            return None
        t += 1
    if max(step) > D - 1:
        return None
    return step


def milp_feasible(P, ES, LS, D, W, time_limit=120):
    """Exact test: is there a schedule in D steps with width <= W? Returns (True, steps) / (False, None) /
    (None, None) if the solver did not finish."""
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import lil_matrix
    n = len(P)
    var = {}
    for i in range(1, n):
        for t in range(ES[i], LS[i] + 1):
            var[(i, t)] = len(var)
    nv = len(var)
    rows = []
    lo = []
    hi = []
    # assignment
    for i in range(1, n):
        rows.append({var[(i, t)]: 1 for t in range(ES[i], LS[i] + 1)})
        lo.append(1)
        hi.append(1)
    # capacity
    for t in range(1, D):
        r = {var[(i, t)]: 1 for i in range(1, n) if (i, t) in var}
        if r:
            rows.append(r)
            lo.append(-np.inf)
            hi.append(W)
    # precedence (reduced edges): for each j -> i, each t: sum_{t'<=t} x_i,t' - sum_{t'<=t-1} x_j,t' <= 0
    red = transitive_reduction(P)
    for i in range(1, n):
        for j in red[i]:
            if j == 0:
                continue
            for t in range(ES[i], LS[i] + 1):
                r = {}
                for tt in range(ES[i], t + 1):
                    r[var[(i, tt)]] = r.get(var[(i, tt)], 0) + 1
                for tt in range(ES[j], min(t - 1, LS[j]) + 1):
                    r[var[(j, tt)]] = r.get(var[(j, tt)], 0) - 1
                rows.append(r)
                lo.append(-np.inf)
                hi.append(0)
    M = lil_matrix((len(rows), nv))
    for k, r in enumerate(rows):
        for v, c in r.items():
            M[k, v] = c
    res = milp(c=np.zeros(nv), constraints=LinearConstraint(M.tocsr(), lo, hi), integrality=np.ones(nv),
               bounds=Bounds(0, 1), options={'time_limit': time_limit, 'disp': False})
    if res.status == 0:
        x = res.x
        step = [0] * n
        for (i, t), v in var.items():
            if x[v] > 0.5:
                step[i] = t
        return True, step
    if res.status == 2:   # infeasible
        return False, None
    return None, None


def check_schedule(P, step, D):
    for i, ps in enumerate(P):
        assert 0 <= step[i] <= D - 1
        for j in ps:
            assert step[j] < step[i], (i, j)
    cnt = [0] * D
    for i in range(len(P)):
        cnt[step[i]] += 1
    return cnt


def min_width(P, D, time_limit=120, ub_hint=None):
    """Returns (W, status, profile) with status 'exact-bounds', 'exact-milp' or 'bounds LB..UB'.
    ub_hint: a width known to be feasible (e.g. W(D-1), since W(D) <= W(D-1)). The MILP is run downward from UB-1
    (one infeasibility proof is needed in the usual case UB = optimum)."""
    lev = levels(P)
    depth = max(lev) + 1
    if D < depth:
        return None, 'infeasible', None
    h, succ = heights(P)
    ES = lev
    LS = [D - 1 - h[i] for i in range(len(P))]
    LB = windows_lb(ES, LS, D)
    UB, best = None, None
    for W in range(LB, len(P) + 1):
        if ub_hint is not None and W > ub_hint:
            break
        st = list_schedule(P, succ, ES, LS, D, W)
        if st is not None:
            UB, best = W, st
            break
    if UB is None:
        # list scheduling failed below the hint: get an explicit schedule at the hint by MILP
        ok, st = milp_feasible(P, ES, LS, D, ub_hint, time_limit)
        if not ok:
            raise RuntimeError('ub_hint %s not confirmed at D=%d' % (ub_hint, D))
        UB, best = ub_hint, st
    if UB == LB:
        return UB, 'exact-bounds', check_schedule(P, best, D)
    W = UB
    while W - 1 >= LB:
        ok, st = milp_feasible(P, ES, LS, D, W - 1, time_limit)
        if ok is None:
            return W, 'bounds %d..%d (milp timeout at W=%d)' % (LB, W, W - 1), check_schedule(P, best, D)
        if not ok:
            break
        W, best = W - 1, st
    return W, 'exact-milp', check_schedule(P, best, D)


def analyze(path, tol=0.0, Ds=None, time_limit=120):
    s, A, b, head = read_tableau(path)
    keep, P, info = graph(s, A, b, tol)
    lev = levels(P)
    depth = max(lev) + 1
    sizes = [lev.count(L) for L in range(depth)]
    out = {'file': path, 's_file': s, 's_eff': len(P), 'depth': depth, 'level_sizes': sizes, 'info': info,
           'W': {}}
    for D in (Ds or [depth]):
        if D >= depth:
            out['W'][D] = min_width(P, D, time_limit)
    return out


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('files', nargs='+')
    ap.add_argument('--tol', type=float, default=0.0)
    ap.add_argument('--extra', type=int, default=0, help='also D = depth+1..depth+extra')
    a = ap.parse_args()
    for f in a.files:
        s, A, b, head = read_tableau(f)
        keep, P, info = graph(s, A, b, a.tol)
        lev = levels(P)
        depth = max(lev) + 1
        print(f, 's=%d s_eff=%d depth=%d' % (s, len(P), depth), 'dead', info['dead_removed'], 'zero rows',
              info['zero_rows_merged'])
        print('  level sizes', [lev.count(L) for L in range(depth)])
        for D in range(depth, depth + a.extra + 1):
            W, st, prof = min_width(P, D)
            print('  D=%d W=%s (%s) profile %s' % (D, W, st, prof))
