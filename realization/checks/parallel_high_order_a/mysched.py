"""Check A: own code for depth and least width W(D) of an explicit RK dependency graph (no project imports).

Graph: stage i depends on j if a_ij != 0. Preprocessing: stages i > 1 with an empty row are merged into stage 1
(same value y0); stages not needed for the output (not reachable backward from supp(b) and stage 1) are dropped.
Schedule in D steps: stage 1 alone at step 0, every other stage at a step in 1..D-1 later than all its predecessors.
W(D): least width. Lower bound: for every window [t1, t2] of steps, the stages whose feasible interval
[earliest, latest] lies inside need ceil(count / length) processors. Exact value: binary feasibility by a 0/1 program
(scipy milp) in the aggregated formulation sum_t t x_it >= sum_t t x_jt + 1 for every edge (different from the
author's), and every schedule found is verified independently.
"""
import sys, json, math
import numpy as np
from fractions import Fraction


def reduce_graph(preds, bsup):
    s = len(preds)
    alias = list(range(s))
    for i in range(1, s):
        if not preds[i]:
            alias[i] = 0
    P = [set(alias[j] for j in preds[i]) for i in range(s)]
    need = {0} | set(alias[i] for i in bsup)
    st = list(need)
    while st:
        i = st.pop()
        for j in P[i]:
            if j not in need:
                need.add(j)
                st.append(j)
    keep = sorted(need)
    idx = {o: k for k, o in enumerate(keep)}
    return [sorted(idx[j] for j in P[o]) for o in keep]


def levels(P):
    lev = []
    for ps in P:
        lev.append(max((lev[j] + 1 for j in ps), default=0))
    return lev


def tails(P):
    n = len(P)
    t = [0] * n
    for i in range(n - 1, -1, -1):
        for j in P[i]:
            t[j] = max(t[j], t[i] + 1)
    return t


def lower_bound(ES, LS, D):
    n = len(ES)
    best = 1
    for t1 in range(1, D):
        for t2 in range(t1, D):
            c = sum(1 for i in range(1, n) if ES[i] >= t1 and LS[i] <= t2)
            best = max(best, -(-c // (t2 - t1 + 1)))
    return best


def verify(P, step, D, W):
    assert step[0] == 0 and all(1 <= step[i] <= D - 1 for i in range(1, len(P)))
    for i, ps in enumerate(P):
        for j in ps:
            assert step[j] < step[i]
    cnt = [0] * D
    for x in step:
        cnt[x] += 1
    assert cnt[0] == 1 and max(cnt[1:]) <= W, (cnt, W)
    return cnt


def greedy(P, ES, LS, D, W):
    """earliest-deadline list scheduling; returns steps or None"""
    n = len(P)
    succ = [[] for _ in range(n)]
    for i, ps in enumerate(P):
        for j in ps:
            succ[j].append(i)
    step = [None] * n
    step[0] = 0
    left = [len(P[i]) for i in range(n)]
    ready = []
    for k in succ[0]:
        left[k] -= 1
    ready = [i for i in range(1, n) if left[i] == 0]
    t = 1
    done = 1
    while done < n:
        if t >= D:
            return None
        ready.sort(key=lambda i: LS[i])
        take, ready = ready[:W], ready[W:]
        for i in take:
            if LS[i] < t:
                return None
            step[i] = t
        done += len(take)
        for i in take:
            for k in succ[i]:
                left[k] -= 1
                if left[k] == 0:
                    ready.append(k)
        t += 1
    return step


def feasible(P, ES, LS, D, W, tl=600):
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import coo_matrix
    n = len(P)
    var = {}
    for i in range(1, n):
        for t in range(ES[i], LS[i] + 1):
            var[(i, t)] = len(var)
    R, C, V, lo, hi = [], [], [], [], []
    row = 0
    for i in range(1, n):
        for t in range(ES[i], LS[i] + 1):
            R.append(row); C.append(var[(i, t)]); V.append(1)
        lo.append(1); hi.append(1); row += 1
    for t in range(1, D):
        ks = [var[(i, t)] for i in range(1, n) if (i, t) in var]
        if ks:
            for k in ks:
                R.append(row); C.append(k); V.append(1)
            lo.append(0); hi.append(W); row += 1
    for i in range(1, n):
        for j in P[i]:
            if j == 0:
                continue
            for t in range(ES[i], LS[i] + 1):
                R.append(row); C.append(var[(i, t)]); V.append(t)
            for t in range(ES[j], LS[j] + 1):
                R.append(row); C.append(var[(j, t)]); V.append(-t)
            lo.append(1); hi.append(np.inf); row += 1
    M = coo_matrix((V, (R, C)), shape=(row, len(var))).tocsr()
    res = milp(c=np.zeros(len(var)), constraints=LinearConstraint(M, lo, hi), integrality=np.ones(len(var)),
               bounds=Bounds(0, 1), options={'time_limit': tl})
    if res.status == 0:
        step = [0] * n
        for (i, t), k in var.items():
            if res.x[k] > 0.5:
                step[i] = t
        return True, step
    if res.status == 2:
        return False, None
    return None, None


def width(P, D, tl=600):
    lev = levels(P)
    d = max(lev) + 1
    if D < d:
        return None, 'D < depth'
    ES = lev
    tl_ = tails(P)
    LS = [D - 1 - x for x in tl_]
    LB = lower_bound(ES, LS, D)
    W = LB
    while True:
        st = greedy(P, ES, LS, D, W)
        if st is not None:
            verify(P, st, D, W)
            return W, 'exact (greedy; smaller W excluded by the bound or by milp)'
        ok, st = feasible(P, ES, LS, D, W, tl)
        if ok:
            verify(P, st, D, W)
            return W, 'exact (milp; smaller W excluded by the bound or by milp)'
        if ok is None:
            return None, 'milp timeout at W=%d' % W
        W += 1


def read_tableau(path):
    """'a i j value' / 'b i value' files; returns preds (0-based), bsupport. Exact zero test on the text value
    (rational or decimal); tol: |value| <= tol counts as zero."""
    A, b, s = {}, {}, 0
    for line in open(path):
        w = line.split()
        if not w or w[0].startswith('#'):
            continue
        if w[0] == 'a':
            i, j = int(w[1]) - 1, int(w[2]) - 1
            A.setdefault(i, {})[j] = w[3]
            s = max(s, i + 1, j + 1)
        elif w[0] == 'b':
            b[int(w[1]) - 1] = w[2]
            s = max(s, int(w[1]))
    return s, A, b


def nonzero(txt, tol):
    if '/' in txt:
        v = Fraction(txt)
    else:
        import mpmath
        mpmath.mp.dps = 200
        v = mpmath.mpf(txt)
    return abs(v) > tol


def graph_from_file(path, tol=0):
    s, A, b = read_tableau(path)
    preds = [sorted(j for j, v in A.get(i, {}).items() if nonzero(v, tol)) for i in range(s)]
    bsup = [i for i, v in b.items() if nonzero(v, tol)]
    return preds, bsup


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('src')
    ap.add_argument('--D', type=str, required=True)
    ap.add_argument('--tol', type=float, default=0)
    ap.add_argument('--W', type=int, default=0, help='only test whether width <= W is feasible at each D')
    ap.add_argument('--tl', type=float, default=600)
    a = ap.parse_args()
    if a.src.endswith('.json'):
        r = json.load(open(a.src))
        preds, bsup = r['preds'], r['bsupport']
    else:
        preds, bsup = graph_from_file(a.src, a.tol)
    P = reduce_graph(preds, bsup)
    lev = levels(P)
    print(a.src, 'stages', len(preds), 'effective', len(P), 'depth', max(lev) + 1)
    for D in map(int, a.D.split(',')):
        if a.W:
            ES = lev
            LS = [D - 1 - x for x in tails(P)]
            LB = lower_bound(ES, LS, D)
            st = greedy(P, ES, LS, D, a.W)
            how = 'greedy'
            if st is None:
                ok, st = feasible(P, ES, LS, D, a.W, a.tl)
                how = 'milp' if ok else 'milp says infeasible' if ok is False else 'milp timeout'
            if st is not None:
                cnt = verify(P, st, D, a.W)
                print('  D=%d: width %d feasible (%s; verified schedule, profile %s); window lower bound %d'
                      % (D, a.W, how, cnt[1:], LB), flush=True)
            else:
                print('  D=%d: width %d: %s; window lower bound %d' % (D, a.W, how, LB), flush=True)
        else:
            print('  D=%d W=%s (%s)' % ((D,) + width(P, D, a.tl)), flush=True)
