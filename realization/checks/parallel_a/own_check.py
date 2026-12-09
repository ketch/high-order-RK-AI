"""Independent check of explicit RK tableau files ('a i j value' / 'b i value', '#' header).
Written for realization/checks/parallel_a (does not use the author's check_method.py or the project's testers).

(a) Order: all rooted trees through order p+1 are generated here (add a leaf to every vertex of every tree of
    order n-1, canonicalize as sorted tuples); elementary weights b.Phi(t) with Phi(leaf) = 1,
    Phi(t) = prod_children (A Phi(u)) componentwise; residual gamma(t) b.Phi(t) - 1. mpmath, 150 digits.
(b) Depth: dependency i -> j iff |a_ij| > tau, for tau in 1e-60, 1e-50, ..., 1e-20 and tau = 0 (exact nonzero
    test on the decimal string, via Fraction). Depth = number of levels of the dependency graph (stage 1 on level 0).
    Also reports the smallest nonzero |a_ij| and whether the file lists entries that are exactly 0.
(c) Schedule: exhaustive backtracking for an assignment of stages to steps 0..p-1 with step(j) < step(i) for every
    dependency and at most P stages per step (step 0 included), for P = 2 (and P = 1 for comparison).
Also: smallest distance between nodes c_i of different stages at the same level, max |a|, |b|.
Usage: python3 own_check.py P_CAP FILE [FILE ...]"""
import sys, re
from fractions import Fraction
from mpmath import mp, mpf
mp.dps = 150

def trees_upto(N):
    T = {1: [()]}
    def add_leaf(t):
        out = set()
        out.add(tuple(sorted(t + ((),))))
        for k, u in enumerate(t):
            for v in add_leaf(u):
                out.add(tuple(sorted(t[:k] + (v,) + t[k + 1:])))
        return out
    for n in range(2, N + 1):
        s = set()
        for t in T[n - 1]:
            s |= add_leaf(t)
        T[n] = sorted(s)
    return T

def order(t): return 1 + sum(order(u) for u in t)
def gamma(t): return order(t) * prod_int(gamma(u) for u in t)
def prod_int(it):
    r = 1
    for x in it: r *= x
    return r

def read(f):
    A = {}; b = {}; head = ''
    for l in open(f):
        w = l.split()
        if not w: continue
        if w[0].startswith('#'): head += l; continue
        if w[0] == 'a': A[(int(w[1]), int(w[2]))] = w[3]
        elif w[0] == 'b': b[int(w[1])] = w[2]
        else: raise ValueError(l)
    s = int(re.search(r'(\d+) stages', head).group(1)); p = int(re.search(r'classical order (\d+)', head).group(1))
    assert sorted(b) == list(range(1, s + 1)), 'b incomplete'
    for (i, j) in A: assert 1 <= j < i <= s, (i, j)
    return s, p, A, b

def levels(s, dep):
    lev = [0] * (s + 1)
    for i in range(1, s + 1):
        lev[i] = max([lev[j] + 1 for j in dep[i]] + [0])
    return lev[1:]

def schedule(s, dep, nsteps, cap):
    """exhaustive search; stages in index order (dependencies point to lower indices)"""
    # earliest step = level; latest step from successors (ALAP)
    succ = {i: [k for k in range(1, s + 1) if i in dep[k]] for i in range(1, s + 1)}
    lev = levels(s, dep); lat = [0] * (s + 1)
    for i in range(s, 0, -1):
        lat[i] = min([lat[k] - 1 for k in succ[i]] + [nsteps - 1])
    cnt = [0] * nsteps; st = [None] * (s + 1)
    def rec(i):
        if i > s: return True
        lo = max([st[j] + 1 for j in dep[i]] + [0])
        for k in range(lo, lat[i] + 1):
            if cnt[k] < cap:
                cnt[k] += 1; st[i] = k
                if rec(i + 1): return True
                cnt[k] -= 1
        st[i] = None
        return False
    return st[1:] if rec(1) else None

def main():
    cap = int(sys.argv[1])
    files = sys.argv[2:]
    T = trees_upto(10)
    for f in files:
        s, p, Astr, bstr = read(f)
        A = [[mpf(0)] * s for _ in range(s)]
        for (i, j), v in Astr.items(): A[i - 1][j - 1] = mpf(v)
        b = [mpf(bstr[i]) for i in range(1, s + 1)]
        memo = {}
        def Phi(t):
            if t in memo: return memo[t]
            v = [mpf(1)] * s
            for u in t:
                g = Phi(u)
                Ag = [sum(A[i][j] * g[j] for j in range(i)) for i in range(s)]
                v = [v[i] * Ag[i] for i in range(s)]
            memo[t] = v
            return v
        res = {}
        for n in range(1, p + 2):
            res[n] = max(abs(gamma(t) * sum(b[i] * x for i, x in enumerate(Phi(t))) - 1) for t in T[n])
        through = max(res[n] for n in range(1, p + 1))
        ntrees = sum(len(T[n]) for n in range(1, p + 1))
        # depth for several thresholds
        exact_dep = {i: set() for i in range(1, s + 1)}
        zeros_listed = 0; minnz = None
        for (i, j), v in Astr.items():
            if Fraction(v) != 0:
                exact_dep[i].add(j); av = abs(mpf(v)); minnz = av if minnz is None or av < minnz else minnz
            else:
                zeros_listed += 1
        depths = {}
        for e in [None, -60, -50, -40, -30, -20]:
            dep = {i: set() for i in range(1, s + 1)}
            for (i, j), v in Astr.items():
                if (Fraction(v) != 0) if e is None else (abs(mpf(v)) > mpf(10) ** e): dep[i].add(j)
            lev = levels(s, dep); depths['exact' if e is None else '1e%d' % e] = (max(lev) + 1, tuple(lev))
        dset = set(depths.values())
        lev = levels(s, exact_dep); depth = max(lev) + 1
        widths = [lev.count(L) for L in range(depth)]
        sch = schedule(s, exact_dep, p, cap)
        sch1 = schedule(s, exact_dep, p, 1)
        c = [sum(A[i]) for i in range(s)]
        mind = None
        for i in range(s):
            for j in range(i):
                if lev[i] == lev[j]:
                    d = abs(c[i] - c[j]); mind = d if mind is None or d < mind else mind
        mina = min(abs(c[i] - c[j]) for i in range(s) for j in range(i))
        print(f"== {f.split('/')[-1]}: s={s}, claimed p={p}, trees through p: {ntrees}")
        print("   max |gamma b.Phi - 1| per order: " + ' '.join(f"{n}:{mp.nstr(res[n], 3)}" for n in range(1, p + 2)))
        print(f"   through order {p}: {mp.nstr(through, 3)}; order {p+1}: {mp.nstr(res[p+1], 3)}  "
              f"=> order exactly {p}: {through < mpf(10)**-60 and res[p+1] > mpf(10)**-8}")
        print(f"   depth (exact nonzero test) {depth}, levels {lev}, level widths {widths}; "
              f"same depth and levels for thresholds 1e-60..1e-20: {len(dset) == 1}; "
              f"smallest nonzero |a_ij| {mp.nstr(minnz, 3)}; entries listed as exactly 0: {zeros_listed}")
        print(f"   schedule in {p} steps with <= {cap} per step: {sch}; with 1 per step: {'exists' if sch1 else 'none'}")
        print(f"   c = {[mp.nstr(x, 6) for x in c]}")
        print(f"   min |c_i - c_j| same level: {mp.nstr(mind, 3) if mind is not None else '-'}; any pair: {mp.nstr(mina, 3)}; "
              f"max|a| {mp.nstr(max(abs(x) for r in A for x in r), 4)}, max|b| {mp.nstr(max(abs(x) for x in b), 4)}")
        sys.stdout.flush()

if __name__ == '__main__':
    main()
