"""Own exact-arithmetic tools for the truncated-GBS check (written independently of
checks/parallel_conj_a/check_conj.py and trunc_gbs.py).

- rooted trees as canonical nested tuples (a tree = sorted tuple of its children's trees)
- elementary weight vectors g(t) (g(leaf) = 1, g([t1..tm]) = prod_k A g(t_k)), density gamma
- reading/writing tableaux in the "a i j value" / "b i value" layout (stages numbered from 1)
- levels, depth, and a deadline-driven list schedule with a validity check
All arithmetic is with fractions.Fraction.
"""
from fractions import Fraction as Fr
from math import ceil


# ---------------------------------------------------------------- trees
def trees_by_order(nmax):
    """T[n] = list of all rooted trees with n vertices, n = 1..nmax (canonical, no duplicates)."""
    T = {1: [()]}
    allt = [()]          # all trees found so far, in a fixed order (by order, then by list position)
    idx = {(): 0}
    for n in range(2, nmax + 1):
        # a tree of order n = multiset of subtrees with total order n-1; enumerate multisets as
        # nonincreasing sequences of indices into allt (all of order <= n-1)
        out = []
        order = {t: o for o in T for t in T[o]}

        def rec(rem, maxi, acc):
            if rem == 0:
                out.append(tuple(sorted(acc)))
                return
            for i in range(maxi, -1, -1):
                t = allt[i]
                if order[t] <= rem:
                    acc.append(t)
                    rec(rem - order[t], i, acc)
                    acc.pop()
        rec(n - 1, len(allt) - 1, [])
        assert len(out) == len(set(out)), 'duplicate trees'
        out = sorted(out)
        T[n] = out
        for t in out:
            idx[t] = len(allt)
            allt.append(t)
    return T


def tree_order(t):
    return 1 + sum(tree_order(c) for c in t)


def gamma(t, memo={}):
    if t in memo:
        return memo[t]
    g = tree_order(t)
    for c in t:
        g *= gamma(c)
    memo[t] = g
    return g


class Weights:
    """Elementary weight vectors for a sparse strictly lower triangular A (dict of row dicts, 0-based)."""

    def __init__(self, s, A):
        self.s = s
        self.A = A
        self.g = {(): [Fr(1)] * s}
        self.u = {}

    def Av(self, v):
        return [sum((a * v[j] for j, a in self.A.get(i, {}).items()), Fr(0)) for i in range(self.s)]

    def U(self, t):            # A g(t)
        if t not in self.u:
            self.u[t] = self.Av(self.G(t))
        return self.u[t]

    def G(self, t):
        if t not in self.g:
            v = [Fr(1)] * self.s
            for c in t:
                w = self.U(c)
                v = [x * y for x, y in zip(v, w)]
            self.g[t] = v
        return self.g[t]


# ---------------------------------------------------------------- tableaux
def read_tableau(path):
    A = {}; b = {}; s = 0; header = []
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        if line.startswith('#'):
            header.append(line); continue
        f = line.split()
        if f[0] == 'a':
            i, j = int(f[1]), int(f[2]); v = Fr(f[3])
            assert j < i, ('not strictly lower triangular', i, j)
            assert (i - 1) not in A or (j - 1) not in A[i - 1], ('duplicate entry', i, j)
            A.setdefault(i - 1, {})[j - 1] = v
            s = max(s, i)
        elif f[0] == 'b':
            i = int(f[1]); assert (i - 1) not in b; b[i - 1] = Fr(f[2]); s = max(s, i)
        else:
            raise ValueError(line)
    assert sorted(b) == list(range(s)), 'b must list every stage'
    bl = [b[i] for i in range(s)]
    A = {i: {j: v for j, v in r.items() if v != 0} for i, r in A.items()}
    return s, A, bl, header


def write_tableau(path, s, A, b, header_lines):
    with open(path, 'x') as f:
        for h in header_lines:
            f.write('# ' + h + '\n')
        for i in range(s):
            for j in sorted(A.get(i, {})):
                if A[i][j] != 0:
                    f.write(f"a {i + 1} {j + 1} {A[i][j]}\n")
        for i in range(s):
            f.write(f"b {i + 1} {b[i]}\n")


# ---------------------------------------------------------------- order
def order_report(s, A, b, T, nmax):
    """For n = 1..nmax: (number of trees, number satisfied exactly)."""
    W = Weights(s, A)
    rep = {}
    for n in range(1, nmax + 1):
        ok = 0
        for t in T[n]:
            val = sum((bi * gi for bi, gi in zip(b, W.G(t))), Fr(0))
            if val * gamma(t) == 1:
                ok += 1
        rep[n] = (len(T[n]), ok)
    return rep


# ---------------------------------------------------------------- levels and schedules
def levels(s, A):
    lev = []
    for i in range(s):
        deps = [j for j, v in A.get(i, {}).items() if v != 0]
        assert all(j < i for j in deps)
        lev.append(max((lev[j] + 1 for j in deps), default=0))
    return lev


def tails(s, A):
    """tail[i] = length of the longest dependency chain starting at stage i going forward (0 if nobody uses i)."""
    users = {i: [] for i in range(s)}
    for i, r in A.items():
        for j, v in r.items():
            if v != 0:
                users[j].append(i)
    tail = [0] * s
    for i in range(s - 1, -1, -1):
        tail[i] = max((tail[k] + 1 for k in users[i]), default=0)
    return tail


def edf_schedule(s, A, nsteps, P):
    """Earliest-deadline-first list schedule: stage 0 alone at step 0; at each later step, among the stages
    whose dependencies are all at earlier steps, take up to P with the smallest deadline (nsteps-1-tail),
    ties broken by stage number. Returns the list of steps (None if some stage misses its deadline)."""
    tail = tails(s, A)
    deadline = [nsteps - 1 - tail[i] for i in range(s)]
    step = [None] * s
    step[0] = 0
    for k in range(1, nsteps):
        ready = [i for i in range(1, s) if step[i] is None and
                 all(step[j] is not None and step[j] < k for j, v in A.get(i, {}).items() if v != 0)]
        ready.sort(key=lambda i: (deadline[i], i))
        for i in ready[:P]:
            step[i] = k
    if any(x is None for x in step):
        return None
    return step


def check_schedule(s, A, step, nsteps, P):
    """Assert validity; return widths."""
    assert len(step) == s and step[0] == 0
    assert all(0 <= x < nsteps for x in step)
    assert sum(1 for x in step if x == 0) == 1, 'only stage 1 at step 0'
    for i, r in A.items():
        for j, v in r.items():
            if v != 0:
                assert step[j] < step[i], ('precedence', i + 1, j + 1)
    width = [sum(1 for x in step if x == k) for k in range(nsteps)]
    assert max(width) <= P, width
    return width


def counting_bound(s, nsteps):
    return ceil(Fr(s - 1, nsteps - 1))
