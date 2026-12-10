"""Independent check of a method file written by refine.jl: python3 check_indep.py file [p] [digits] [cat]

With "cat": only caterpillars (every vertex has at most one non-leaf child) are checked; these are the
effective-order conditions for linear problems y' = M(t) y (caterpillars span a Hopf subalgebra).

Independent of trees.py/eosearch.jl: trees are generated here as canonical strings, the coproduct is
enumerated over subsets of edges (an edge subset is an admissible cut iff no two cut edges lie on one
path from the root), elementary weights are computed from the parsed tree strings, and the residual
    (alpha*beta)(t) - (beta*e)(t),   "a*b" = a applied first,
is evaluated for every tree with |t| <= p, using beta from the file (beta([]) = 0, beta = 0 on trees missing
from the file). It also checks that every tree of order 2..p-1 has a beta value in the file, and prints the
largest |residual| (unscaled and scaled by gamma), the classical order of the tableau and max |A|, |b|.
"""
import sys
from itertools import combinations
import mpmath as mp


def parse_tree(s):
    """'[[][[]]]' -> nested list of children."""
    stack = [[]]
    for ch in s:
        if ch == '[':
            stack.append([])
        elif ch == ']':
            node = stack.pop()
            stack[-1].append(node)
    assert len(stack) == 1 and len(stack[0]) == 1, s
    return stack[0][0]


def canon(t):
    return '[' + ''.join(sorted(canon(c) for c in t)) + ']'


def gen_trees(pmax):
    """canonical strings of all trees of order 1..pmax, by adding a leaf to every vertex."""
    levels = {1: {'[]'}}
    for n in range(2, pmax + 1):
        new = set()
        for s in levels[n - 1]:
            t = parse_tree(s)
            for path in vertices(t):
                t2 = add_leaf(t, path)
                new.add(canon(t2))
        levels[n] = new
    return levels


def vertices(t, path=()):
    yield path
    for k, c in enumerate(t):
        yield from vertices(c, path + (k,))


def add_leaf(t, path):
    if not path:
        return t + [[]]
    k = path[0]
    return t[:k] + [add_leaf(t[k], path[1:])] + t[k + 1:]


def size(t):
    return 1 + sum(size(c) for c in t)


def gamma(t):
    g = size(t)
    for c in t:
        g *= gamma(c)
    return g


def edges(t, path=()):
    """edges identified by the child's path."""
    for k, c in enumerate(t):
        yield path + (k,)
        yield from edges(c, path + (k,))


def split(t, cutset, path=()):
    """Return (trunk with cut subtrees removed, list of removed subtrees with their own cuts applied)."""
    kept, removed = [], []
    for k, c in enumerate(t):
        p = path + (k,)
        sub, rem = split(c, cutset, p)
        removed += rem
        if p in cutset:
            removed.append(sub)
        else:
            kept.append(sub)
    return kept, removed


def cuts(t):
    """yield (forest list of canonical strings, trunk canonical string or None)."""
    E = list(edges(t))
    yield [canon(t)], None
    for r in range(len(E) + 1):
        for cs in combinations(E, r):
            # admissible: no cut edge is a prefix (ancestor) of another
            ok = all(not (a != b and b[:len(a)] == a) for a in cs for b in cs)
            if not ok:
                continue
            trunk, rem = split(t, set(cs))
            yield [canon(u) for u in rem], canon(trunk)


def read_method(fn):
    A, b, beta = {}, {}, {}
    for ln in open(fn):
        if ln.startswith('#') or not ln.strip():
            continue
        w = ln.split()
        if w[0] == 'a':
            A[(int(w[1]), int(w[2]))] = mp.mpf(w[3])
        elif w[0] == 'b':
            b[int(w[1])] = mp.mpf(w[2])
        elif w[0] == 'beta':
            beta[canon(parse_tree(w[1]))] = mp.mpf(w[2])
    s = len(b)
    Am = [[A.get((i + 1, j + 1), mp.mpf(0)) for j in range(s)] for i in range(s)]
    assert all(Am[i][j] == 0 for i in range(s) for j in range(i, s)), "not explicit"
    return Am, [b[i + 1] for i in range(s)], beta


def main():
    fn = sys.argv[1]
    mp.mp.dps = int(sys.argv[3]) if len(sys.argv) > 3 else 110
    A, b, beta = read_method(fn)
    s = len(b)
    p = int(sys.argv[2]) if len(sys.argv) > 2 else max(size(parse_tree(k)) for k in beta) + 1
    levels = gen_trees(p)
    if len(sys.argv) > 4 and sys.argv[4] == 'cat':
        iscat = lambda t: sum(1 for c in t if c) <= 1 and all(iscat(c) for c in t)
        levels = {n: {ts for ts in v if iscat(parse_tree(ts))} for n, v in levels.items()}
    phi = {}

    def Phi(ts):
        if ts in phi:
            return phi[ts]
        t = parse_tree(ts)
        v = [mp.mpf(1)] * s
        for c in t:
            pc = Phi(canon(c))
            w = [mp.fsum(A[i][j] * pc[j] for j in range(s)) for i in range(s)]
            v = [v[i] * w[i] for i in range(s)]
        phi[ts] = v
        return v

    alpha = {}
    for n in range(1, p + 1):
        for ts in levels[n]:
            alpha[ts] = mp.fsum(b[i] * Phi(ts)[i] for i in range(s))
    for n in range(2, p):
        for ts in levels[n]:
            assert ts in beta, "missing beta for " + ts
    bt = lambda ts: beta.get(ts, mp.mpf(0)) if size(parse_tree(ts)) < p else mp.mpf(0)
    e = lambda ts: mp.mpf(1) / gamma(parse_tree(ts))
    worst, worst_sc = mp.mpf(0), mp.mpf(0)
    classical = p
    for n in range(1, p + 1):
        for ts in levels[n]:
            t = parse_tree(ts)
            lhs = rhs = mp.mpf(0)
            for forest, trunk in cuts(t):
                pa = mp.mpf(1); pb = mp.mpf(1)
                for u in forest:
                    pa *= alpha[u]; pb *= bt(u)
                lhs += pa * (bt(trunk) if trunk is not None else 1)
                rhs += pb * (e(trunk) if trunk is not None else 1)
            r = abs(lhs - rhs)
            worst = max(worst, r); worst_sc = max(worst_sc, r * gamma(t))
            if abs(alpha[ts] - e(ts)) * gamma(t) > mp.mpf(10) ** (-30) and n - 1 < classical:
                classical = n - 1
    print(f"{fn}: s={s} p={p} ntrees={sum(len(v) for v in levels.values())} "
          f"max|res|={mp.nstr(worst, 3)} max|gamma*res|={mp.nstr(worst_sc, 3)} classical order={classical} "
          f"max|A|,|b|={mp.nstr(max(max(abs(x) for x in row) for row in A + [b]), 5)}")


if __name__ == '__main__':
    main()
