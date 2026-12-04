"""Constructor: generic order-condition residuals (any field supporting +,*,/ with ints): gamma(t) b^T Phi(t) - 1.
Own tree generator (independent of certify19/rkorder.py): trees as sorted tuples of children (canonical form)."""
from functools import lru_cache


@lru_cache(maxsize=None)
def trees_of(n):
    """all rooted trees with n vertices, canonical form = sorted tuple of children."""
    if n == 1:
        return ((),)
    res = set()
    # partitions of n-1 into child sizes (non-increasing), then multisets of trees
    def parts(rem, mx):
        if rem == 0:
            yield []
            return
        for k in range(min(rem, mx), 0, -1):
            for rest in parts(rem - k, k):
                yield [k] + rest
    for p in parts(n - 1, n - 1):
        def choose(idx, acc):
            if idx == len(p):
                res.add(tuple(sorted(acc)))
                return
            for t in trees_of(p[idx]):
                choose(idx + 1, acc + [t])
        choose(0, [])
    return tuple(sorted(res))


def size(t):
    return 1 + sum(size(u) for u in t)


def density(t):
    g = size(t)
    for u in t:
        g *= density(u)
    return g


def residuals(A, b, pmax, zero, one):
    """returns list of (tree, gamma(t) b^T Phi(t) - 1)."""
    s = len(b)
    cache = {}

    def phi(t):
        if t in cache:
            return cache[t]
        v = [one] * s
        for u in t:
            w = aphi(u)
            v = [v[i] * w[i] for i in range(s)]
        cache[t] = v
        return v

    acache = {}

    def aphi(u):
        if u in acache:
            return acache[u]
        p = phi(u)
        w = [sum((A[i][j] * p[j] for j in range(i)), zero) for i in range(s)]
        acache[u] = w
        return w

    out = []
    for n in range(1, pmax + 1):
        for t in trees_of(n):
            p = phi(t)
            out.append((t, density(t) * sum((b[i] * p[i] for i in range(s)), zero) - one))
    return out


if __name__ == "__main__":
    counts = [len(trees_of(n)) for n in range(1, 13)]
    print(counts, sum(counts[:11]))
