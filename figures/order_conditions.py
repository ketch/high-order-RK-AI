"""Number of order conditions of Runge-Kutta methods for nonlinear problems, computed exactly.

trees(n)  = number of rooted trees with n vertices (OEIS A000081): new conditions at order n.
count(p)  = trees(1) + ... + trees(p): conditions for order p.
crossings = for each k, the least p with count(p) >= 10**k.

Used for the top axes of stage_bounds.svg, stage_differences.svg and stage_bounds_large.svg.
Run as a script (python3 figures/order_conditions.py) to print the crossing table: for k = 1..43, the
first p with count(p) >= 10**k (5, 8, 10, 13, 15, 17, 20, ..., 99).
"""
from functools import lru_cache


@lru_cache(maxsize=None)
def trees(n):
    """A000081 by the recurrence n a(n+1) = sum_{k=1}^n (sum_{d | k} d a(d)) a(n-k+1), a(1) = 1."""
    if n == 1:
        return 1
    m = n - 1
    s = sum(sum(d * trees(d) for d in range(1, k + 1) if k % d == 0) * trees(m - k + 1) for k in range(1, m + 1))
    assert s % m == 0
    return s // m


def count(p):
    return sum(trees(n) for n in range(1, p + 1))


# Known values: A000081 and its partial sums.
assert [trees(n) for n in range(1, 11)] == [1, 1, 2, 4, 9, 20, 48, 115, 286, 719]
assert [count(p) for p in range(1, 11)] == [1, 2, 4, 8, 17, 37, 85, 200, 486, 1205]


def _trees_euler(N):
    """Independent check: coefficients of A(x) = x prod_k (1 - x^k)^(-a(k)) (multisets of subtrees)."""
    from math import comb
    a = [0, 1]
    for n in range(2, N + 1):
        poly = [1] + [0] * (n - 1)  # prod_{k < n} (1 - x^k)^(-a(k)) up to x^(n-1)
        for k in range(1, n):
            new = [0] * n
            for i, c in enumerate(poly):
                for j in range(0, (n - 1 - i) // k + 1):
                    new[i + j * k] += c * comb(a[k] + j - 1, j)
            poly = new
        a.append(poly[n - 1])
    return a


assert _trees_euler(100)[1:] == [trees(n) for n in range(1, 101)]


def crossings(pmax):
    """{k: least p <= pmax with count(p) >= 10**k}, for k = 1, 2, ... as long as such p exists."""
    out, k = {}, 1
    for p in range(1, pmax + 1):
        while count(p) >= 10**k:
            out[k] = p
            k += 1
    return out


if __name__ == "__main__":
    c = crossings(100)
    print("k  first p with count(p) >= 10^k  count(p-1)  count(p)")
    for k, p in c.items():
        print(f"{k:2d}  {p:3d}  {count(p - 1):.4g}  {count(p):.4g}")
    print("count(31) =", count(31), " count(100) = %.4g" % count(100))
