"""Checker B, realization/rkn/order10: own code (no import from the checked folder).

- read(fn): read a stored RKN method (lines "a i j v", "c i v", "d i v" (y' weights), "b i v" (y weights)),
  values as exact Fractions (decimals and p/q both accepted).
- sntrees(wmax): SN-trees for y'' = f(t, y), derived directly from the stage equations
      Y_i = y0 + c_i h y0' + h^2 sum_j a_ij f(t0 + c_i h, Y_j)
  (t is treated as a component with t'' = 0, so dependence on t gives the same trees as dependence on y').
  A tree is (k, kids): a fat vertex (a derivative of f) with k meagre leaves (each a factor c h y0') and fat
  subtrees kids (each a factor h^2 a f(...)). Weight w = 2 #fat + #meagre = power of h in the y-term.
- Exact values from the Picard form of the true solution: y(tau h) = y0 + tau h y0' + h^2 int_0^tau (tau-s) f ds,
  so the "exact stage weight" of tree t is alpha(t) tau^(w-2) with
      alpha(t) = prod over kids u of alpha(u) / ((w(u)-1) w(u)),
  y'-condition:  sum_i d_i Phi_i(t) = alpha(t) / (w-1)           (needed for w <= p+1),
  y-condition:   sum_i b_i Phi_i(t) = alpha(t) / ((w-1) w)       (needed for w <= p),
  where Phi_i(t) = c_i^k prod over kids u of (sum_j a_ij Phi_j(u)).
  This derivation is independent of HNW's SN-tree bookkeeping (no symmetry factors are needed: both sides are
  coefficients of the same elementary differential).
"""
from fractions import Fraction
from functools import lru_cache


def parse_val(s):
    if '/' in s:
        p, q = s.split('/')
        return Fraction(int(p), int(q))
    return Fraction(s)  # Fraction accepts decimal strings with exponents exactly


def read_raw(fn):
    """Raw layout of the search drivers: '#' header, then one line: A strictly lower row by row, c, d, b."""
    vals = []
    for line in open(fn):
        if line.startswith('#') or not line.strip():
            continue
        vals += [parse_val(v) for v in line.split()]
    n = len(vals)
    s = next(s for s in range(1, 40) if s * (s - 1) // 2 + 3 * s == n)
    Am = [[Fraction(0)] * s for _ in range(s)]
    k = 0
    for i in range(s):
        for j in range(i):
            Am[i][j] = vals[k]; k += 1
    c, d, b = vals[k:k + s], vals[k + s:k + 2 * s], vals[k + 2 * s:k + 3 * s]
    return Am, c, d, b


def read(fn):
    if fn.split('/')[-1].startswith(('raw_', 'cand_')):
        return read_raw(fn)
    A, c, d, b = {}, {}, {}, {}
    for line in open(fn):
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        f = line.split()
        if f[0] == 'a':
            A[(int(f[1]) - 1, int(f[2]) - 1)] = parse_val(f[3])
        elif f[0] in 'cdb':
            {'c': c, 'd': d, 'b': b}[f[0]][int(f[1]) - 1] = parse_val(f[2])
        else:
            raise ValueError('unexpected line: ' + line)
    s = len(c)
    assert set(c) == set(range(s)) and set(d) == set(range(s)) and set(b) == set(range(s)), fn
    for (i, j) in A:
        assert 0 <= j < i < s, ('not strictly lower', i, j)
    Am = [[A.get((i, j), Fraction(0)) for j in range(s)] for i in range(s)]
    return Am, [c[i] for i in range(s)], [d[i] for i in range(s)], [b[i] for i in range(s)]


def weight(t):
    k, kids = t
    return 2 + k + sum(weight(u) for u in kids)


@lru_cache(maxsize=None)
def trees_of_weight(w):
    """All SN-trees of weight exactly w (canonical: kids sorted)."""
    out = []
    if w < 2:
        return ()
    for k in range(0, w - 1):
        rest = w - 2 - k
        for kids in multisets(rest, None):
            out.append((k, kids))
    return tuple(out)


def multisets(total, maxtree):
    """Sorted (non-increasing) tuples of trees with total weight `total`; each tree <= maxtree in the order key."""
    if total == 0:
        return [()]
    res = []
    for w in range(2, total + 1):
        for t in trees_of_weight(w):
            if maxtree is not None and key(t) > key(maxtree):
                continue
            for tail in multisets(total - w, t):
                res.append((t,) + tail)
    return res


def key(t):
    return (weight(t), t[0], tuple(key(u) for u in t[1]))


def sntrees(wmax):
    out = []
    for w in range(2, wmax + 1):
        out.extend(trees_of_weight(w))
    return out


@lru_cache(maxsize=None)
def alpha(t):
    k, kids = t
    r = Fraction(1)
    for u in kids:
        wu = weight(u)
        r *= alpha(u) / ((wu - 1) * wu)
    return r


def conditions(p):
    """List of (tree, kind, exact) with kind 'd' (y' weights) or 'b' (y weights) for order p."""
    out = []
    for t in sntrees(p + 1):
        w = weight(t)
        out.append((t, 'd', alpha(t) / (w - 1)))
        if w <= p:
            out.append((t, 'b', alpha(t) / ((w - 1) * w)))
    return out


def stage_weights(t, A, c, s, cache, zero):
    """Phi_i(t), i = 0..s-1, generic arithmetic (works with Fraction, mpf, mpfr)."""
    if t in cache:
        return cache[t]
    k, kids = t
    phi = [c[i] ** k if k > 0 else zero + 1 for i in range(s)]
    for u in kids:
        pu = stage_weights(u, A, c, s, cache, zero)
        g = [sum((A[i][j] * pu[j] for j in range(i)), zero) for i in range(s)]
        phi = [phi[i] * g[i] for i in range(s)]
    cache[t] = phi
    return phi


def residuals(A, c, d, b, conds, zero):
    s = len(c)
    cache = {}
    r = []
    for (t, kind, ex) in conds:
        phi = stage_weights(t, A, c, s, cache, zero)
        wv = d if kind == 'd' else b
        r.append(sum((wv[i] * phi[i] for i in range(s)), zero) - ex)
    return r


if __name__ == '__main__':
    for p in range(1, 13):
        print(p, len(conditions(p)))
