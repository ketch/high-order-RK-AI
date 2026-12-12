"""Independent check of the stored low_c1 methods: order conditions (own tree enumeration from my_ms.py), structure.

usage: python3 check_methods.py FILE s p
Prints: max residual |b.Phi(t) - 1/gamma(t)| over all trees of order <= p and of order p+1, entries of interest
(a_11, b_1, a_ss, c_s, b_s), zero rows, nodes equal to 0, and the dimensions of the origin-row space
{u: uA = 0, uC = 0} and origin-column space {x: Ax = 0, Cx = x} (numerical rank of [A, C] and [A; C - I], 80 digits).
"""
import sys
import mpmath as mp
from my_ms import trees_through, order_of, gamma_of

mp.mp.dps = 80


def read(fn, s):
    A = [[mp.mpf(0)] * s for _ in range(s)]
    b = [mp.mpf(0)] * s
    for l in open(fn):
        if l.startswith('#') or not l.strip():
            continue
        w = l.split()
        if w[0] == 'a':
            A[int(w[1]) - 1][int(w[2]) - 1] = mp.mpf(w[3])
        elif w[0] == 'b':
            b[int(w[1]) - 1] = mp.mpf(w[2])
    return A, b


def numrank(M, tol):
    sv = mp.svd_r(mp.matrix(M), compute_uv=False)
    return sum(1 for x in sv if x > tol), [mp.nstr(x, 3) for x in sv]


def main(fn, s, p):
    A, b = read(fn, s)
    for i in range(s):
        for j in range(i + 1, s):
            assert A[i][j] == 0
    c = [sum(A[i]) for i in range(s)]
    cache = {}

    def Phi(t):
        if t not in cache:
            v = [mp.mpf(1)] * s
            for u in t:
                w = Phi(u)
                v = [v[i] * sum(A[i][j] * w[j] for j in range(s)) for i in range(s)]
            cache[t] = v
        return cache[t]
    res = {}
    for t in trees_through(p + 1):
        r = abs(sum(b[i] * Phi(t)[i] for i in range(s)) - mp.mpf(1) / gamma_of(t))
        o = order_of(t)
        res[o] = max(res.get(o, 0), r)
    print(fn)
    print('  max residual by order:', {o: mp.nstr(r, 3) for o, r in sorted(res.items())})
    print('  a_11 =', mp.nstr(A[0][0], 12), ' b_1 =', mp.nstr(b[0], 5), ' a_ss =', mp.nstr(A[s - 1][s - 1], 5),
          ' c_s =', mp.nstr(c[s - 1], 20), ' b_s =', mp.nstr(b[s - 1], 20))
    print('  nodes c =', [mp.nstr(x, 6) for x in c])
    print('  diagonal =', [mp.nstr(A[i][i], 6) for i in range(s)])
    print('  zero rows (max |a_ij| < 1e-30):', [i + 1 for i in range(s) if max(abs(x) for x in A[i]) < mp.mpf('1e-30')])
    print('  nodes |c_i| < 1e-30:', [i + 1 for i in range(s) if abs(c[i]) < mp.mpf('1e-30')])
    tol = mp.mpf('1e-30')
    # origin rows: u [A, C] = 0  -> dim = s - rank([A, C])
    M1 = [[A[i][j] for j in range(s)] + [c[i] if j == i else 0 for j in range(s)] for i in range(s)]
    r1, sv1 = numrank(M1, tol)
    # origin columns: [A; C - I] x = 0 -> dim = s - rank
    M2 = [[A[i][j] for j in range(s)] for i in range(s)] + [[(c[i] - 1) if j == i else 0 for j in range(s)] for i in range(s)]
    r2, sv2 = numrank(M2, tol)
    print('  dim origin-row space =', s - r1, '  dim origin-column space =', s - r2)


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
