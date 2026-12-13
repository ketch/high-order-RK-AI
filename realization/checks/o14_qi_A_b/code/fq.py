"""Own linear algebra and polynomial helpers over F_q (q prime), plain Python integers.
Polynomials are coefficient lists from t^0 upward."""
from math import factorial


class Fq:
    def __init__(s, q):
        s.q = q

    def inv(s, a):
        a %= s.q
        assert a, 'division by zero mod %d' % s.q
        return pow(a, -1, s.q)

    def rref(s, M):
        q = s.q
        M = [[a % q for a in r] for r in M]
        r = 0
        piv = []
        ncol = len(M[0]) if M else 0
        for j in range(ncol):
            i = next((i for i in range(r, len(M)) if M[i][j]), None)
            if i is None:
                continue
            M[r], M[i] = M[i], M[r]
            v = s.inv(M[r][j])
            M[r] = [a * v % q for a in M[r]]
            for i2 in range(len(M)):
                if i2 != r and M[i2][j]:
                    f = M[i2][j]
                    M[i2] = [(a - f * b) % q for a, b in zip(M[i2], M[r])]
            piv.append(j)
            r += 1
        return M[:r], piv

    def rank(s, M):
        return len(s.rref(M)[1]) if M else 0

    def ker(s, M, n):
        """basis of {x in F^n : M x = 0} (M given as a list of rows of length n)"""
        if not M:
            return [[int(i == j) for j in range(n)] for i in range(n)]
        R, pv = s.rref(M)
        out = []
        for j in range(n):
            if j in pv:
                continue
            v = [0] * n
            v[j] = 1
            for i, p in enumerate(pv):
                v[p] = -R[i][j] % s.q
            out.append(v)
        return out

    def lker(s, rows):
        """basis of left kernel: coefficient vectors a with sum_i a_i rows_i = 0"""
        n = len(rows)
        m = len(rows[0])
        return s.ker([[rows[i][j] for i in range(n)] for j in range(m)], n)

    def det(s, M):
        q = s.q
        M = [[a % q for a in r] for r in M]
        n = len(M)
        d = 1
        for j in range(n):
            i = next((i for i in range(j, n) if M[i][j]), None)
            if i is None:
                return 0
            if i != j:
                M[i], M[j] = M[j], M[i]
                d = -d
            d = d * M[j][j] % q
            v = s.inv(M[j][j])
            for i2 in range(j + 1, n):
                if M[i2][j]:
                    g = M[i2][j] * v % q
                    M[i2] = [(a - g * b) % q for a, b in zip(M[i2], M[j])]
        return d % q

    def solve_left(s, rows, b):
        """all a with sum a_i rows_i = b: returns (particular, kernel basis) or None"""
        n = len(rows)
        m = len(b)
        K = s.ker([[rows[i][j] for i in range(n)] + [(-b[j]) % s.q] for j in range(m)], n + 1)
        P = [v for v in K if v[n] % s.q]
        if not P:
            return None
        v = P[0]
        iv = s.inv(v[n])
        part = [a * iv % s.q for a in v[:n]]
        return part, s.lker(rows)

    # polynomials (lists from t^0)
    def pad(s, f, n):
        f = list(f) + [0] * (n - len(f))
        assert all(a % s.q == 0 for a in f[n:]), 'degree too large'
        return [a % s.q for a in f[:n]]

    def J(s, f):
        return [0] + [a * s.inv(i + 1) % s.q for i, a in enumerate(f)]

    def T(s, f):
        return [0] + [a % s.q for a in f]

    def shift(s, f, y):
        """(t - y) f"""
        tf = s.T(f)
        return [(a - y * b) % s.q for a, b in zip(tf, list(f) + [0])]

    def lin(s, *terms):
        n = max(len(f) for _, f in terms)
        r = [0] * n
        for c, f in terms:
            for j, b in enumerate(f):
                r[j] = (r[j] + c * b) % s.q
        return r

    def iszero(s, f):
        return all(a % s.q == 0 for a in f)

    def B(s, f, g):
        """B(f,g) = int_0^1 f(t) g(1-t) dt"""
        q = s.q
        tot = 0
        for i, a in enumerate(f):
            if a % q == 0:
                continue
            for j, b in enumerate(g):
                if b % q == 0:
                    continue
                tot += a * b * factorial(i) * factorial(j) % q * s.inv(factorial(i + j + 1))
        return tot % q

    def peval(s, f, y):
        r = 0
        for a in reversed(f):
            r = (r * y + a) % s.q
        return r

    def proots(s, f):
        """roots in F_q of a polynomial (brute force; q is small)"""
        f = [a % s.q for a in f]
        if not any(f):
            return None
        return [y for y in range(s.q) if s.peval(f, y) == 0]


KC = [0, 1, -27, 225, -825, 1485, -1287, 429]     # K = t - 27 t^2 + ... + 429 t^7 (from t^0)
