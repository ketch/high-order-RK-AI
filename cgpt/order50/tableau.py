"""Realize the signed stages and assemble the endpoint formula of Theorem E."""
from math import factorial

from flint import arb as B, arb_mat as BM, nmod_mat, ctx

from moments import Q, Mat, marks

ctx.prec = 4096
ctx.threads = 1


def mix(weights, rows, n):
    out = [B(0) for i in range(n)]
    for i, t in weights:
        t = B(t)
        for j, u in enumerate(rows[i]):
            out[j] += t * u
    return out


def assemble(s):
    """Generalized tableau A, signed rows R and normalization column z."""
    A = []
    R = []
    z = []
    for i, (x, (k, f, _), (g, m)) in enumerate(zip(s.nodes, s.rows, s.moves)):
        if i == 0:
            A.append([])
            R.append([B(1)])
            z.append(B(1))
            continue
        gg = mix(g, R, i)
        mm = mix(m, R, i)
        for j in range(i):
            if x == s.nodes[j]:
                assert mm[j].is_zero(), (i, j)
            else:
                mm[j] /= B(x - s.nodes[j])
        a = gg[:]
        for j in range(i):
            if not mm[j].is_zero():
                for l, t in enumerate(A[j]):
                    a[l] += mm[j] * t
        A.append(a)
        z.append(B(f[0]) + sum((p * q for p, q in zip(mm, z))))
        R.append([-v for v in mm] + [B(1)])
        if not s.linear:
            assert all(t.is_zero() or s.v[j] >= s.v[i] for j, t in enumerate(R[-1]))
        assert (sum((q * v for q, v in zip(a, z))) - B(x) * z[-1]).contains(0)
    return (A, R, z)


def matrix(a, n=None):
    if n is None:
        n = len(a)
    return BM([r + [B(0)] * (n - len(r)) for r in a])


def join(P, Beta, idx, marks, Ab, cb, zb, rho, H, d):
    """Interpolate the dense defect and add the reflected linear correction."""
    n = len(Beta)
    e = len(H) - 1
    n1 = len(P)
    n2 = len(Ab)
    N = n1 + n2
    poly = Mat([[t ** k for k in range(len(marks))] for t in marks]).inv()
    lag = BM(poly)

    def V(xs, k):
        return BM([[B(x ** i) for i in range(k)] for x in xs])
    beta = BM([[B(0)] * N] + [[b / (k + 1) for b in r] + [B(0)] * n2 for k, r in enumerate(Beta)])
    M = matrix([P[i] for i in idx], N)
    gap = lag * (M - V(marks, n + 1) * beta)
    for i in range(gap.nrows()):
        for j in range(n1):
            beta[i, j] += gap[i, j]
    Db = BM([[beta[i + 1, j] * (i + 1) for j in range(N)] for i in range(n)])
    delta = BM(len(idx), N)
    for i, j in enumerate(idx):
        delta[i, j] = 1
    F = delta - V(marks, n) * Db
    # Integral of (1-t)^i times J(t^k), followed by interpolation at the marks.
    W = Mat([[Q(factorial(i) * factorial(k), factorial(i + k + 2))
              for k in range(len(marks))] for i in range(e + 1)]) * poly
    X = [1 - d * c for c in cb]
    z = []
    for x, r in zip(X, rho):
        pi = Q(1)
        for y in marks:
            pi *= x - y
        if not pi:
            assert r.is_zero()
            z.append(B(1))
        else:
            assert not r.contains(0), (x, r)
            z.append(r / B(pi))
    D = BM(n2, N)
    for s in range(n2):
        D[s, N - 1 - s] = 1
    G = D - V(X, n) * Db - V(X, len(marks)) * lag * F
    for i in range(n2):
        for j in range(N):
            G[i, j] *= z[i]
    hh = BM([[H[k][i] / B(d ** k) for k in range(e + 1)] for i in range(n2)])
    add = hh * BM(W) * F + matrix(Ab).transpose() * G * B(d)
    Xrows = V(X, n + 1) * beta
    for i in range(n2):
        for j in range(N):
            Xrows[i, j] += add[i, j] / z[i]
    A = [*P]
    for i in reversed(range(n2)):
        r = [Xrows[i, j] for j in range(N)]
        assert all((t.is_zero() for t in r[len(A):]))
        A.append(r[:len(A)])
    quad = Mat([[Q(1, k + 1) for k in range(len(marks))]]) * poly
    out = V([Q(1)], n + 1) * beta + BM(quad) * F + BM([zb]) * G
    return (A, out.tolist()[0])


def interpolate(s, ms):
    A, R, z = assemble(s)
    assert all((not t.contains(0) for t in z))
    A = [[v * z[j] / z[i] for j, v in enumerate(row)] for i, row in enumerate(A)]
    available = [j for j, (degree, _, _) in enumerate(s.rows) if degree >= 23]
    def height(j):
        return sum(t.numerator.bit_length() + t.denominator.bit_length()
                   for t in s.rows[j][1][:24])
    ids = sorted(available, key=height)
    # A full minor mod p proves invertibility over Q. Arb encloses its solve.
    prime = 1000000007
    def residue(t):
        return int(t.numerator) * pow(int(t.denominator), -1, prime) % prime
    M = nmod_mat([[residue(t) for t in s.rows[j][1][:24]] for j in ids], prime).transpose()
    T, r = M.rref()
    assert r == 24
    ids = [ids[next((j for j in range(T.ncols()) if T[i, j]))] for i in range(24)]
    F = BM([[B(t) for t in s.rows[j][1][:24]] for j in ids])
    V = BM([[R[j][i] * z[i] if i <= j else B(0) for i in range(len(A))] for j in ids])
    H = F.solve(V).tolist()
    assert all((t.is_finite() for row in H for t in row))
    idx = []
    for x in ms:
        i = next((j for j in marks(s, 24) if s.nodes[j] == x), None)
        if i is None:
            i = len(A)
            row = (BM([[B(x ** (k + 1) / (k + 1)) for k in range(24)]]) * BM(H)).tolist()[0]
            A.append(row + [B(0)] * (i - len(row)))
        idx.append(i)
    for row in H:
        row.extend([B(0)] * (len(A) - len(row)))
    return (A, H, idx)
