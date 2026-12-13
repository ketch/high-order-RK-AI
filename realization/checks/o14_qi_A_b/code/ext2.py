"""F_{p^2} = F_p[y]/(Q) for an irreducible quadratic Q, and the Lemma-2 test at the root y (own code).
Used for the Gb place, where q(y) is irreducible modulo p."""


class Fp2:
    def __init__(s, p, Q):
        d0, d1, d2 = [a % p for a in Q]
        assert d2
        i2 = pow(d2, -1, p)
        s.p = p
        s.c0, s.c1 = d0 * i2 % p, d1 * i2 % p          # y^2 = -c1 y - c0
        s.zero, s.one, s.gen = (0, 0), (1, 0), (0, 1)

    def add(s, a, b): return ((a[0] + b[0]) % s.p, (a[1] + b[1]) % s.p)
    def sub(s, a, b): return ((a[0] - b[0]) % s.p, (a[1] - b[1]) % s.p)
    def emb(s, a): return (a % s.p, 0)

    def mul(s, a, b):
        p = s.p
        x0 = a[0] * b[0]
        x1 = a[0] * b[1] + a[1] * b[0]
        x2 = a[1] * b[1]
        return ((x0 - x2 * s.c0) % p, (x1 - x2 * s.c1) % p)

    def iszero(s, a): return a[0] % s.p == 0 and a[1] % s.p == 0

    def inv(s, a):
        # (a0 + a1 y)^{-1}: norm N = a0^2 - a0 a1 c1 + a1^2 c0 (conjugate y' = -c1 - y)
        p = s.p
        a0, a1 = a
        conj = ((a0 - a1 * s.c1) % p, (-a1) % p)
        n = s.mul(a, conj)
        assert n[1] == 0 and n[0], 'not invertible'
        iv = pow(n[0], -1, p)
        return (conj[0] * iv % p, conj[1] * iv % p)

    def rref(s, M):
        M = [list(r) for r in M]
        r = 0
        piv = []
        for j in range(len(M[0]) if M else 0):
            i = next((i for i in range(r, len(M)) if not s.iszero(M[i][j])), None)
            if i is None:
                continue
            M[r], M[i] = M[i], M[r]
            v = s.inv(M[r][j])
            M[r] = [s.mul(v, x) for x in M[r]]
            for i2 in range(len(M)):
                if i2 != r and not s.iszero(M[i2][j]):
                    f = M[i2][j]
                    M[i2] = [s.sub(x, s.mul(f, y)) for x, y in zip(M[i2], M[r])]
            piv.append(j)
            r += 1
        return M[:r], piv

    def rank(s, M): return len(s.rref(M)[1]) if M else 0

    def lker(s, rows):
        n = len(rows)
        m = len(rows[0])
        R, pv = s.rref([[rows[i][j] for i in range(n)] for j in range(m)])
        out = []
        for j in range(n):
            if j in pv:
                continue
            v = [s.zero] * n
            v[j] = s.one
            for i, q in enumerate(pv):
                v[q] = s.sub(s.zero, R[i][j])
            out.append(v)
        return out


def lemma2_at_root(D, Q):
    """Lemma 2 test of N3 at the root y = gen of Q in F_p[y]/(Q); D: LeftData over F_p"""
    F = D.F
    E = Fp2(F.q, Q)
    y = E.gen
    u1, u2 = D.U
    emb = lambda v: [E.emb(a) for a in v]
    tu = [D.co(F.T(u)) for u in (u1, u2)]
    uu = [D.co(u) for u in (u1, u2)]
    rows = [[E.sub(E.emb(a), E.mul(y, E.emb(b))) for a, b in zip(tu[i], uu[i])] for i in range(2)]
    rows += [emb(D.co(F.J(u1))), emb(D.co(F.J(u2))), emb(D.co(D.K))]
    N = E.lker(rows)
    if len(N) != 1:
        return 'EXAMINE kernel %d' % len(N)
    a = N[0]
    us = [E.add(E.mul(a[0], E.emb(x)), E.mul(a[1], E.emb(z))) for x, z in zip(u1, u2)]
    up = [E.add(E.mul(a[2], E.emb(x)), E.mul(a[3], E.emb(z))) for x, z in zip(u1, u2)]
    if all(E.iszero(x) for x in us) or all(E.iszero(x) for x in up):
        return 'EXAMINE u = 0'
    Jv = lambda v: [E.zero] + [E.mul(x, E.emb(pow(i + 1, -1, F.q))) for i, x in enumerate(v[:-1])]
    Tv = lambda v: [E.zero] + v[:-1]
    Kv = emb(D.K)
    if E.rank([us, up]) == 2:
        r = E.rank([up, Jv(us), Kv, Jv(up), Tv(up)])
        return ('independent', 'Lemma 2 (i) holds' if r <= 4 else 'Lemma 2 (i) FAILS (rank %d)' % r)
    ok = all(E.rank([Jv(emb(w)), us, Kv, Jv(us)]) <= 3 for w in D.U)
    return ('parallel', 'Lemma 2 (ii) holds' if ok else 'Lemma 2 (ii) FAILS')
