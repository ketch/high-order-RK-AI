"""Checker B of game_search2: independent test of a joined tableau modulo P for the order conditions of linear
problems y' = M(t) y (caterpillar conditions): for every word w in {A, C},
        b w(A, C) 1 = int_0^1 w(J, t) 1 dt,      J = integration from 0, t = multiplication by t.
Order p means: all words of length <= p-1 hold.

Input: JSON with A, b, c, z (as written by join_b_dump.py), modulo P.
Steps:
 1. z_s != 0 for all s, A strictly lower triangular, A z = C z.
 2. Ordinary tableau: A' = Z^-1 A Z, b' = b Z (Z = diag z); check A' 1 = c.  Everything below uses (A', b', c) only.
 3. Meet in the middle (code independent of join_b.py's closure test): row pairs (b' u(A',C), q_u) with q_1 = 1,
    q_(uA) = J* q_u (J* g = int_s^1 g), q_(uC) = t q_u, spanning all |u| <= a; column pairs (v(A',C) 1, v(J,t)1), |v| <= bb.
    The bilinear form  r.x - int_0^1 q f  vanishes on all pairs iff b' u v 1 = int u^ v^ 1 for all |u| <= a, |v| <= bb;
    with a + bb = p-1 this covers every word of length <= p-1.  With a + bb = p it must NOT vanish (order exactly p).
 4. Direct test of random words (matrix-vector products, exact value of the integral): lengths p-1 (must hold) and
    p (some must fail).
usage: python linchk.py joined.json [nrandom]
"""
import json, sys, random
import flint

P = 2147483579


def inv(a):
    a %= P
    assert a
    return pow(a, P - 2, P)


def mat(rows, ncols):
    return flint.nmod_mat(rows, P) if rows else flint.nmod_mat(0, ncols, P)


def tolist(m):
    return [[int(m[i, j]) for j in range(m.ncols())] for i in range(m.nrows())]


def span(rows, ncols):
    m = mat(rows, ncols)
    r, rk = m.rref()
    return tolist(r)[:rk]


def main():
    d = json.load(open(sys.argv[1]))
    nrand = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    p = int(d['p'])
    A = [[int(v) % P for v in r] for r in d['A']]
    b = [int(v) % P for v in d['b']]
    c = [int(v) % P for v in d['c']]
    z = [int(v) % P for v in d['z']]
    n = len(c)
    print(f"{sys.argv[1]}: n = {n}, claimed order p = {p}, distinct nodes {len(set(c))}", flush=True)
    assert all(A[i][j] == 0 for i in range(n) for j in range(i, n)), 'A not strictly lower triangular'
    zeros = [i for i in range(n) if z[i] == 0]
    assert not zeros, f'zero entries of z: {zeros}'
    assert all(sum(A[i][j] * z[j] for j in range(n)) % P == c[i] * z[i] % P for i in range(n)), 'A z != C z'
    zi = [inv(v) for v in z]
    Ap = [[A[i][j] * z[j] % P * zi[i] % P for j in range(n)] for i in range(n)]
    bp = [b[j] * z[j] % P for j in range(n)]
    assert all(sum(Ap[i]) % P == c[i] for i in range(n)), 'A\' 1 != c'
    print("ordinary tableau: z has no zero entry, A' strictly lower triangular, A' 1 = c", flush=True)
    invs = [inv(i + 1) for i in range(p + 2)]

    def colpairs(deg):          # basis of span{(v 1, v^ 1) : |v| <= deg}
        nc = n + deg + 1
        B = span([[1] * n + [1] + [0] * deg], nc)
        for _ in range(deg):
            new = list(B)
            for r in B:
                x, f = r[:n], r[n:]
                assert f[deg] == 0 or False
                xa = [sum(Ap[i][j] * x[j] for j in range(i)) % P for i in range(n)]
                fa = [0] + [f[s] * invs[s] % P for s in range(deg)]
                xc = [c[i] * x[i] % P for i in range(n)]
                fc = [0] + f[:deg]
                new.append(xa + fa); new.append(xc + fc)
            B = span(new, nc)
        return B

    def rowpairs(deg):          # basis of span{(b' u, q_u) : |u| <= deg}
        nc = n + deg + 1
        B = span([bp + [1] + [0] * deg], nc)
        for _ in range(deg):
            new = list(B)
            for r in B:
                x, q = r[:n], r[n:]
                ra = [sum(x[i] * Ap[i][j] for i in range(j + 1, n)) % P for j in range(n)]
                G = [0] + [q[s] * invs[s] % P for s in range(deg)]       # int_0^s q
                G1 = sum(G) % P
                qa = [(-g) % P for g in G]
                qa[0] = (qa[0] + G1) % P                                  # int_s^1 q = G(1) - G(s)
                rc = [x[j] * c[j] % P for j in range(n)]
                qc = [0] + q[:deg]
                new.append(ra + qa); new.append(rc + qc)
            B = span(new, nc)
        return B

    def form(a, bb):            # matrix of the bilinear form on the two bases
        R = rowpairs(a); V = colpairs(bb)
        Rx = mat([r[:n] for r in R], n); Rq = mat([r[n:] for r in R], a + 1)
        Vx = mat([v[:n] for v in V], n); Vf = mat([v[n:] for v in V], bb + 1)
        H = mat([[invs[s + t] for t in range(bb + 1)] for s in range(a + 1)], bb + 1)
        Mf = Rx * Vx.transpose() - Rq * H * Vf.transpose()
        nz = sum(1 for i in range(Mf.nrows()) for j in range(Mf.ncols()) if int(Mf[i, j]))
        return len(R), len(V), nz, Mf.nrows() * Mf.ncols()

    a = (p - 1) // 2
    r1 = form(a, p - 1 - a)
    print(f"words of length <= p-1 = {p-1} (split {a} + {p-1-a}): dims {r1[0]} x {r1[1]}, nonzero entries {r1[2]} of {r1[3]}"
          f" -> {'ALL HOLD' if r1[2] == 0 else 'FAIL'}", flush=True)
    a2 = p // 2
    r2 = form(a2, p - a2)
    print(f"words of length <= p = {p} (split {a2} + {p-a2}): nonzero entries {r2[2]} of {r2[3]}"
          f" -> {'order >= p+1 (unexpected)' if r2[2] == 0 else 'some condition of length p fails (order exactly p)'}", flush=True)
    # direct random words
    rng = random.Random(7)

    def direct(word):           # word: string over 'AC', leftmost letter applied last
        x = [1] * n
        coef, deg = 1, 0
        for L in reversed(word):
            if L == 'A':
                x = [sum(Ap[i][j] * x[j] for j in range(i)) % P for i in range(n)]
                coef = coef * invs[deg] % P
            else:
                x = [c[i] * x[i] % P for i in range(n)]
            deg += 1
        lhs = sum(bp[i] * x[i] for i in range(n)) % P
        return lhs == coef * invs[deg] % P

    for L in (p - 1, p):
        words = [''.join(rng.choice('AC') for _ in range(L)) for _ in range(nrand)]
        nf = sum(1 for w in words if not direct(w))
        print(f"random words of length {L}: {nrand} tested, {nf} fail", flush=True)
    sh = [''.join(rng.choice('AC') for _ in range(rng.randrange(0, p))) for _ in range(nrand)]
    print(f"random words of length 0..{p-1}: {nrand} tested, {sum(1 for w in sh if not direct(w))} fail", flush=True)
    print('RESULT', 'PASS' if (r1[2] == 0 and r2[2] > 0) else 'FAIL', 'ordinary tableau with', n, 'stages, linear order', p, '[mod P]')


if __name__ == '__main__':
    main()
