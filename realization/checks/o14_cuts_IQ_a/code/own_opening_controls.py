"""Own end-to-end positive controls for the cuts I and Q at genuine ordinary II-beta F2 ends, modulo a prime.

Built from the definitions in interior/README.md ("The opening equations common to the branches") and
interior/end_checks/README.md, with own code (no ChatGPT module is imported).  Normalized units c = 1.
  q_4 = t(t-1)(t-1/2)(t-k);  stage-seven moments F_j = k^j - k^3(6k^2-15k+10);
  beta rows A_1 = 1, P_1 = 0, A_{j+1} = x A_j, P_{j+1} = x P_j + F_j;  N = uA + vP, [u:v] = [p:-e],
  e = A(J^2 q_4), p = P(J^2 q_4);  V = U_5(9) = common kernel of the rows F, N, NJ on V_5
  ((NJ)_j = N_{j+1}/(j+1));  h = (t-x) q_4.
For each x (k fixed) the script searches f = h + lam*q in V (q a second kernel vector) satisfying the F2 flag
(all 5x5 minors of [h, q, th, tq, Jf] vanish) and the tail (J^2 q in Q_2(f), i.e. det[Q_2(f), J^2 q] = 0),
with rank Q_2(f) = 6 and f_1 f_5 != 0, then
  S = the normal of Q_2(f) = <f, tf, t^2 f, Jf, tJf, J^2 f>  (the stage-eleven functional),
  G = the node with (t-G) V in <f, tf, Jf>,
and evaluates the prefix quantities with S.  Regular ends (q_* = t(t-1)(t-k)(t-x) not in V): expect
P_G(1) = 0, D(G) = E(G), U(G) = V(G) (c = 1), Res(F,B) = 0, J_4 != 0, hence I = 0 when Res(D,E) != 0.
Common-quartic ends (q_* in V): expect Q = det M = 0 (round3.md) with a = coefficients of f/t.
All statements are [M] (modulo the prime used).
"""
import sys

p = int(sys.argv[1]) if len(sys.argv) > 1 else 10007
ks = [int(v) for v in sys.argv[2].split(',')] if len(sys.argv) > 2 else [2, 3]


def inv(a):
    return pow(a % p, p - 2, p)


def frac(a, b):
    return a * inv(b) % p


# polynomials: lists of coefficients, index = power of t (index 0 = constant)
def pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i+j] = (out[i+j] + x*y) % p
    return out


def padd(a, b):
    n = max(len(a), len(b))
    return [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)]


def pscale(a, s):
    return [x*s % p for x in a]


def Jint(a):
    return [0] + [x * inv(i + 1) % p for i, x in enumerate(a)]


def T(a):
    return [0] + list(a)


def vec(a, n):
    """coefficients of t^1..t^n (constant term must vanish)."""
    a = list(a) + [0] * (n + 1)
    assert a[0] % p == 0
    assert all(x % p == 0 for x in a[n+1:])
    return [x % p for x in a[1:n+1]]


def rank_and_null(rows, ncols):
    """Row-reduce; return rank and a basis of the right null space."""
    M = [list(r) for r in rows]
    piv = []
    r = 0
    for c in range(ncols):
        pr = next((i for i in range(r, len(M)) if M[i][c] % p), None)
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        iv = inv(M[r][c])
        M[r] = [x * iv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                f = M[i][c]
                M[i] = [(x - f*y) % p for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    free = [c for c in range(ncols) if c not in piv]
    null = []
    for fc in free:
        v = [0] * ncols
        v[fc] = 1
        for i, c in enumerate(piv):
            v[c] = (-M[i][fc]) % p
        null.append(v)
    return r, null


def det(M):
    M = [list(r) for r in M]
    n = len(M)
    d = 1
    for c in range(n):
        pr = next((i for i in range(c, n) if M[i][c] % p), None)
        if pr is None:
            return 0
        if pr != c:
            M[c], M[pr] = M[pr], M[c]
            d = -d
        d = d * M[c][c] % p
        iv = inv(M[c][c])
        for i in range(c + 1, n):
            if M[i][c] % p:
                f = M[i][c] * iv % p
                M[i] = [(x - f*y) % p for x, y in zip(M[i], M[c])]
    return d % p


def minors5(cols):
    """all 5x5 minors of a 6x5 matrix given by 5 columns of length 6."""
    out = []
    for skip in range(6):
        out.append(det([[cols[j][i] for j in range(5)] for i in range(6) if i != skip]))
    return out


# ---------- prefix quantities modulo p (own implementation of the definitions) ----------
def ev(a, x):
    s = 0
    for c in reversed(a):
        s = (s * x + c) % p
    return s


def prefix_at(S, G):
    """S = [S_1..S_7]; values at a given node G of P_G (4 coeffs), D, E, U, V."""
    S = [None] + list(S)
    H = [None] + [(S[j+1] - G*S[j]) % p for j in range(1, 7)]
    A = [[H[1+i+j] for j in range(4)] for i in range(3)]
    P = [(-1)**k * det([row[:k] + row[k+1:] for row in A]) % p for k in range(4)]
    D = 2 * sum(P[k] * S[k+4] * inv((k+3)*(k+4)) for k in range(4)) % p
    E = sum(P[k] * S[k+3] * inv((k+2)*(k+3)) for k in range(4)) % p
    U = 2 * sum(P[k] * H[k+3] * inv(k+3) for k in range(4)) % p
    Vv = sum(P[k] * H[k+2] * inv(k+2) for k in range(4)) % p
    return P, D, E, U, Vv


def interp(xs, ys):
    """Lagrange interpolation mod p, coefficient list."""
    n = len(xs)
    out = [0] * n
    for i in range(n):
        num = [1]
        den = 1
        for j in range(n):
            if j != i:
                num = pmul(num, [(-xs[j]) % p, 1])
                den = den * (xs[i] - xs[j]) % p
        out = padd(out, pscale(num, ys[i] * inv(den)))
    return out


def sylv_res(a, b, da, db):
    a = (list(a) + [0]*(da+1))[:da+1][::-1]
    b = (list(b) + [0]*(db+1))[:db+1][::-1]
    n = da + db
    rows = [[0]*s + a + [0]*(n - da - 1 - s) for s in range(db)]
    rows += [[0]*s + b + [0]*(n - db - 1 - s) for s in range(da)]
    return det(rows)


def prefix_res(S):
    xs = list(range(1, 14))
    vals = [prefix_at(S, x) for x in xs]
    D = interp(xs[:4], [v[1] for v in vals[:4]]); E = interp(xs[:4], [v[2] for v in vals[:4]])
    F = interp(xs[:8], [(v[1]*v[4] - v[2]*v[3]) % p for v in vals[:8]])
    B = interp(xs, [sum(v[0][k] * pow(v[1], k, p) * pow(v[2], 3-k, p) for k in range(4)) % p for v in vals])
    for x, v in zip(xs, vals):     # consistency with the degree bounds
        assert ev(D, x) == v[1] and ev(E, x) == v[2]
    R1 = sylv_res(F, B, 7, 12); R2 = sylv_res(D, E, 3, 3)
    J4 = det([[S[i+j] for j in range(4)] for i in range(4)])
    return R1, R2, J4, (D, E, F, B)


def quartic_det(f, S):
    """Q = det M of round3.md; a_i = f_{i+1}, m_i = S_{i+3}/((i+2)(i+3))."""
    a = [f[i] for i in range(1, 6)]
    m = [S[i+2] * inv((i+2)*(i+3)) % p for i in range(5)]
    b = -sum(a[i]*m[i+1] for i in range(4)) % p
    d = (-a[4]*sum(a[i]*m[i+2] for i in range(3)) - a[3]*b) % p
    M = [[m[0], m[1], m[2], a[4]*m[3]], [m[1], m[2], m[3], a[4]*m[4]], [m[2], m[3], m[4], b],
         [a[4]*m[3], a[4]*m[4], b, d]]
    return det(M), sum(x*y for x, y in zip(a, m)) % p


# ---------- the opening ----------
def opening(k, x):
    Fj = [None] + [(pow(k, j, p) - pow(k, 3, p) * (6*k*k - 15*k + 10)) % p for j in range(1, 7)]
    A = [None, 1]; P = [None, 0]
    for j in range(1, 6):
        A.append(x * A[j] % p); P.append((x * P[j] + Fj[j]) % p)
    half = inv(2)
    q4 = pmul(pmul(pmul([0, 1], [(-1) % p, 1]), [(-half) % p, 1]), [(-k) % p, 1])
    j2 = vec(Jint(Jint(q4)), 6)
    e = sum(A[j] * j2[j-1] for j in range(1, 7)) % p
    pp = sum(P[j] * j2[j-1] for j in range(1, 7)) % p
    if e == 0 and pp == 0:
        return None
    u, v = pp, (-e) % p
    N = [None] + [(u*A[j] + v*P[j]) % p for j in range(1, 7)]
    rows = [[Fj[j] for j in range(1, 6)], [N[j] for j in range(1, 6)],
            [N[j+1] * inv(j+1) % p for j in range(1, 6)]]
    r, null = rank_and_null(rows, 5)
    if r != 3:
        return None
    h = pmul([(-x) % p, 1], q4)
    hv = vec(h, 5)
    assert all(sum(rw[i]*hv[i] for i in range(5)) % p == 0 for rw in rows), 'h not in V'
    qstar = pmul(pmul(pmul([0, 1], [(-1) % p, 1]), [(-k) % p, 1]), [(-x) % p, 1])
    qs = vec(qstar, 5)
    common = all(sum(rw[i]*qs[i] for i in range(5)) % p == 0 for rw in rows)
    # second basis vector of V, independent of h
    basis = [[0] + v for v in null]
    q = next(b for b in basis if rank_and_null([vec(h, 5), b[1:]], 5)[0] == 2)
    return h, q, common, qstar


def Q2cols(f):
    return [vec(c, 7) for c in (f, T(f), T(T(f)), Jint(f), T(Jint(f)), Jint(Jint(f)))]


def search(k, want):
    found = []
    for x in range(2, p):
        if x in (k % p, 1, inv(2)):
            continue
        op = opening(k, x)
        if op is None:
            continue
        h, q, common, qstar = op
        if (want == 'regular') == common:
            continue
        if want == 'regular':
            # flag: 5x5 minors of [h, q, th, tq, Jh + lam Jq] are A_i + lam B_i
            base = [vec(h, 6), vec(q, 6), vec(T(h), 6), vec(T(q), 6)]
            Am = minors5(base + [vec(Jint(h), 6)])
            Bm = [(a1 - a0) % p for a0, a1 in zip(Am, minors5(base + [vec(padd(Jint(h), Jint(q)), 6)]))]
            i = next((i for i in range(6) if Bm[i]), None)
            if i is None:
                continue
            lam = (-Am[i]) * inv(Bm[i]) % p
            if any((Am[j] + lam*Bm[j]) % p for j in range(6)):
                continue
            cands = [padd(h, pscale(q, lam))]
        else:
            # common-quartic: f = (t - z) q_*, any z; flag holds with G = z
            cands = [pmul([(-z) % p, 1], qstar) for z in range(1, p)]
        for f in cands:
            f = (f + [0]*6)[:6]
            if f[1] == 0 or f[5] == 0:
                continue
            cols = Q2cols(f)
            r, _ = rank_and_null(cols, 7)
            if r != 6:
                continue
            if det(cols + [vec(Jint(Jint(q)), 7)]) != 0:
                continue                      # tail J^2 V in Q_2(f) fails
            # stage-eleven normal
            _, null = rank_and_null(cols, 7)
            assert len(null) == 1
            S = null[0]
            # node G with (t-G) q in <f, tf, Jf>
            Gs = [G for G in range(p) if rank_and_null([vec(f, 6), vec(T(f), 6), vec(Jint(f), 6),
                                                        vec(pmul([(-G) % p, 1], q), 6)], 6)[0] == 3]
            found.append((x, f, S, Gs))
            if len(found) >= 4:
                return found
    return found


def main():
    print('prime', p)
    nreg = ncq = 0
    for k in ks:
        for x, f, S, Gs in search(k, 'regular'):
            R1, R2, J4, _ = prefix_res(S)
            assert len(Gs) == 1
            G = Gs[0]
            P, D, E, U, V = prefix_at(S, G)
            Pc = ev(P, 1)
            print('[M] regular end k=%d x=%d G=%d: P_G(c)=%d, D-cE=%d, U-cV=%d, Res(F,B)=%d, J4!=0: %s, '
                  'Res(D,E)!=0: %s' % (k, x, G, Pc, (D - E) % p, (U - V) % p, R1, J4 != 0, R2 != 0))
            assert Pc == 0 and (D - E) % p == 0 and (U - V) % p == 0 and R1 == 0 and J4 != 0
            Sbad = list(S); Sbad[2] = (Sbad[2] + 1) % p
            R1b = prefix_res(Sbad)[0]
            print('    negative control (S_3 + 1): Res(F,B) =', R1b)
            assert R1b != 0
            nreg += 1
        for x, f, S, Gs in search(k, 'quartic'):
            Qv, rel = quartic_det(f, S)
            R1, R2, J4, _ = prefix_res(S)
            print('[M] common-quartic end k=%d x=%d f=%s: S(J^2 f)=%d, Q=det M=%d, J4=%d, Res(F,B)=%d'
                  % (k, x, f[1:], rel, Qv, J4, R1))
            assert rel == 0 and Qv == 0
            Sbad = list(S); Sbad[2] = (Sbad[2] + 1) % p
            print('    negative control (S_3 + 1): Q =', quartic_det(f, Sbad)[0])
            assert quartic_det(f, Sbad)[0] != 0
            ncq += 1
    print('regular controls:', nreg, ' common-quartic controls:', ncq)
    assert nreg and ncq
    print('DONE')


if __name__ == '__main__':
    main()
