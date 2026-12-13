"""Independent finite-field sweep of the A2 one-end systems (order 14, 24 stages, branch 3).

Written from the definitions in cgpt/order14-24/interior/README.md ("The opening equations common to the
branches", "Branch 3") and README Sections 6-7; no code from cgpt/ is used.

For a prime p, every opening state (I-alpha, I-beta, II-alpha, II-beta; beta with the ordinary row N = pA - eP
or, where e = p = 0, with N = uA + vP for every [u:v] in P^1(F_p)), every pair of opening parameters (a, b) in
F_p^2, both flags F4 / F2 and every pencil coordinate lambda in F_p solving the flag equations, the program
imposes
  - the open conditions (k != 0, 1 in II; d != 0 in I; first four columns of the state matrix of rank three),
  - the tail determinant det[Q(f), J^2 q] = 0, rank Q(f) = 6, f_1 f_5 != 0,
and then, for every physical scale c in F_p^* and physical common node w in F_p minus {0, 1}:
  - K in span Q(f_phys)                                (scale equation),
  - the four central columns (x-w)f, x(x-w)f, (x-w)Jf, J^2 f independent and spanning K   (A2 node identity).
Each such one-end solution is then given the partner test:
  - u = opposite sextic (B(x^j, u) = psi_j, psi = normal of Q(f_phys)); division of u by t' - (1-w);
  - g = quotient: g_1 g_5 != 0, the eight central moments B(., g) = 0, coupling B(Jf, g) != 0.
Output: per state/flag, the number of one-end solutions and how many pass each partner stage.
This is finite-field evidence [M] only.
"""
import sys, itertools
from math import factorial

K = [0, 1, -27, 225, -825, 1485, -1287, 429]          # by power, K[0] = 0


def run(p, states=('Ia', 'Ib', 'IIa', 'IIb'), flags=('F4', 'F2'), verbose=False):
    inv = lambda x: pow(x % p, p - 2, p)
    half = inv(2)

    def mul(u, v):
        out = [0] * (len(u) + len(v) - 1)
        for i, x in enumerate(u):
            if x:
                for j, y in enumerate(v):
                    out[i + j] = (out[i + j] + x * y) % p
        return out

    def J(v):   # by power; integral from 0
        return [0] + [x * inv(i + 1) % p for i, x in enumerate(v)]

    def T(v):
        return [0] + list(v)

    def pad(v, n):
        v = list(v)
        assert all(x % p == 0 for x in v[n:]), 'degree overflow'
        return (v + [0] * n)[:n]

    def rank(rows):
        m = [[x % p for x in r] for r in rows]
        r = 0
        ncol = len(m[0]) if m else 0
        for j in range(ncol):
            i = next((i for i in range(r, len(m)) if m[i][j]), None)
            if i is None:
                continue
            m[r], m[i] = m[i], m[r]
            w = inv(m[r][j])
            m[r] = [x * w % p for x in m[r]]
            for i2 in range(len(m)):
                if i2 != r and m[i2][j]:
                    t = m[i2][j]
                    m[i2] = [(x - t * y) % p for x, y in zip(m[i2], m[r])]
            r += 1
        return r

    def det(rows):
        m = [[x % p for x in r] for r in rows]
        n = len(m)
        d = 1
        for j in range(n):
            i = next((i for i in range(j, n) if m[i][j]), None)
            if i is None:
                return 0
            if i != j:
                m[i], m[j] = m[j], m[i]
                d = -d
            d = d * m[j][j] % p
            w = inv(m[j][j])
            for i2 in range(j + 1, n):
                if m[i2][j]:
                    t = m[i2][j] * w % p
                    m[i2] = [(x - t * y) % p for x, y in zip(m[i2], m[j])]
        return d % p

    def cofactors(cols):
        """Signed maximal minors of an n x (n-1) matrix given by its columns (normal vector)."""
        n = len(cols[0])
        return [(-1) ** j * det([[c[i] for c in cols] for i in range(n) if i != j]) % p for j in range(n)]

    def Qcols(f):   # f by power, f[0] = 0; coefficient rows t^1..t^7
        cols = [f, T(f), T(T(f)), J(f), T(J(f)), J(J(f))]
        return [pad(c, 8)[1:] for c in cols]

    def pairing(f, g):   # B(f,g) = int_0^1 f(t) g(1-t) dt, both by power
        s = 0
        for i, x in enumerate(f):
            if x:
                for j, y in enumerate(g):
                    if y:
                        s += x * y * factorial(i) * factorial(j) * inv(factorial(i + j + 1))
        return s % p

    gram = [[factorial(i) * factorial(j) * inv(factorial(i + j + 1)) % p for j in range(1, 7)] for i in range(1, 7)]

    def solve(Mat, rhs):
        n = len(Mat)
        m = [list(r) + [y] for r, y in zip(Mat, rhs)]
        for j in range(n):
            i = next(i for i in range(j, n) if m[i][j] % p)
            m[j], m[i] = m[i], m[j]
            w = inv(m[j][j])
            m[j] = [x * w % p for x in m[j]]
            for i2 in range(n):
                if i2 != j and m[i2][j]:
                    t = m[i2][j]
                    m[i2] = [(x - t * y) % p for x, y in zip(m[i2], m[j])]
        return [m[i][n] for i in range(n)]

    def state_data(st, a, b, uv=None):
        """Return (h, rows, beta_info) for the opening, or None if an open condition fails."""
        II = st.startswith('II')
        alpha = st.endswith('a')
        if II:
            k = a
            if k % p in (0, 1):
                return None
            q4 = mul(mul(mul([0, 1], [-1, 1]), [-half, 1]), [-k, 1])
            s = k * k * k * (6 * k * k - 15 * k + 10)
            F = [0] + [(pow(k, j, p) - s) % p for j in range(1, 6)]
            x = None if alpha else b
        else:
            d = a if alpha else b
            if d % p == 0:
                return None
            q4 = [0, 0, 1, -2, 1]
            F = [0, (1 + d) % p, 2, 3, 4, 5]
            x = None if alpha else a
        if alpha:
            N = [0, b % p] + [(j + 1) * F[j] % p for j in range(1, 5)]
            rows = [F[1:6], [j * F[j] % p for j in range(1, 6)], N[1:6]]
            h = J(q4)
            info = None
        else:
            A = [0, 1]
            P = [0, 0]
            for j in range(1, 6):
                A.append(x * A[-1] % p)
                P.append((x * P[-1] + F[j]) % p)
            ell = pad(J(J(q4)), 7)
            e = sum(ell[j] * A[j] for j in range(1, 7)) % p
            pp = sum(ell[j] * P[j] for j in range(1, 7)) % p
            if uv is None:
                if e == 0 and pp == 0:
                    return 'exceptional'
                u, v = pp, -e
            else:
                if not (e == 0 and pp == 0):
                    return None
                u, v = uv
            N = [0] + [(u * A[j] + v * P[j]) % p for j in range(1, 7)]
            rows = [F[1:6], N[1:6], [N[j + 1] * inv(j + 1) % p for j in range(1, 6)]]
            h = mul([-x, 1], q4)
            info = (x, e, pp)
        h = pad(h, 6)
        for r in rows:
            assert sum(r[j] * h[j + 1] for j in range(5)) % p == 0, ('row does not kill h', st, a, b)
        return h, rows, info

    def flag_pairs(h, q, flag):
        hv, qv = h[1:6], q[1:6]
        if flag == 'F4':
            th = [j * h[j] % p for j in range(1, 6)]
            tq = [j * q[j] % p for j in range(1, 6)]
            out = []
            for ix in itertools.combinations(range(5), 3):
                m1 = det([[hv[i], qv[i], th[i]] for i in ix])
                m2 = det([[hv[i], qv[i], tq[i]] for i in ix])
                out.append((m1, m2))
            return out
        base = [pad(v, 7)[1:7] for v in (h, q, T(h), T(q))]
        jh, jq = pad(J(h), 7)[1:7], pad(J(q), 7)[1:7]
        out = []
        for ix in itertools.combinations(range(6), 5):
            m1 = det([[c[i] for c in base] + [jh[i]] for i in ix])
            m2 = det([[c[i] for c in base] + [jq[i]] for i in ix])
            out.append((m1, m2))
        return out

    def central_ok(fp, w):
        L = lambda v: [(x - w * y) % p for x, y in zip(T(v), list(v) + [0])]
        cols = [L(fp), T(L(fp)), L(J(fp)), J(J(fp))]
        cols = [pad(c, 8)[1:] for c in cols]
        if rank(cols) != 4:
            return False
        return rank(cols + [[x % p for x in K[1:]]]) == 4

    def partner(fp, w):
        cols = Qcols(fp)
        psi = cofactors(cols)
        assert sum(x * y for x, y in zip(psi, K[1:])) % p == 0
        u = [0] + solve(gram, psi[:6])            # by power, degree 6
        z = (1 - w) % p
        rem = sum(u[j] * pow(z, j, p) for j in range(7)) % p
        if rem:
            return 'division residual', None
        # u(t') = (t'-z) g(t'), g(0) = 0
        g = [0] * 6
        g[5] = u[6]
        for j in range(5, 1, -1):
            g[j - 1] = (u[j] + z * g[j]) % p
        assert (-z * g[1]) % p == u[1] % p
        if not (g[1] and g[5]):
            return 'outer coefficient of partner', g
        L = lambda v: [(x - w * y) % p for x, y in zip(T(v), list(v) + [0])]
        tests = [L(fp), L(T(fp)), L(J(fp)), L(T(T(fp))), L(T(J(fp))), J(J(fp)), T(J(J(fp))), J(J(J(fp)))]
        if any(pairing(v, g) for v in tests):
            return 'central moment', g
        if not pairing(J(fp), g):
            return 'zero coupling', g
        return 'passes', g

    results = {}
    passes = []
    for st in states:
        beta = st.endswith('b')
        for flag in flags:
            cnt = dict(shapes=0, pencils=0, scale=0, onesided=0)
            outcome = {}
            for a in range(p):
                for b in range(p):
                    sd = state_data(st, a, b)
                    variants = []
                    if sd == 'exceptional':
                        for uv in [(1, t) for t in range(p)] + [(0, 1)]:
                            s2 = state_data(st, a, b, uv)
                            if s2 not in (None, 'exceptional'):
                                variants.append(('exc', uv, s2))
                    elif sd is not None:
                        variants.append(('ord', None, sd))
                    for kind, uv, (h, rows, info) in variants:
                        sub = [r[:4] for r in rows]
                        if rank(sub) < 3:
                            continue
                        qq = cofactors(sub)   # length-4 normal to the three rows
                        q = [0] + qq + [0]
                        for r in rows:
                            assert sum(r[j] * q[j + 1] for j in range(5)) % p == 0
                        prs = flag_pairs(h, q, flag)
                        lams = None
                        nz = [(m1, m2) for m1, m2 in prs if m2]
                        if nz:
                            m1, m2 = nz[0]
                            lam = -m1 * inv(m2) % p
                            if all((x + lam * y) % p == 0 for x, y in prs):
                                lams = [lam]
                            else:
                                lams = []
                        else:
                            if any(m1 for m1, _ in prs):
                                lams = []
                            else:
                                lams = list(range(p))
                                cnt['pencils'] += 1
                        J2q = pad(J(J(q)), 8)[1:]
                        for lam in lams:
                            f = [(x + lam * y) % p for x, y in zip(h, q)]
                            if not (f[1] and f[5]):
                                continue
                            Qf = Qcols(f)
                            if rank(Qf) < 6:
                                continue
                            if det([[c[i] for c in Qf] + [J2q[i]] for i in range(7)]):
                                continue
                            cnt['shapes'] += 1
                            for c in range(1, p):
                                fp = [0] + [f[j] * pow(c, 5 - j, p) % p for j in range(1, 6)]
                                if rank(Qcols(fp) + [[x % p for x in K[1:]]]) != 6:
                                    continue
                                cnt['scale'] += 1
                                for w in range(2, p):
                                    if not central_ok(fp, w):
                                        continue
                                    cnt['onesided'] += 1
                                    why, g = partner(fp, w)
                                    outcome[why] = outcome.get(why, 0) + 1
                                    if why == 'passes':
                                        passes.append((st, flag, kind, uv, a, b, lam, c, w, fp[1:], g[1:]))
                                    if verbose:
                                        print('[M] one-end solution', st, flag, kind, uv, 'a b lambda c w', a, b, lam, c, w,
                                              'f_phys', fp[1:], why, flush=True)
            results[(st, flag)] = (cnt, outcome)
            print('[M] p=%d %s %s one-end counts %s partner outcomes %s' % (p, st, flag, cnt, outcome), flush=True)
    for x in passes:
        print('[M] p=%d passes the partner test:' % p, x, flush=True)
    return results, passes


def control(p=17):
    """Positive control for the partner code: ChatGPT's planted A2 pair at F_17 (interior/checks.log line 118)."""
    # reuse the internal functions by running a tiny version
    f = [0, 1, 11, 10, 11, 1]
    w = 3
    g_expected = [12, 7, 2, 15, 5]
    inv = lambda x: pow(x % p, p - 2, p)
    # minimal re-implementation through run()'s closures is awkward; reconstruct here
    J = lambda v: [0] + [x * inv(i + 1) % p for i, x in enumerate(v)]
    T = lambda v: [0] + list(v)

    def det(rows):
        m = [[x % p for x in r] for r in rows]; n = len(m); d = 1
        for j in range(n):
            i = next((i for i in range(j, n) if m[i][j]), None)
            if i is None: return 0
            if i != j: m[i], m[j] = m[j], m[i]; d = -d
            d = d * m[j][j] % p; w_ = inv(m[j][j])
            for i2 in range(j + 1, n):
                if m[i2][j]:
                    t = m[i2][j] * w_ % p; m[i2] = [(x - t * y) % p for x, y in zip(m[i2], m[j])]
        return d % p
    pad = lambda v, n: (list(v) + [0] * n)[:n]
    cols = [pad(c, 8)[1:] for c in (f, T(f), T(T(f)), J(f), T(J(f)), J(J(f)))]
    psi = [(-1) ** j * det([[c[i] for c in cols] for i in range(7) if i != j]) % p for j in range(7)]
    print('[M] control: scale equation psi.K =', sum(x * y for x, y in zip(psi, K[1:])) % p)
    gram = [[factorial(i) * factorial(j) * inv(factorial(i + j + 1)) % p for j in range(1, 7)] for i in range(1, 7)]
    # solve gram u = psi
    n = 6; m = [list(r) + [y] for r, y in zip(gram, psi[:6])]
    for j in range(n):
        i = next(i for i in range(j, n) if m[i][j] % p); m[j], m[i] = m[i], m[j]
        w_ = inv(m[j][j]); m[j] = [x * w_ % p for x in m[j]]
        for i2 in range(n):
            if i2 != j and m[i2][j]:
                t = m[i2][j]; m[i2] = [(x - t * y) % p for x, y in zip(m[i2], m[j])]
    u = [0] + [m[i][n] for i in range(n)]
    z = (1 - w) % p
    rem = sum(u[j] * pow(z, j, p) for j in range(7)) % p
    g = [0] * 6; g[5] = u[6]
    for j in range(5, 1, -1): g[j - 1] = (u[j] + z * g[j]) % p
    s = g_expected[0] * inv(g[1]) % p
    print('[M] control: division remainder', rem, 'recovered g', g[1:], 'scaled to', [x * s % p for x in g[1:]],
          'expected', g_expected)
    return rem == 0 and [x * s % p for x in g[1:]] == g_expected


if __name__ == '__main__':
    if sys.argv[1] == 'control':
        ok = control()
        print('[M] control', 'passed' if ok else 'FAILED')
        sys.exit(0 if ok else 1)
    p = int(sys.argv[1])
    states = sys.argv[2].split(',') if len(sys.argv) > 2 and sys.argv[2] != 'all' else ('Ia', 'Ib', 'IIa', 'IIb')
    run(p, states, verbose='-v' in sys.argv)
