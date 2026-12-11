"""COPY of ../game_search_b/join_b.py (checker B of game_search), unchanged except that the joined system
(A, b, c, z) is written to the JSON file named by the environment variable JOIN_OUT (game_search2 checker B).

Checker B: build the joined system of Theorem 2 (realization/quadratic/construct/NOTES.md, Section 4)
modulo P from two stored one-end systems, written from the statement of the theorem, and test the
caterpillar order of the result directly.

Usage: python join_b.py first.json second.json [h2]
 first  = (A1, C1, z1) admissible at e, with A1 z1 = C1 z1
 second = (At, Ct, zt) admissible at e' (A zt = C zt not needed)

Construction (all modulo P).
 * phi: K^n1 -> P_e with phi(w z1) = w(J,t)1 for |w| <= e (requires dim E_e = n1, checked).
 * Second part: A2 = R (h2 At)^T R, C2 = I - R (h2 Ct) R, b2 = (R zt)^T (R = reversal).  We do not rely on the
   reflection argument: we check directly that the rows b2 u(A2,C2), |u| <= e', with row polynomials u^ (start 1,
   A -> J* g = int_t^1 g, C -> t g) satisfy: every linear relation among the rows holds for the polynomials.
   Then for q in P_(e+1) a column y(q) with b2 u(A2,C2) y(q) = <u^, q> exists; we solve for it.
 * L' = [[L1, 0], [Y_L, L2]], Y_L x = y(L^ phi(x) - phi(L1 x)), L in {A, C}; z' = (z1, 0); b' = (<phi(.)>, b2).
 * C' is made diagonal by s -> s + W x with W_ij (c1_j - c2_i) = -(Y_C)_ij.
 * Test: b w(A,C) z = int_0^1 w(J,t)1 for all |w| <= p-1, p = e+e'+2, via the closure of the pairs
   (w(A,C) z, w(J,t)1); and the same test at |w| <= p must fail somewhere.
"""
import json, sys, random
import flint

P = 2147483579


def inv(a):
    return pow(a % P, P - 2, P)


def M(rows, ncols):
    return flint.nmod_mat(rows, P) if rows else flint.nmod_mat(0, ncols, P)


def tolist(m):
    return [[int(m[i, j]) for j in range(m.ncols())] for i in range(m.nrows())]


def rref_rows(rows, ncols):
    m = M(rows, ncols)
    m, r = m.rref()
    return tolist(m)[:r]


def matvec(A, x):
    return [sum(a * b for a, b in zip(row, x)) % P for row in A]


def load(path):
    d = json.load(open(path))
    assert d['P'] == P
    A = [[int(v) % P for v in row] for row in d['A']]
    c = [int(v) % P for v in d['nodes']]
    z = [int(v) % P for v in d['eta']]
    return d['k'], A, c, z


def Jpoly(p, deg):           # integral from 0, coefficient lists of length deg+1
    out = [0] * (deg + 1)
    for i, a in enumerate(p):
        if a:
            assert i + 1 <= deg
            out[i + 1] = (out[i + 1] + a * inv(i + 1)) % P
    return out


def tpoly(p, deg):
    out = [0] * (deg + 1)
    for i, a in enumerate(p):
        if a:
            assert i + 1 <= deg
            out[i + 1] = (out[i + 1] + a) % P
    return out


def Jstar(p, deg):           # int_t^1 g = G(1) - G(t), G = int_0^t g
    G = Jpoly(p, deg)
    s = sum(G) % P
    out = [(-g) % P for g in G]
    out[0] = (out[0] + s) % P
    return out


def integ(p):
    return sum(a * inv(i + 1) for i, a in enumerate(p)) % P


def closure_pairs(apply_ops, start, nvec, deg, levels):
    """pairs (vector, poly) ; returns rref basis rows after `levels` steps, checking consistency at every level."""
    ncols = nvec + deg + 1
    B = rref_rows([start], ncols)
    for j in range(1, levels + 1):
        new = list(B)
        for row in B:
            for op in apply_ops:
                new.append(op(row))
        B = rref_rows(new, ncols)
        rv = M([r[:nvec] for r in B], nvec).rank()
        if rv != len(B):
            return B, False, j
    return B, True, levels


def main():
    f1, f2 = sys.argv[1], sys.argv[2]
    h2 = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    e, A1, c1, z1 = load(f1)
    if len(sys.argv) > 4:
        # scale the first system so that its stage j (argv[4]) gets the node 1; this lets a second-part stage
        # with node 1 (reflection of a node-0 stage) share the node with a first-part stage
        jj = int(sys.argv[4])
        h1 = inv(c1[jj])
        A1 = [[(h1 * v) % P for v in row] for row in A1]
        c1 = [(h1 * v) % P for v in c1]
        print('first system scaled by h1 = 1/c1[%d]; z1[%d] != 0:' % (jj, jj), z1[jj] != 0)
    e2, At, ct, zt = load(f2)
    n1, n2 = len(c1), len(ct)
    p = e + e2 + 2
    print('first', f1, 'e =', e, 'n1 =', n1, '| second', f2, "e' =", e2, 'n2 =', n2, '| order', p, 'stages', n1 + n2, flush=True)
    assert all(A1[i][j] == 0 for i in range(n1) for j in range(i, n1))
    assert matvec(A1, z1) == [(c1[i] * z1[i]) % P for i in range(n1)], 'A1 z1 != C1 z1'
    # ---- phi from the first system
    deg = e
    opsA = lambda r: matvec(A1, r[:n1]) + Jpoly(r[n1:], deg)
    opsC = lambda r: [(c1[i] * r[i]) % P for i in range(n1)] + tpoly(r[n1:], deg)
    B, ok, _ = closure_pairs([opsA, opsC], z1 + [1] + [0] * deg, n1, deg, e)
    assert ok, 'first system not admissible'
    assert len(B) == n1, 'dim E_e != n1'
    # rref with full-rank vector part: B = [I | Phi]: phi(e_j) = row j's polynomial part
    for i in range(n1):
        assert B[i][:n1] == [1 if j == i else 0 for j in range(n1)]
    phi = [B[j][n1:] for j in range(n1)]          # phi(e_j), degree <= e
    # ---- second system, reflected
    R = lambda v: v[::-1]
    A2 = [[(h2 * At[n2 - 1 - j][n2 - 1 - i]) % P for j in range(n2)] for i in range(n2)]   # R At^T R
    c2 = [(1 - h2 * ct[n2 - 1 - i]) % P for i in range(n2)]
    b2 = R(zt)
    assert all(A2[i][j] == 0 for i in range(n2) for j in range(i, n2))
    common = set(c1) & set(c2)
    print('common nodes of the two parts:', len(common))
    deg2 = e2
    rA = lambda r: [sum(r[i] * A2[i][j] for i in range(n2)) % P for j in range(n2)] + Jstar(r[n2:], deg2)
    rC = lambda r: [(r[j] * c2[j]) % P for j in range(n2)] + tpoly(r[n2:], deg2)
    RB, ok2, lev = closure_pairs([rA, rC], b2 + [1] + [0] * deg2, n2, deg2, e2)
    print('second system, reflected rows consistent up to level', e2, ':', ok2, 'dim =', len(RB), flush=True)
    assert ok2
    Mrows = [r[:n2] for r in RB]
    gpolys = [r[n2:] for r in RB]

    def ycol(q):
        # solve r_i . y = <g_i, q> for the basis rows
        rhs = []
        for g in gpolys:
            prod = [0] * (len(g) + len(q))
            for a, ga in enumerate(g):
                if ga:
                    for b, qb in enumerate(q):
                        if qb:
                            prod[a + b] = (prod[a + b] + ga * qb) % P
            rhs.append(integ(prod))
        aug = rref_rows([Mrows[i] + [rhs[i]] for i in range(len(Mrows))], n2 + 1)
        y = [0] * n2
        for row in aug:
            piv = next(j for j in range(n2 + 1) if row[j])
            assert piv < n2, 'inconsistent'
            y[piv] = row[n2]
        return y

    def Y(op_hat, L1):
        cols = []
        for j in range(n1):
            ej = [0] * n1; ej[j] = 1
            lhs = op_hat(phi[j] + [0])                      # degree <= e+1
            Lx = matvec(L1, ej)
            rhs = [0] * (e + 2)
            for i in range(n1):
                if Lx[i]:
                    for a, v in enumerate(phi[i]):
                        rhs[a] = (rhs[a] + Lx[i] * v) % P
            q = [(lhs[a] - rhs[a]) % P for a in range(e + 2)]
            cols.append(ycol(q))
        return [[cols[j][i] for j in range(n1)] for i in range(n2)]   # n2 x n1

    C1m = [[c1[i] if i == j else 0 for j in range(n1)] for i in range(n1)]
    YA = Y(lambda f: Jpoly(f[:-1], e + 1), A1)
    YC = Y(lambda f: tpoly(f[:-1], e + 1), C1m)
    # diagonalize: W_ij (c1_j - c2_i) = -YC_ij
    for i in range(n2):
        for j in range(n1):
            if c1[j] == c2[i]:
                assert YC[i][j] == 0, 'common node with nonzero coupling: no diagonalization'
    W = [[(-YC[i][j] * inv(c1[j] - c2[i])) % P if c1[j] != c2[i] else 0 for j in range(n1)] for i in range(n2)]
    # A21 = W A1 + YA - A2 W
    WA1 = [[sum(W[i][l] * A1[l][j] for l in range(n1)) % P for j in range(n1)] for i in range(n2)]
    A2W = [[sum(A2[i][l] * W[l][j] for l in range(n2)) % P for j in range(n1)] for i in range(n2)]
    A21 = [[(WA1[i][j] + YA[i][j] - A2W[i][j]) % P for j in range(n1)] for i in range(n2)]
    n = n1 + n2
    A = [A1[i] + [0] * n2 for i in range(n1)] + [A21[i] + A2[i] for i in range(n2)]
    c = c1 + c2
    z = z1 + matvec(W, z1)
    b1 = [integ(phi[j]) for j in range(n1)]
    b2W = [sum(b2[i] * W[i][j] for i in range(n2)) % P for j in range(n1)]
    b = [(b1[j] - b2W[j]) % P for j in range(n1)] + b2
    assert all(A[i][j] == 0 for i in range(n) for j in range(i, n))
    print('A z = C z:', matvec(A, z) == [(c[i] * z[i]) % P for i in range(n)])
    print('zero entries of z:', [i for i in range(n) if z[i] == 0], ' distinct nodes:', len(set(c)), 'of', n)
    # ---- repair zero entries of z (ordinary tableau needs all z_s != 0).
    # Similarity T = I + E_sq with q < s and c_q = c_s keeps A strictly lower triangular and C diagonal and adds
    # z_q to z_s.  If no such q with z_q != 0 exists, an unused stage q with node c_s is inserted after stage 0
    # (row A_q0 = c_s z_q / z_0, b_q = 0, column q of A zero), which changes no condition; then the similarity.
    zeros0 = [i for i in range(n) if z[i] == 0]
    assert z[0] != 0 and c[0] == 0
    added = 0
    s_idx = 0
    while True:
        zs = [i for i in range(len(z)) if z[i] == 0]
        if not zs:
            break
        s_ = zs[0]
        q = next((i for i in range(s_) if c[i] == c[s_] and z[i] != 0), None)
        if q is None:
            m = len(z)
            # insert new stage at position 1
            newA = [[0] * (m + 1) for _ in range(m + 1)]
            perm = [0] + list(range(2, m + 1))       # old index i -> new index perm[i]
            for i in range(m):
                for j in range(m):
                    newA[perm[i]][perm[j]] = A[i][j]
            newA[1][0] = (c[s_] * inv(z[0])) % P      # z_new = 1
            A = newA
            c = [c[0], c[s_]] + c[1:]
            z = [z[0], 1] + z[1:]
            b = [b[0], 0] + b[1:]
            added += 1
            continue
        m = len(z)
        for j in range(m):
            A[s_][j] = (A[s_][j] + A[q][j]) % P      # T A
        for i in range(m):
            A[i][q] = (A[i][q] - A[i][s_]) % P       # (T A) T^-1
        z[s_] = (z[s_] + z[q]) % P
        b[q] = (b[q] - b[s_]) % P
    n = len(z)
    assert all(A[i][j] == 0 for i in range(n) for j in range(i, n))
    print('repair: zero z before:', len(zeros0), ' extra stages inserted:', added, ' now n =', n,
          ' A z = C z:', matvec(A, z) == [(c[i] * z[i]) % P for i in range(n)], ' zeros left:', sum(1 for v in z if v == 0), flush=True)
    # ---- order test via closure of pairs (w z, w^), degree up to p (flint matrices, row convention)
    D = p
    ncols = n + D + 1
    OA = [[0] * ncols for _ in range(ncols)]
    OC = [[0] * ncols for _ in range(ncols)]
    for i in range(n):
        for j in range(n):
            OA[j][i] = A[i][j]          # row v -> v A^T
        OC[i][i] = c[i]
    for i in range(D):
        OA[n + i][n + i + 1] = inv(i + 1)
        OC[n + i][n + i + 1] = 1
    OA = M(OA, ncols); OC = M(OC, ncols)
    fvec = M([[b[i]] for i in range(n)] + [[(-inv(i + 1)) % P] for i in range(D + 1)], 1)
    Bz = M([z + [1] + [0] * D], ncols)
    first_fail = None
    for j in range(0, p + 1):
        if j > 0:
            st = tolist(Bz) + tolist(Bz * OA) + tolist(Bz * OC)
            Bz = M(rref_rows(st, ncols), ncols)
        res = Bz * fvec
        bad = any(int(res[i, 0]) for i in range(res.nrows()))
        if bad and first_fail is None:
            first_fail = j
        if j >= p - 3 or j % 10 == 0:
            print('  |w| <=', j, 'dim', Bz.nrows(), 'conditions hold' if not bad else 'FAIL', flush=True)
    print('RESULT order', p, 'stages', n, 'holds up to |w| <= p-1:', first_fail is None or first_fail > p - 1,
          '| first failing length:', first_fail)
    import os
    if os.environ.get('JOIN_OUT'):      # added by checker B of game_search2: dump the joined tableau
        json.dump(dict(p=p, n=n, A=A, b=b, c=c, z=z, P=P, first=f1, second=f2), open(os.environ['JOIN_OUT'], 'w'))


if __name__ == '__main__':
    main()
