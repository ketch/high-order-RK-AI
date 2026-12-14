"""Check B: exact structural verification and exact assembly of the 266-stage tableau.

Input: the stage data written by engine.py (predictor.json, correction.json).  The data are
treated as untrusted: every identity that Lemma A, Lemma B and Theorem E need is checked here
over Q.  The tableau is then assembled over Q, written from the statements of Lemma A and
Theorem E in realization/nonlinear/build/NOTES.md (not from cgpt's tableau.py):

  Lemma A (stage s with node x, degree k, moments f = nu on P_k, combinations g and m of
  earlier signed rows r_j):  gg = sum g_j r_j has functional nu(J.) on P_{k-1};
  mm = sum m_j r_j has functional nu((t-x).) on P_{k-1}, so m' = -mm and
  m = m'(C-x)^{-1}, i.e. m_j = mm_j/(x - c_j);  z = nu(1) + m.1;
  stage row a_s = (gg + m A)/z;  signed row r_s = z delta_s - m  (functional nu, order k).

  Lemma B: B_d = rows for the coefficient of t^d on P_23; Y(t) = y0 + sum_d t^{d+1}/(d+1) B_d k.

  Theorem E (n = e = 24, g = 20 marks, I = 5): see the comments in endpoint().

Usage: python3 verify.py predictor.json correction.json DECIMALS OUTPREFIX
"""
import gzip
import json
import sys
import time
from math import factorial

from flint import fmpq as Q, fmpq_mat as Mat, nmod_mat, fmpz

T0 = time.time()


def log(*a):
    print('[%7.1fs]' % (time.time() - T0), *a, flush=True)


class Stages:
    def __init__(self, recs):
        self.x = [Q(r['x']) for r in recs]
        self.k = [r['k'] for r in recs]
        self.f = [[Q(t) for t in r['f']] for r in recs]
        self.v = [r['v'] for r in recs]
        self.g = [None if r['g'] is None else [(j, Q(w)) for j, w in r['g']] for r in recs]
        self.m = [None if r['m'] is None else [(j, Q(w)) for j, w in r['m']] for r in recs]
        self.n = len(recs)


def Jf(f):
    return [f[i + 1] / (i + 1) for i in range(len(f) - 1)]


def tmul(f, x):
    return [f[i + 1] - x * f[i] for i in range(len(f) - 1)]


# ---------------------------------------------------------------- data identities
def check_data(S, linear):
    """Exact checks of the predecessor identities (hypotheses of Lemma A)."""
    assert S.x[0] == 0 and S.f[0][0] == 1 and all(t == 0 for t in S.f[0][1:])
    for i in range(1, S.n):
        k, f, v, x = S.k[i], S.f[i], S.v[i], S.x[i]
        assert k >= 1 and len(f) == k + 1, i
        assert 0 < v <= k + 1, i
        if not linear:
            assert 2 * v >= k + 1, i
        for combo, target, thr in [(S.g[i], Jf(f), 0), (S.m[i], tmul(f, x), v)]:
            for j, w in combo:
                assert 0 <= j < i and w != 0, (i, j)
                assert S.k[j] >= k - 1, (i, j)        # rows of order >= k-1
                assert S.v[j] >= thr, (i, j)          # valuation threshold for m'
            for h in range(k):
                assert sum((w * S.f[j][h] for j, w in combo), Q(0)) == target[h], (i, h)
        assert v == min([k + 1] + [S.v[j] for j, _ in S.m[i]]), i


# ---------------------------------------------------------------- Lemma A assembly
def combo(c, rows, n):
    out = [Q(0)] * n
    for j, w in c:
        for l, t in enumerate(rows[j]):
            if t != 0:
                out[l] += w * t
    return out


def assemble(S, check_moments=True):
    """Normalized tableau rows A[s] (length s), signed rows r[s] (length s+1), z[s]."""
    A, r, z = [[]], [[Q(1)]], [Q(1)]
    for i in range(1, S.n):
        x = S.x[i]
        gg = combo(S.g[i], r, i)
        mm = combo(S.m[i], r, i)
        m = [Q(0)] * i
        for j in range(i):
            if mm[j] != 0:
                # Lemma A needs c_j != x on the support of m'
                assert S.x[j] != x, ('repeated abscissa in support', i, j)
                m[j] = mm[j] / (x - S.x[j])
        zi = S.f[i][0] + sum(m, Q(0))
        assert zi != 0, ('z = 0', i)
        row = gg[:]
        for j in range(i):
            if m[j] != 0:
                for l, t in enumerate(A[j]):
                    if t != 0:
                        row[l] += m[j] * t
        row = [t / zi for t in row]
        assert sum(row, Q(0)) == x, ('row sum', i)
        A.append(row)
        r.append([-t for t in m] + [zi])
        z.append(zi)
    if check_moments:
        # (R1) of each signed row: r_s C^d 1 = nu_s(t^d), d <= k_s (consistency check)
        for i in range(S.n):
            k = min(S.k[i], 40)
            for d in range(k + 1):
                assert sum((t * S.x[j] ** d for j, t in enumerate(r[i]) if t != 0), Q(0)) == S.f[i][d], (i, d)
    return A, r, z


def height(t):
    return max(t.p.bit_length(), t.q.bit_length()) if hasattr(t, 'p') else 0


def maxdigits(rows):
    best = 0
    for row in rows:
        for t in row:
            if t != 0:
                best = max(best, len(str(abs(t.p))), len(str(t.q)))
    return best


# ---------------------------------------------------------------- Lemma B
def dense_rows(S, r):
    """Rows B_d (coefficient of t^d on P_23) chosen as in the recipe: candidates of degree >= 23,
    sorted by the bit size of their moments, greedy independent modulo 1000000007; then the
    24x24 moment matrix is inverted exactly over Q."""
    n = 24
    avail = [j for j in range(S.n) if S.k[j] >= n - 1]
    def hgt(j):
        return sum(int(t.p).bit_length() + int(t.q).bit_length() for t in S.f[j][:n])
    ids = sorted(avail, key=hgt)
    P = 1000000007
    def res(t):
        return int(t.p) * pow(int(t.q), -1, P) % P
    M = nmod_mat([[res(t) for t in S.f[j][:n]] for j in ids], P).transpose()
    R, rk = M.rref()
    assert rk == n
    sel = [ids[next(c for c in range(R.ncols()) if int(R[i, c]) != 0)] for i in range(n)]
    F = Mat([S.f[j][:n] for j in sel])
    det = F.det()
    assert det != 0
    Finv = F.inv()
    N = S.n
    B = []
    for d in range(n):
        row = [Q(0)] * N
        for a, j in enumerate(sel):
            w = Finv[d, a]
            if w != 0:
                for l, t in enumerate(r[j]):
                    if t != 0:
                        row[l] += w * t
        B.append(row)
    return B, sel, det


def vandermonde_inverse(xs):
    g = len(xs)
    V = Mat([[x ** j for j in range(g)] for x in xs])
    W = V.inv()                      # L_a(t) = sum_j W[j, a] t^j
    return [[W[j, a] for a in range(g)] for j in range(g)]


# ---------------------------------------------------------------- Theorem E
def endpoint(P, Ap, rp, C, Ac, rc, pool, scale, e, chain, zero_nodes, Ntot):
    n = 24                                    # dense order of the predictor
    g = len(pool)
    I = n + 1 - g
    assert I == chain == 5
    d = scale
    N0 = P.n                                  # 124 predictor stages
    # --- Lemma B
    B, sel, det = dense_rows(P, rp)
    log('dense rows: selected', sel, 'det height (digits)', len(str(det.p)) + len(str(det.q)))
    beta = [[Q(0)] * Ntot] + [[t / j for t in B[j - 1]] + [Q(0)] * (Ntot - N0) for j in range(1, n + 1)]

    def Yrow(t):                              # coefficient vector of Y(t) - y0
        out = [Q(0)] * Ntot
        tj = Q(1)
        for j in range(1, n + 1):
            tj *= t
            for l, u in enumerate(beta[j]):
                if u != 0:
                    out[l] += tj * u
        return out

    def Ydrow(t):                             # coefficient vector of Y'(t)
        out = [Q(0)] * Ntot
        for j in range(1, n + 1):
            cj = j * t ** (j - 1)
            for l, u in enumerate(beta[j]):
                if u != 0:
                    out[l] += cj * u
        return out

    # --- pool: marks (existing stages with v >= n+1) and new evaluation stages
    marks = [i for i in range(P.n) if P.v[i] >= n + 1]
    assert pool[0] == 0 and len(set(pool)) == g
    A = [row + [Q(0)] * (Ntot - len(row)) for row in Ap]
    idx = []
    for x in pool:
        hit = [j for j in marks if P.x[j] == x]
        if hit:
            idx.append(hit[0])
        else:
            idx.append(len(A))
            A.append(Yrow(x))
    N1 = len(A)
    assert N1 == 138
    nodes = list(P.x) + [x for x, i in zip(pool, idx) if i >= N0]
    log('pool: marks used', [i for i in idx if i < N0], 'new evaluations', N1 - N0)
    # --- Lagrange adjustment: Y(x_a) = U_a at the marks
    L = vandermonde_inverse(pool)             # L[j][a]
    diff = []
    for a, x in enumerate(pool):
        y = Yrow(x)
        diff.append([u - v for u, v in zip(A[idx[a]], y)])
        if idx[a] >= N0 or idx[a] == 0:
            assert all(t == 0 for t in diff[-1]), a
    for j in range(g):
        for a in range(g):
            if L[j][a] != 0 and any(t != 0 for t in diff[a]):
                for l, t in enumerate(diff[a]):
                    if t != 0:
                        beta[j][l] += L[j][a] * t
    assert all(t == 0 for t in beta[0])
    for a, x in enumerate(pool):              # now Y(x_a) = U_a for every pool node
        assert Yrow(x) == A[idx[a]], a
    # --- F(x_a) = k_{idx a} - Y'(x_a)
    Fv = []
    for a, x in enumerate(pool):
        v = [-t for t in Ydrow(x)]
        v[idx[a]] += 1
        Fv.append(v)

    def Lval(a, t):
        return sum((L[j][a] * t ** j for j in range(g)), Q(0))

    intL = [sum((L[j][a] / (j + 1) for j in range(g)), Q(0)) for a in range(g)]
    # W[dd][a] = int_0^1 (1-t)^dd (int_0^t L_a)
    W = [[sum((L[j][a] * Q(factorial(dd) * factorial(j), factorial(dd + j + 2)) for j in range(g)), Q(0))
          for a in range(g)] for dd in range(e + 1)]
    # --- the linear system (normalized: zt = 1), scaled by d
    n2 = C.n
    assert n2 == 128
    end = 124
    rho = rc[end] + [Q(0)] * (n2 - len(rc[end]))
    ct = C.x
    # Bt_dd: rows of order e for the coefficient of t^dd, chosen as the unique combination of the
    # lexicographically first basis of the rows of degree >= e (as in the recipe), then scaled.
    ids = [j for j in range(n2) if C.k[j] >= e]
    Mrows = [C.f[j][:e + 1] for j in ids]
    Rt, rk = Mat(Mrows).transpose().rref()
    assert rk == e + 1, 'linear system not admissible at e'
    basis = [ids[next(c for c in range(len(ids)) if Rt[i, c] != 0)] for i in range(rk)]
    Mb = Mat([C.f[j][:e + 1] for j in basis])
    Mbinv = Mb.inv()                          # unit row dd = sum_a Mbinv[dd, a] f_basis[a]
    Bt = []
    for dd in range(e + 1):
        row = [Q(0)] * n2
        for a, j in enumerate(basis):
            w = Mbinv[dd, a]
            if w != 0:
                for l, t in enumerate(rc[j]):
                    if t != 0:
                        row[l] += w * t
        Bt.append([t / d ** dd for t in row])
    # --- H3 and the weights z_s on the reflected stages
    X2 = [1 - d * ct[n2 - 1 - s] for s in range(n2)]
    rho2 = [rho[n2 - 1 - s] for s in range(n2)]
    zs, zero_idx = [], []
    for s in range(n2):
        pi = Q(1)
        for y in pool:
            pi *= X2[s] - y
        if pi == 0:
            assert rho2[s] == 0, ('H3', s)
            zs.append(Q(1))
            zero_idx.append(n2 - s)           # one-based correction index
        else:
            assert rho2[s] != 0, ('H3', s)
            zs.append(rho2[s] / pi)
    zero_idx.sort()
    log('H3: correction stages (one-based) with rho = 0, all at pool nodes:', zero_idx)
    assert [i for i in range(1, n2 + 1) if rho[i - 1] == 0] == zero_idx
    # --- second part: s = 0..127, stage index N1 + s, node X2[s]
    # A2[s][s'] = (d At)[n2-1-s'][n2-1-s];  b2 = 1
    G = []
    rows2 = []
    for s in range(n2):
        cs = n2 - 1 - s
        x = X2[s]
        # G_s = z_s (k_s - Y'(x) - F_pi(x))
        Gs = [-t for t in Ydrow(x)]
        for a in range(g):
            la = Lval(a, x)
            if la != 0:
                for l, t in enumerate(Fv[a]):
                    if t != 0:
                        Gs[l] -= la * t
        Gs[N1 + s] += 1
        Gs = [zs[s] * t for t in Gs]
        # w_s = y(J F_pi)_s + sum_{s'<s} A2[s][s'] G_s'
        ws = [Q(0)] * Ntot
        for a in range(g):
            coef = sum((W[dd][a] * Bt[dd][cs] for dd in range(e + 1)), Q(0))
            if coef != 0:
                for l, t in enumerate(Fv[a]):
                    if t != 0:
                        ws[l] += coef * t
        for sp in range(s):
            a2 = d * Ac[n2 - 1 - sp][cs]
            if a2 != 0:
                for l, t in enumerate(G[sp]):
                    if t != 0:
                        ws[l] += a2 * t
        row = Yrow(x)
        for l, t in enumerate(ws):
            if t != 0:
                row[l] += t / zs[s]
        assert all(t == 0 for t in row[N1 + s:]), ('not explicit', s)
        assert sum(row, Q(0)) == x, ('row sum', s)
        G.append(Gs)
        rows2.append(row)
        if s % 16 == 0:
            log('second part stage', s, 'max digits so far', maxdigits([row]))
    b = Yrow(Q(1))
    for a in range(g):
        for l, t in enumerate(Fv[a]):
            if t != 0:
                b[l] += intL[a] * t
    for s in range(n2):
        for l, t in enumerate(G[s]):
            if t != 0:
                b[l] += t
    A.extend(rows2)
    nodes += X2
    return A, b, nodes, zero_idx


def check_chain(C, rc, pool, scale, e, chain):
    """H1/H2 hypotheses: rows 120..125 (one-based) form the chain of the README."""
    from engine import eta_moments  # own code
    end = 124
    eta = eta_moments(pool, scale, e + chain)
    expected = eta
    for i in range(end, end - chain - 1, -1):
        k = C.k[i]
        assert C.f[i] == expected[:k + 1], i
        if i > end - chain:
            assert k == e + 1 and C.m[i] == [(i - 1, Q(1))], i
            # r_i (C - x_i) = r_{i-1} as vectors
            lhs = [t * (C.x[j] - C.x[i]) for j, t in enumerate(rc[i])]
            assert lhs[:i] == rc[i - 1] and lhs[i] == 0, i
            expected = tmul(expected, C.x[i])
    assert C.k[end - chain] == e
    return True


def parse_decimal(s):
    """Exact rational value of a plain decimal string (optional sign, optional e-exponent)."""
    s = s.strip()
    exp = 0
    if 'e' in s or 'E' in s:
        s, ex = s.lower().split('e')
        exp = int(ex)
    sign = -1 if s.startswith('-') else 1
    s = s.lstrip('+-')
    if '.' in s:
        ip, fp = s.split('.')
    else:
        ip, fp = s, ''
    num = int((ip or '0') + fp) * sign
    den = 10 ** len(fp)
    if exp >= 0:
        return Q(num * 10 ** exp, den)
    return Q(num, den * 10 ** (-exp))


def compare_decimals(A, b, path):
    """|exact - decimal| < 1e-410 max(1, |decimal|) for every entry (exact integer test)."""
    worst = 0.0
    count = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            t = line.split()
            if t[0] == 'a':
                i, j, s = int(t[1]) - 1, int(t[2]) - 1, t[3]
                ex = A[i][j]
            else:
                j, s = int(t[1]) - 1, t[2]
                ex = b[j]
            dv = parse_decimal(s)
            diff = abs(ex - dv)
            bound = Q(1, 10 ** 410) * max(Q(1), abs(dv))
            assert diff < bound, (t[:3])
            count += 1
    return count


def main():
    pj = json.load(open(sys.argv[1]))
    cj = json.load(open(sys.argv[2]))
    P = Stages(pj['stages'])
    C = Stages(cj['stages'])
    pool = [Q(x) for x in pj['pool']]
    scale = Q(cj['scale'])
    e, chain = cj['degree'], cj['chain']
    zero_nodes = [Q(x) for x in cj['zero_nodes']]
    log('stages: predictor', P.n, 'correction', C.n)
    check_data(P, linear=False)
    log('predictor predecessor identities: all hold [X]')
    check_data(C, linear=True)
    log('correction predecessor identities: all hold [X]')
    # pool: marks of the predictor are exactly the stages with v >= 25
    marks = [i for i in range(P.n) if P.v[i] >= 25]
    log('predictor marks (zero-based, v >= 25):', marks, 'nodes', [str(P.x[i]) for i in marks])
    assert [P.x[i] for i in marks] == pool[:len(marks)]
    Ap, rp, zp = assemble(P)
    log('predictor assembled over Q; max digits in A', maxdigits(Ap), 'in signed rows', maxdigits(rp))
    Ac, rc, zc = assemble(C)
    log('correction assembled over Q; max digits in A', maxdigits(Ac), 'in signed rows', maxdigits(rc))
    check_chain(C, rc, pool, scale, e, chain)
    log('chain rows 120..125 (one-based): functionals eta*prod(t-x) and r_i(C-x_i) = r_{i-1} hold [X]')
    Ntot = P.n + 14 + C.n
    A, b, nodes, zero_idx = endpoint(P, Ap, rp, C, Ac, rc, pool, scale, e, chain, zero_nodes, Ntot)
    assert len(A) == Ntot == 266 and all(len(row) == Ntot for row in A)
    for i in range(Ntot):
        assert all(t == 0 for t in A[i][i:])
        assert sum(A[i], Q(0)) == nodes[i]
    log('tableau assembled: 266 stages, strictly lower triangular, c = A1 equals the designed nodes [X]')
    log('max digits in A', maxdigits(A), 'in b', maxdigits([b]))
    # bush conditions
    c = nodes
    for kk in range(51):
        val = (kk + 1) * sum((bi * ci ** kk for bi, ci in zip(b, c)), Q(0)) - 1
        if kk < 50:
            assert val == 0, kk
    log('bush conditions (k+1) b.c^k = 1 hold exactly for k = 0..49 [X]')
    log('51 b.c^50 - 1 =', float(val), '(exact rational with', len(str(val.p)), '/', len(str(val.q)), 'digits) nonzero [X]')
    cnt = compare_decimals(A, b, sys.argv[3])
    log('decimal file: all', cnt, 'entries within 1e-410 max(1,|v|) of the exact tableau [X]')
    out = sys.argv[4]
    with gzip.open(out + '.txt.gz', 'wt') as fh:
        fh.write('# 266-stage explicit RK tableau, exact rationals, rebuilt by check B '
                 '(realization/checks/cgpt_order50_b). Lines: a i j p/q (nonzero, one-based), b j p/q.\n')
        for i in range(Ntot):
            for j in range(i):
                if A[i][j] != 0:
                    fh.write(f'a {i + 1} {j + 1} {A[i][j]}\n')
        for j in range(Ntot):
            if b[j] != 0:
                fh.write(f'b {j + 1} {b[j]}\n')
    log('wrote', out + '.txt.gz')


if __name__ == '__main__':
    main()
