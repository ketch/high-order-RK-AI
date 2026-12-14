"""Check B: the same assembly as verify.py (Lemma A, Lemma B, Theorem E), carried out
  - modulo a prime p ('mod P'): every value is the reduction of the rational value, because every
    division is by a residue that is checked to be a unit (fail otherwise).  So a nonzero residue
    proves that the rational number is nonzero (z != 0, rho_s != 0, 51 b.c^50 - 1 != 0) [P from X];
    zero residues and identities mod p are [M].
  - in ball arithmetic ('arb BITS'): rigorous enclosures [I] of the exact rational tableau, used to
    compare with the decimal file.
Exact zeros (Lemma A at repeated abscissae, rho_s = 0 in H3) are decided by STRUCTURAL support:
every vector carries the set of indices where it can be nonzero (union over all contributions), so
an index outside the support is an exact zero over Q.

The predecessor identities themselves are checked over Q by verify.py (check_data); this script
re-runs that check (it is cheap) before assembling.

Usage: python3 verify_gen.py predictor.json correction.json mod PRIME OUT [CONV]
       python3 verify_gen.py predictor.json correction.json arb BITS DECIMALS [CONV]

CONV (default 'gen') fixes the free weight z_s at the reflected stages with rho_s = 0, where
Theorem E sets z_s = 1.  Theorem E is applied to a linear system (At, Ct, zt) with At zt = Ct zt.
'gen':  the system in the generalized form of Lemma A (zt_s = the z of correction stage s; this is
        the form cgpt's join uses); in the normalized coordinates of this program z_s = zt_s.
'norm': the normalized system (zt = 1), z_s = 1.
Both are instances of Theorem E (any nonzero z_s works where rho_s = 0, see NOTES.md); they give
different tableaux.
"""
import json
import sys
import time
from math import factorial

from flint import fmpq as Q, fmpq_mat as Mat, nmod_mat, nmod, arb, ctx

from verify import Stages, check_data, Jf, tmul, vandermonde_inverse, parse_decimal
from engine import eta_moments

T0 = time.time()


def log(*a):
    print('[%7.1fs]' % (time.time() - T0), *a, flush=True)


class ModP:
    def __init__(self, p):
        self.p = p
        self.zero, self.one = nmod(0, p), nmod(1, p)
        self.name = f'mod {p}'

    def __call__(self, q):
        q = Q(q)
        d = int(q.q) % self.p
        if d == 0:
            raise ZeroDivisionError('denominator divisible by p')
        return nmod(int(q.p), self.p) / nmod(d, self.p)

    def nz(self, v):          # certainly nonzero (as the reduction of the rational value)
        return v != 0

    def maybe(self, v):       # can be nonzero (used to skip work)
        return v != 0

    def inv(self, v):
        if v == 0:
            raise ZeroDivisionError('division by a residue 0')
        return self.one / v

    def same(self, a, b):     # a == b in the ring (mod p)
        return a == b


class Ball:
    def __init__(self, bits):
        ctx.prec = bits
        self.zero, self.one = arb(0), arb(1)
        self.name = f'arb {bits}'

    def __call__(self, q):
        q = Q(q)
        return arb(int(q.p)) / arb(int(q.q))

    def nz(self, v):
        return not v.contains(0)

    def maybe(self, v):
        return not v.is_zero()

    def inv(self, v):
        assert not v.contains(0), 'ball contains 0'
        return self.one / v

    def same(self, a, b):
        return (a - b).contains(0)


class Vec:
    """Dense vector of ring values plus a structural support (set of indices)."""
    __slots__ = ('v', 'supp')

    def __init__(self, v, supp):
        self.v, self.supp = v, supp


def vzero(R, n):
    return Vec([R.zero] * n, set())


def axpy(R, y, a, x):
    """y += a * x (a a ring value), in place; x may be shorter than y."""
    for l in x.supp:
        y.v[l] += a * x.v[l]
    y.supp |= x.supp


def assemble(R, S):
    n = S.n
    A = [vzero(R, 0)]
    r = [Vec([R.one], {0})]
    xs = S.x
    for i in range(1, n):
        x = xs[i]
        gg, mm = vzero(R, i), vzero(R, i)
        for j, w in S.g[i]:
            axpy(R, gg, R(w), r[j])
        for j, w in S.m[i]:
            axpy(R, mm, R(w), r[j])
        m = vzero(R, i)
        for j in sorted(mm.supp):
            # Lemma A: c_j != x on the support of m'.  Structural support decides exactly.
            assert xs[j] != x, ('repeated abscissa in structural support', i, j)
            m.v[j] = mm.v[j] * R(1 / (x - xs[j]))
        m.supp = set(mm.supp)
        z = R(S.f[i][0])
        for j in m.supp:
            z += m.v[j]
        assert R.nz(z), ('z not certified nonzero', i)
        zi = R.inv(z)
        row = Vec(gg.v[:], set(gg.supp))
        for j in sorted(m.supp):
            axpy(R, row, m.v[j], A[j])
        row.v = [t * zi for t in row.v]
        s = R.zero
        for t in row.v:
            s += t
        assert R.same(s, R(x)), ('row sum', i)
        A.append(row)
        rv = Vec([-t for t in m.v] + [z], set(m.supp) | {i})
        r.append(rv)
    return A, r


def pad(R, vec, n):
    return Vec(vec.v + [R.zero] * (n - len(vec.v)), set(vec.supp))


def run(R, P, C, pool, scale, e, chain, conv='gen'):
    n = 24
    g = len(pool)
    N0, n2 = P.n, C.n
    Ntot = N0 + 14 + n2
    d = scale
    Ap, rp = assemble(R, P)
    log('predictor assembled', R.name)
    Ac, rc = assemble(R, C)
    log('correction assembled', R.name)
    # chain (exact data identities are checked over Q in verify.py check_chain; here the vector form)
    end = 124
    for i in range(end, end - chain, -1):
        assert C.k[i] == e + 1 and C.m[i] == [(i - 1, Q(1))]
        for j in range(i):
            lhs = rc[i].v[j] * R(C.x[j] - C.x[i])
            assert R.same(lhs, rc[i - 1].v[j]), ('chain', i, j)
    # ---- Lemma B, same choice of 24 rows as in verify.dense_rows (exact inverse over Q)
    avail = [j for j in range(P.n) if P.k[j] >= n - 1]
    ids = sorted(avail, key=lambda j: sum(int(t.p).bit_length() + int(t.q).bit_length() for t in P.f[j][:n]))
    pr = 1000000007
    M = nmod_mat([[int(t.p) * pow(int(t.q), -1, pr) % pr for t in P.f[j][:n]] for j in ids], pr).transpose()
    Rr, rk = M.rref()
    assert rk == n
    sel = [ids[next(c for c in range(Rr.ncols()) if int(Rr[i, c]) != 0)] for i in range(n)]
    Finv = Mat([P.f[j][:n] for j in sel]).inv()
    beta = [vzero(R, Ntot)]
    for dd in range(n):
        row = vzero(R, Ntot)
        for a, j in enumerate(sel):
            if Finv[dd, a] != 0:
                axpy(R, row, R(Finv[dd, a] / (dd + 1)), rp[j])
        beta.append(row)

    def Yrow(t):
        out = vzero(R, Ntot)
        for j in range(1, n + 1):
            axpy(R, out, R(t ** j), beta[j])
        return out

    def Ydrow(t):
        out = vzero(R, Ntot)
        for j in range(1, n + 1):
            axpy(R, out, R(j * t ** (j - 1)), beta[j])
        return out

    marks = [i for i in range(P.n) if P.v[i] >= n + 1]
    A = [pad(R, row, Ntot) for row in Ap]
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
    L = vandermonde_inverse(pool)
    diffs = []
    for a, x in enumerate(pool):
        y = Yrow(x)
        dv = Vec([u - w for u, w in zip(A[idx[a]].v, y.v)], A[idx[a]].supp | y.supp)
        diffs.append(dv)
    for j in range(g):
        for a in range(g):
            if L[j][a] != 0 and idx[a] < N0 and idx[a] != 0:
                axpy(R, beta[j], R(L[j][a]), diffs[a])
    for a, x in enumerate(pool):
        y = Yrow(x)
        assert all(R.same(u, w) for u, w in zip(y.v, A[idx[a]].v)), a
    Fv = []
    for a, x in enumerate(pool):
        v = Ydrow(x)
        v.v = [-t for t in v.v]
        v.v[idx[a]] += R.one
        v.supp.add(idx[a])
        Fv.append(v)
    intL = [sum((L[j][a] / (j + 1) for j in range(g)), Q(0)) for a in range(g)]
    W = [[sum((L[j][a] * Q(factorial(dd) * factorial(j), factorial(dd + j + 2)) for j in range(g)), Q(0))
          for a in range(g)] for dd in range(e + 1)]
    # Bt rows (exact weights over Q, as in verify.py)
    ids2 = [j for j in range(n2) if C.k[j] >= e]
    Rt, rk = Mat([C.f[j][:e + 1] for j in ids2]).transpose().rref()
    assert rk == e + 1
    basis = [ids2[next(c for c in range(len(ids2)) if Rt[i, c] != 0)] for i in range(rk)]
    Mbinv = Mat([C.f[j][:e + 1] for j in basis]).inv()
    Bt = []
    for dd in range(e + 1):
        row = vzero(R, n2)
        for a, j in enumerate(basis):
            if Mbinv[dd, a] != 0:
                axpy(R, row, R(Mbinv[dd, a] / d ** dd), rc[j])
        Bt.append(row)
    rho = pad(R, rc[end], n2)
    X2 = [1 - d * C.x[n2 - 1 - s] for s in range(n2)]
    zs, zero_idx = [], []
    for s in range(n2):
        cs = n2 - 1 - s
        pi = Q(1)
        for y in pool:
            pi *= X2[s] - y
        if pi == 0:
            assert cs not in rho.supp, ('H3: rho not structurally zero at a pool node', cs)
            zs.append(rc[cs].v[cs] if conv == 'gen' else R.one)
            zero_idx.append(cs + 1)
        else:
            assert R.nz(rho.v[cs]), ('H3: rho not certified nonzero', cs)
            zs.append(rho.v[cs] * R(1 / pi))
    zero_idx.sort()
    struct_zero = sorted(j + 1 for j in range(n2) if j not in rho.supp)
    log('H3: rho structurally zero exactly at (one-based)', struct_zero, '; pool nodes at', zero_idx)
    assert struct_zero == zero_idx
    G, rows2 = [], []
    for s in range(n2):
        cs = n2 - 1 - s
        x = X2[s]
        Gs = Ydrow(x)
        Gs.v = [-t for t in Gs.v]
        for a in range(g):
            la = sum((L[j][a] * x ** j for j in range(g)), Q(0))
            if la != 0:
                axpy(R, Gs, R(-la), Fv[a])
        Gs.v[N1 + s] += R.one
        Gs.supp.add(N1 + s)
        Gs.v = [zs[s] * t for t in Gs.v]
        ws = vzero(R, Ntot)
        for a in range(g):
            coef = R.zero
            for dd in range(e + 1):
                coef += R(W[dd][a]) * Bt[dd].v[cs]
            axpy(R, ws, coef, Fv[a])
        for sp in range(s):
            if cs in Ac[n2 - 1 - sp].supp:
                axpy(R, ws, R(d) * Ac[n2 - 1 - sp].v[cs], G[sp])
        row = Yrow(x)
        axpy(R, row, R.inv(zs[s]), ws)
        assert all(not R.maybe(t) for t in row.v[N1 + s:]), ('not explicit', s)
        tot = R.zero
        for t in row.v:
            tot += t
        assert R.same(tot, R(x)), ('row sum', s)
        G.append(Gs)
        rows2.append(row)
    b = Yrow(Q(1))
    for a in range(g):
        axpy(R, b, R(intL[a]), Fv[a])
    for s in range(n2):
        axpy(R, b, R.one, G[s])
    A.extend(rows2)
    nodes += X2
    return [row.v for row in A], b.v, nodes


def main():
    pj = json.load(open(sys.argv[1]))
    cj = json.load(open(sys.argv[2]))
    P, C = Stages(pj['stages']), Stages(cj['stages'])
    pool = [Q(x) for x in pj['pool']]
    scale = Q(cj['scale'])
    e, chain = cj['degree'], cj['chain']
    check_data(P, linear=False)
    check_data(C, linear=True)
    log('predecessor identities hold over Q [X]')
    mode = sys.argv[3]
    R = ModP(int(sys.argv[4])) if mode == 'mod' else Ball(int(sys.argv[4]))
    conv = sys.argv[6] if len(sys.argv) > 6 else 'gen'
    assert conv in ('gen', 'norm')
    log('zero-weight convention:', conv)
    A, b, nodes = run(R, P, C, pool, scale, e, chain, conv)
    N = len(A)
    c = [R(x) for x in nodes]
    for i in range(N):
        assert all(not R.maybe(t) for t in A[i][i:])
    log('assembled', N, 'stages,', R.name, '; c = A1 equals the designed nodes')
    for k in range(51):
        val = R.zero
        for bi, ci in zip(b, c):
            val += bi * ci ** k
        val = val * (k + 1) - R.one
        if k < 50:
            assert R.same(val, R.zero), k
    log('bush conditions k = 0..49 hold', R.name)
    log('51 b.c^50 - 1 =', val if mode == 'mod' else val.str(20), '; certified nonzero:', R.nz(val))
    if mode == 'mod':
        with open(sys.argv[5], 'w') as fh:
            fh.write(f'# 266-stage tableau modulo {R.p} (reduction of the exact rational tableau), check B\n')
            for i in range(N):
                for j in range(i):
                    if A[i][j] != 0:
                        fh.write(f'a {i + 1} {j + 1} {int(A[i][j])}\n')
            for j in range(N):
                if b[j] != 0:
                    fh.write(f'b {j + 1} {int(b[j])}\n')
        log('wrote', sys.argv[5])
    else:
        worst = 0
        cnt = 0
        tol = arb('1e-410')
        maxa = arb(0)
        maxb = arb(0)
        bad = []
        with open(sys.argv[5]) as fh:
            for line in fh:
                if line.startswith('#') or not line.strip():
                    continue
                t = line.split()
                if t[0] == 'a':
                    ex = A[int(t[1]) - 1][int(t[2]) - 1]
                    s = t[3]
                    if abs(ex).upper() > maxa.upper():
                        maxa = abs(ex)
                else:
                    ex = b[int(t[1]) - 1]
                    s = t[2]
                    if abs(ex).upper() > maxb.upper():
                        maxb = abs(ex)
                q = parse_decimal(s)
                dv = arb(int(q.p)) / arb(int(q.q))
                diff = abs(ex - dv)
                bound = tol * max(arb(1), abs(dv))
                if not (diff < bound):
                    bad.append((t[:3], ex.str(8), dv.str(8)))
                cnt += 1
        if bad:
            rows = sorted(set(int(k[1]) if k[0] == 'a' else 267 for k, _, _ in bad))
            log(f'DECIMAL MISMATCH: {len(bad)} of {cnt} entries; rows (267 = b): {rows[:40]} ...')
            for k, a1, a2 in bad[:12]:
                log('  ', ' '.join(k), 'exact', a1, 'decimal', a2)
            sys.exit(1)
        log(f'decimal file: all {cnt} entries certified within 1e-410 max(1,|v|) of the exact tableau [I]')
        log('largest |a|:', maxa.str(8), ' largest |b|:', maxb.str(8))


if __name__ == '__main__':
    main()
