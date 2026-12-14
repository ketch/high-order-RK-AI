"""Check B for cgpt/order60: exact data checks, then assembly of the 348-stage tableau from
Lemma A, Lemma B and Theorem E (realization/nonlinear/build/NOTES.md), modulo a prime or in ball
arithmetic, with structural supports deciding exact zeros (as in ../cgpt_order50_b/code/verify_gen.py).

Structure (zero-based stage indices):
  lower predictor 0..48   : Lemma A (nonlinear), dense order 14 by Lemma B (rows of degree >= 13);
  upper system   0..48    : bridge rows: origin, marks (lower stages with v >= 15: delta rows, functional
                            evaluation on P_14), slots 1..14 (the lower dense rows B_d, k-rows of order 13,
                            functional = coefficient of t^{j-1}); other indices unused;
                 49..165  : Lemma A (nonlinear) on the physical stages; dense order 29 by Lemma B;
  evaluations   166..180  : Y(x) at the 15 pool nodes that are not marks;
  correction    181..347  : Theorem E (n = e = 29, g = 23, I = 7) with the 167-stage linear system.

Usage: python3 verify60.py data60.json mod PRIME OUT [gen|norm]
       python3 verify60.py data60.json arb BITS DECIMALS [gen|norm]
"""
import json
import sys
import time
from math import factorial

from flint import fmpq as Q, fmpq_mat as Mat, arb

from verify import Jf, tmul, vandermonde_inverse, parse_decimal
from verify_gen import ModP, Ball, Vec, vzero, axpy, pad
from engine import eta_moments
from ringla import prep as ring_prep, rinv

T0 = time.time()


def log(*a):
    print('[%7.1fs]' % (time.time() - T0), *a, flush=True)


class St:
    def __init__(self, recs):
        self.x = [Q(r['x']) for r in recs]
        self.k = [r['k'] for r in recs]
        self.f = [None if r['f'] is None else [Q(t) for t in r['f']] for r in recs]
        self.v = [r['v'] for r in recs]
        self.g = [None if r['g'] is None else [(j, Q(w)) for j, w in r['g']] for r in recs]
        self.m = [None if r['m'] is None else [(j, Q(w)) for j, w in r['m']] for r in recs]
        self.kind = [r['kind'] for r in recs]
        self.spec = [r.get('spec') for r in recs]
        self.n = len(recs)


def check_exact(S, linear, begin):
    """Exact predecessor identities over Q for the stages whose data are all exact (layers, extensions,
    seeds); returns the list of stages checked."""
    assert S.x[0] == 0 and S.f[0][0] == 1 and all(t == 0 for t in S.f[0][1:]) and S.v[0] == 33
    done = []
    for i in range(begin, S.n):
        if S.f[i] is None or S.g[i] is None or S.m[i] is None:
            continue
        k, f, v, x = S.k[i], S.f[i], S.v[i], S.x[i]
        assert k >= 1 and len(f) == k + 1 and 0 < v <= k + 1, i
        if not linear:
            assert 2 * v >= k + 1, i
        for combo, target, thr in [(S.g[i], Jf(f), 0), (S.m[i], tmul(f, x), v)]:
            for j, w in combo:
                assert 0 <= j < i and w != 0 and S.k[j] >= k - 1 and S.v[j] >= thr, (i, j)
                assert S.f[j] is not None, (i, j)
            for h in range(k):
                assert sum((w * S.f[j][h] for j, w in combo), Q(0)) == target[h], (i, h)
        assert v == min([k + 1] + [S.v[j] for j, _ in S.m[i]]), i
        done.append(i)
    return done


def realize(R, S, K, vmin, block, chain_info):
    """Ring data (f, g, m) for every stage; preparations replayed from their specs (ringla.prep),
    evaluation and chain g-combinations by the triangular substitution of the recipe."""
    F = [None if S.f[i] is None else [R(t) for t in S.f[i]] for i in range(S.n)]
    Gc = [None if S.g[i] is None else [(j, R(w)) for j, w in S.g[i]] for i in range(S.n)]
    Mc = [None if S.m[i] is None else [(j, R(w)) for j, w in S.m[i]] for i in range(S.n)]
    first = next(i for i in range(S.n) if S.spec[i] is not None)
    order = [j for j in range(first) if S.k[j] >= K - 1 and S.v[j] >= vmin]
    assert all(S.v[j] >= vmin for j in range(first) if S.k[j] >= K - 1)
    rows = {j: F[j][:min(K, S.k[j]) + 1] for j in order}
    deg = {j: S.k[j] for j in order}
    weights = {}
    for i in range(first, S.n):
        sp = S.spec[i]
        assert sp is not None, i
        if sp['kind'] == 'prep':
            T = [[R(Q(t)) for t in row] for row in sp['T']]
            res = ring_prep(R, rows, order, deg, K, S.x[i], T,
                            {'ids': sp['ids'], 'cols': sp['cols'], 'cpicks': sp['cpicks']})
            F[i], Gc[i], Mc[i] = res['f'], res['g'], res['m']
            weights[i] = res['a']
            assert S.v[i] == min([K + 1] + [S.v[j] for j in sp['ids']])
        elif sp['kind'] == 'eval':
            j = sp['j']
            preps, evals = block['preps'], block['evals']
            w = weights[preps[j]]
            g = {preps[j]: R.one}
            for h in range(j):
                for a, v in block['introws'][h].items():
                    g[a] = g.get(a, R.zero) - w[1 + h] * v
                g[evals[h]] = g.get(evals[h], R.zero) - w[1 + j + h]
            block.setdefault('introws', {})[j] = g
            Gc[i] = list(g.items())
        elif sp['kind'] == 'chain':
            j = sp['j']
            src = chain_info['sources'][j - 1]
            w = weights[src]
            rep = chain_info['rep']
            g = {src: R.one}
            for h in range(j):
                for a, v in rep[h].items():
                    g[a] = g.get(a, R.zero) - w[1 + h] * v
            for h, a in enumerate(chain_info['chain'][:j - 1]):
                g[a] = g.get(a, R.zero) - w[1 + j + h]
            rep.append(g)
            Gc[i] = list(g.items())
        order.append(i)
        rows[i] = F[i]
        deg[i] = S.k[i]
    return F, Gc, Mc


def check_ring(R, S, F, Gc, Mc, linear, begin):
    """Predecessor identities in the ring for stages begin..n-1 (rows, degrees, valuation thresholds)."""
    for i in range(begin, S.n):
        k, x, v = S.k[i], S.x[i], S.v[i]
        assert len(F[i]) == k + 1 and 0 < v <= k + 1, i
        if not linear:
            assert 2 * v >= k + 1, i
        Jt = [F[i][h + 1] * R(Q(1, h + 1)) for h in range(k)]
        Mt = [F[i][h + 1] - R(x) * F[i][h] for h in range(k)]
        for combo, target, thr in [(Gc[i], Jt, 0), (Mc[i], Mt, v)]:
            for j, w in combo:
                assert 0 <= j < i and S.k[j] >= k - 1 and S.v[j] >= thr, (i, j)
            for h in range(k):
                s_ = R.zero
                for j, w in combo:
                    s_ += w * F[j][h]
                assert R.same(s_, target[h]), (i, h)
        assert v <= min([k + 1] + [S.v[j] for j, _ in Mc[i]]), i


def lemmaA(R, S, F, Gc, Mc, A, r, start):
    """Append stages start..n-1 by Lemma A to the physical rows A (normalized) and signed rows r.
    Structural supports: a combination's support is the union of the supports of its rows
    (whatever the weights), so an index outside it is an exact zero over Q."""
    xs = S.x
    for i in range(start, S.n):
        x = xs[i]
        gg, mm = vzero(R, i), vzero(R, i)
        for j, w in Gc[i]:
            assert r[j] is not None, ('unused row in g', i, j)
            axpy(R, gg, w, r[j])
        for j, w in Mc[i]:
            assert r[j] is not None, ('unused row in m', i, j)
            axpy(R, mm, w, r[j])
        m = vzero(R, i)
        for j in sorted(mm.supp):
            assert xs[j] != x, ('repeated abscissa in structural support', i, j)
            if not S.linear_ok:
                assert S.v[j] >= S.v[i], ('support valuation', i, j)
            m.v[j] = mm.v[j] * R(1 / (x - xs[j]))
        m.supp = set(mm.supp)
        z = F[i][0]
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
        r.append(Vec([-t for t in m.v] + [z], set(m.supp) | {i}))
    return A, r


def dense(R, F, r, ids, deg, N):
    """Rows B_d (coefficient of t^d on P_deg) from the signed rows ids; inverse in the ring
    (nonsingular over Q because it is nonsingular modulo the selection prime)."""
    assert len(ids) == deg + 1
    W = rinv(R, [F[j][:deg + 1] for j in ids])
    B = []
    for d in range(deg + 1):
        row = vzero(R, N)
        for a, j in enumerate(ids):
            axpy(R, row, W[d][a], r[j])
        B.append(row)
    return B


def run(R, D, conv):
    lo, up, co = St(D['lower']), St(D['upper']), St(D['correction'])
    for S in (lo, up):
        S.linear_ok = False
    co.linear_ok = True
    pool = [Q(x) for x in D['pool']]
    d = Q(D['scale'])
    n, e, I = D['n'], D['e'], D['I']
    g = len(pool)
    assert (n, e, I, g) == (29, 29, 7, 23) and n + 1 - g == I
    # ---------------- exact data checks, then ring replay of the preparations
    ex = [check_exact(lo, False, 1), check_exact(up, False, 49), check_exact(co, True, 1)]
    log('exact predecessor identities over Q [X] for', [len(t) for t in ex],
        'stages (lower, upper, correction); the others are preparations, evaluations, chain stages')
    bl, bu = dict(D['lower_block']), dict(D['upper_block'])
    Fl, Gl, Ml = realize(R, lo, 13, 7, bl, None)
    Fu, Gu, Mu = realize(R, up, 28, 15, bu, None)
    cinfo = {'sources': D['chain_sources'], 'rep': [{D['bottom']: R.one}], 'chain': D['chain']}
    Fc, Gcc, Mcc = realize(R, co, 29, 0, None, cinfo)
    check_ring(R, lo, Fl, Gl, Ml, False, 1)
    check_ring(R, up, Fu, Gu, Mu, False, 49)
    check_ring(R, co, Fc, Gcc, Mcc, True, 1)
    log('all predecessor identities, degree and valuation conditions hold in', R.name)
    # bridge rows
    lmarks = D['lower_marks']
    assert lmarks[0] == 0 and all(lo.v[j] >= 15 and lo.k[j] >= 14 for j in lmarks)
    assert up.n == 166 and lo.n == 49
    for j in range(1, 49):
        assert up.x[j] == lo.x[j]
        if j in lmarks:
            assert up.kind[j] == 'mark' and up.k[j] == 14 and up.v[j] == 15 and up.f[j] == [lo.x[j] ** i for i in range(15)]
            assert lo.kind[j] == 'eval' and lo.f[j] == up.f[j] and lo.v[j] == 15
        elif j <= 14:
            assert up.kind[j] == 'slot' and up.k[j] == 13 and up.v[j] == 0 and up.f[j] == [Q(int(i == j - 1)) for i in range(14)]
        else:
            assert up.kind[j] == 'unused' and up.k[j] == 0
    log('bridge rows: lower marks', lmarks, 'with v >= 15 as evaluation rows; slots 1..14 as dense coefficient rows')
    # ---------------- lower predictor
    A, r = lemmaA(R, lo, Fl, Gl, Ml, [vzero(R, 0)], [Vec([R.one], {0})], 1)
    Hlow = dense(R, Fl, r, D['lower_dense_ids'], 13, 49)
    assert all(lo.k[j] >= 13 for j in D['lower_dense_ids'])
    log('lower predictor assembled; dense order 14 rows from', D['lower_dense_ids'])
    # ---------------- upper predictor on the physical stages
    rup = [Vec([R.one], {0})]
    for j in range(1, 49):
        if up.kind[j] == 'mark':
            rup.append(Vec([R.zero] * j + [R.one], {j}))
        elif up.kind[j] == 'slot':
            rup.append(Hlow[j - 1])
        else:
            rup.append(None)
    A, rup = lemmaA(R, up, Fu, Gu, Mu, A, rup, 49)
    log('upper predictor assembled (166 stages)')
    N0 = 166
    Ntot = N0 + 15 + co.n
    assert Ntot == 348
    ids = D['upper_dense_ids']
    assert all(up.k[j] >= 28 and up.v[j] >= 15 for j in ids)
    Btop = dense(R, Fu, rup, ids, 28, Ntot)
    beta = [vzero(R, Ntot)] + [Vec([t * R(Q(1, j)) for t in Btop[j - 1].v], set(Btop[j - 1].supp)) for j in range(1, n + 1)]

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

    umarks = D['upper_marks']
    assert umarks[0] == 0 and all(up.v[j] >= n + 1 for j in umarks)
    A = [pad(R, row, Ntot) for row in A]
    idx = []
    for x in pool:
        hit = [j for j in umarks if up.x[j] == x]
        if hit:
            idx.append(hit[0])
        else:
            idx.append(len(A))
            A.append(Yrow(x))
    N1 = len(A)
    assert N1 == 181 and len(set(pool)) == g and pool[0] == 0
    nodes = list(up.x) + [x for x, i in zip(pool, idx) if i >= N0]
    log('marks reused (v >= 30):', [i for i in idx if i < N0], '; new evaluations:', N1 - N0)
    L = vandermonde_inverse(pool)
    for a, x in enumerate(pool):
        if idx[a] < N0 and idx[a] != 0:
            y = Yrow(x)
            diff = Vec([u - w for u, w in zip(A[idx[a]].v, y.v)], A[idx[a]].supp | y.supp)
            for j in range(g):
                if L[j][a] != 0:
                    axpy(R, beta[j], R(L[j][a]), diff)
    for a, x in enumerate(pool):
        assert all(R.same(u, w) for u, w in zip(Yrow(x).v, A[idx[a]].v)), a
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
    # ---------------- correction (linear Lemma A, normalized)
    Ac, rc = lemmaA(R, co, Fc, Gcc, Mcc, [vzero(R, 0)], [Vec([R.one], {0})], 1)
    n2 = co.n
    assert n2 == 167
    # chain and terminal functional (exact)
    bottom, chain = D['bottom'], D['chain']
    xs = [Q(t) for t in D['chain_nodes']]
    assert chain == list(range(bottom + 1, bottom + 1 + I)) and chain[-1] == n2 - 1
    ps = [eta_moments(pool, d, e + I)]
    for x in reversed(xs):
        ps.insert(0, tmul(ps[0], x))
    fs = [ps[0][:e + 1]] + [Jf(f[:e + 2]) for f in ps[1:]]
    spb = co.spec[bottom]
    assert co.k[bottom] == e and spb['kind'] == 'prep' and len(spb['T']) == 1 and not spb['cpicks']
    assert [Q(t) for t in spb['T'][0]] == ps[0][:e + 1]          # so f_bottom = psi_0 exactly
    for j, src in enumerate(D['chain_sources'], 1):
        T = [[Q(t) for t in row] for row in co.spec[src]['T']]
        assert T == [fs[j]] + fs[:j] + [f[:e + 1] for f in ps[1:j]], j   # trials of the recipe
        assert co.x[src] == Q(D['prep_nodes'][j])
    for j, i in enumerate(chain, 1):
        assert co.k[i] == e + 1 and co.x[i] == xs[j - 1] and co.f[i] == ps[j][:e + 2]
        assert co.m[i] == [(i - 1, Q(1))]
    log('chain: bottom', bottom + 1, 'and stages', chain[0] + 1, '..', chain[-1] + 1, '(one-based) realize psi_0..psi_7, psi_7 = eta [X]')
    bt = D['bt_ids']
    assert all(co.k[j] >= e for j in bt)
    Bt0 = dense(R, Fc, rc, bt, e, n2)
    Bt = [Vec([t * R(1 / d ** dd) for t in Bt0[dd].v], set(Bt0[dd].supp)) for dd in range(e + 1)]
    rho = rc[n2 - 1]
    X2 = [1 - d * co.x[n2 - 1 - s] for s in range(n2)]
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
    log('H3: rho structurally zero exactly at (one-based)', struct_zero, 'nodes',
        [str(co.x[j - 1]) for j in struct_zero], '; pi(1 - d c) = 0 at', zero_idx)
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
    D = json.load(open(sys.argv[1]))
    mode = sys.argv[2]
    R = ModP(int(sys.argv[3])) if mode == 'mod' else Ball(int(sys.argv[3]))
    conv = sys.argv[5] if len(sys.argv) > 5 else 'gen'
    assert conv in ('gen', 'norm')
    log('mode', R.name, 'zero-weight convention', conv)
    A, b, nodes = run(R, D, conv)
    N = len(A)
    c = [R(x) for x in nodes]
    for i in range(N):
        assert all(not R.maybe(t) for t in A[i][i:])
    log('assembled', N, 'stages; strictly lower triangular; c = A1 equals the designed nodes')
    for k in range(61):
        val = R.zero
        for bi, ci in zip(b, c):
            val += bi * ci ** k
        val = val * (k + 1) - R.one
        if k < 60:
            assert R.same(val, R.zero), k
    log('bush conditions k = 0..59 hold', R.name)
    log('61 b.c^60 - 1 =', val if mode == 'mod' else val.str(25), '; certified nonzero:', R.nz(val))
    if mode == 'mod':
        with open(sys.argv[4], 'w') as fh:
            fh.write(f'# 348-stage tableau modulo {R.p} (reduction of the exact rational tableau), check B\n')
            for i in range(N):
                for j in range(i):
                    if A[i][j] != 0:
                        fh.write(f'a {i + 1} {j + 1} {int(A[i][j])}\n')
            for j in range(N):
                if b[j] != 0:
                    fh.write(f'b {j + 1} {int(b[j])}\n')
        log('wrote', sys.argv[4])
        return
    tol = arb('1e-650')
    bad, cnt = [], 0
    maxa, maxb = arb(0), arb(0)
    with open(sys.argv[4]) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            t = line.split()
            if t[0] == 'a':
                ex, s = A[int(t[1]) - 1][int(t[2]) - 1], t[3]
                if abs(ex).upper() > maxa.upper():
                    maxa = abs(ex)
            else:
                ex, s = b[int(t[1]) - 1], t[2]
                if abs(ex).upper() > maxb.upper():
                    maxb = abs(ex)
            q = parse_decimal(s)
            dv = arb(int(q.p)) / arb(int(q.q))
            if not (abs(ex - dv) < tol * max(arb(1), abs(dv))):
                bad.append((t[:3], ex.str(8), dv.str(8)))
            cnt += 1
    assert cnt == N * (N - 1) // 2 + N, cnt
    if bad:
        rows = sorted(set(int(k[1]) if k[0] == 'a' else N + 1 for k, _, _ in bad))
        log(f'DECIMAL MISMATCH: {len(bad)} of {cnt} entries; rows ({N + 1} = b): {rows[:40]}')
        for k, a1, a2 in bad[:10]:
            log('  ', ' '.join(k), 'exact', a1, 'decimal', a2)
        sys.exit(1)
    log(f'decimal file: all {cnt} entries certified within 1e-650 max(1,|v|) of the exact tableau [I]')
    log('largest |a|:', maxa.str(8), ' largest |b|:', maxb.str(8))


if __name__ == '__main__':
    main()
