"""defects.py FILE P [KMAX]   (mpmath, DPS=120 by default)

Real-field tests of `NOTES.md` (Lemma R and its corollaries) on a stored tableau (lines `a i j value`, `b i value`;
c = A1, left end, eta = 1).  P is the order to test against (16 for the 25-stage DIRK tableaux, 17 for the 28-stage ones).

Printed:
 1. nodes and signs of b ordered by node; sign changes V; near-equal nodes; small weights.
 2. word spaces: dims of E_k, F_k (columns w1, |w| <= k, polynomial 0); pivots; supports of F_k.
    forest spaces (stage vectors of forests with <= k vertices): dims of E^f_k, H_k; whether the polynomial map is
    well defined (a vector 0 with nonzero polynomial is reported).
 3. for 2k+1 <= P, m = P-1-2k:
    (a) max over j <= m of |x^T diag(b c^j) y|, x, y in an orthonormal basis of F_k (0 for a method of order P);
    (b) inertia of diag(b Q(c)) on E_k for Q in {1, t, 1-t, t(1-t)} (if deg Q <= m): a method of order P gives
        k+1 positive eigenvalues and no negative one;
    (c) r_k = rank of F_k restricted to its live support (b_i != 0), and the sign bound g_m (minimal number of sign errors of b on
        that support against step functions with <= m jumps, by node; NOTES Corollary 3): r_k <= g_m is necessary;
    (d) for d_k-dimensional F_k with a single vector, the sign changes of b x^2 by node (>= m+1 necessary).
"""
import sys, os
from mpmath import mp, mpf
mp.dps = int(os.environ.get('DPS', '120'))
TOL = mpf(10) ** (-int(os.environ.get('DIG', '50')))


def load(fn):
    a = {}; b = {}
    for l in open(fn):
        t = l.split()
        if not t or t[0][0] == '#': continue
        if t[0] == 'a': a[int(t[1]) - 1, int(t[2]) - 1] = mpf(t[3])
        elif t[0] == 'b': b[int(t[1]) - 1] = mpf(t[2])
    n = max(b) + 1
    return [[a.get((i, j), mpf(0)) for j in range(n)] for i in range(n)], [b.get(i, mpf(0)) for i in range(n)], n


class Ortho:
    """orthonormal basis by modified Gram-Schmidt (twice); records the smallest accepted / largest rejected norm"""
    def __init__(s, dim, tol=None, absmin=None):
        s.B = []; s.dim = dim; s.acc = mpf(1); s.rej = mpf(0); s.tol = TOL if tol is None else tol
        s.absmin = mpf(10) ** -40 if absmin is None else absmin      # inputs below this size are treated as 0
    def add(s, v):
        if not v: return False
        m = max(abs(x) for x in v)
        if m <= s.absmin: return False
        v = [x / m for x in v]
        for _ in range(2):
            for w in s.B:
                d = mp.fdot(v, w); v = [x - d * y for x, y in zip(v, w)]
        nr = mp.sqrt(mp.fdot(v, v))
        if nr <= s.tol:
            s.rej = max(s.rej, nr); return False
        s.acc = min(s.acc, nr); s.B.append([x / nr for x in v]); return True


def graded_pairs(gen, n, kmax):
    """gen(nn, P_prev_list) -> candidate pairs (v, a) of degree nn. Returns list over degree of orthonormal pair bases
    (length n+1 vectors, last entry = polynomial coefficient of t^nn)."""
    out = []
    for nn in range(kmax + 1):
        O = Ortho(n + 1)
        for v in gen(nn, out): O.add(v)
        out.append(O)
    return out


def split(O, n):
    """from an orthonormal pair basis: (v-parts spanning E-part, kernel vectors K (a = 0), ill-defined flag)"""
    B = O.B
    if not B: return [], [], False
    j = max(range(len(B)), key=lambda i: abs(B[i][n]))
    piv = B[j]; K = []
    for i, w in enumerate(B):
        if i == j: continue
        if abs(piv[n]) > TOL:
            f = w[n] / piv[n]; K.append([x - f * y for x, y in zip(w[:n], piv[:n])])
        else:
            K.append(w[:n])
    if abs(piv[n]) <= TOL: K.append(piv[:n])
    V = [w[:n] for w in B]
    ov = Ortho(n)
    for v in V: ov.add(v)
    ill = len(ov.B) < len(B)
    return V, K, ill


def rank_on(X, idx):
    """rank of the vectors X (orthonormal basis, entries O(1)) restricted to the positions idx, by singular values;
    singular values below 1e-40 count as 0 (an earlier version normalized each restricted vector by its own size,
    which turned rounding noise into rank; see NOTES, Section 2)"""
    if not X or not idx: return 0, mpf(0), mpf(0)
    sv = mp.svd_r(mp.matrix([[x[i] for i in idx] for x in X]), compute_uv=False)
    sv = sorted([abs(v) for v in sv], reverse=True); big = [v for v in sv if v > mpf(10) ** -40]
    small = [v for v in sv if v <= mpf(10) ** -40]
    return len(big), (big[-1] if big else mpf(0)), (small[0] if small else mpf(0))


def span(vecs, n):
    O = Ortho(n, absmin=mpf(10) ** -40 * max([max(abs(x) for x in v) for v in vecs if v] + [mpf(0)]))
    for v in vecs: O.add(v)
    return O.B


def word_pairs(A, c, n, kmax):
    mulA = lambda v: [mp.fdot([A[i][j] for j in range(i + 1)], v[:i + 1]) for i in range(n)]
    def gen(nn, prev):
        if nn == 0: return [[mpf(1)] * n + [mpf(1)]]
        res = []
        for w in prev[nn - 1].B:
            v, a = w[:n], w[n]
            res.append(mulA(v) + [a / nn]); res.append([c[i] * v[i] for i in range(n)] + [a])
        return res
    return graded_pairs(gen, n, kmax)


def forest_pairs(A, n, kmax):
    mulA = lambda v: [mp.fdot([A[i][j] for j in range(i + 1)], v[:i + 1]) for i in range(n)]
    U = {}
    def gen(nn, prev):
        if nn == 0: return [[mpf(1)] * n + [mpf(1)]]
        U[nn] = [mulA(w[:n]) + [w[n] / nn] for w in prev[nn - 1].B]      # subtree vectors with nn vertices
        res = []
        for l in range(1, nn + 1):
            for u in U[l]:
                for g in prev[nn - l].B:
                    res.append([u[i] * g[i] for i in range(n)] + [u[n] * g[n]])
        return res
    return graded_pairs(gen, n, kmax)


def gbound(signs, nodes, m):
    """min over step functions tau (<= m jumps, by node; equal nodes share tau) of #{i: sign_i != tau_i}"""
    idx = sorted(range(len(signs)), key=lambda i: nodes[i])
    cl = []
    for i in idx:
        if cl and abs(nodes[i] - cl[-1][0]) <= TOL: cl[-1][1 if signs[i] > 0 else 2] += 1
        else: cl.append([nodes[i], 1 if signs[i] > 0 else 0, 0 if signs[i] > 0 else 1])
    INF = 10 ** 9
    # dp[j][s]: min cost with j jumps used, current tau sign s (0:+,1:-)
    dp = [[INF, INF] for _ in range(m + 1)]
    dp[0][0] = cl[0][2]; dp[0][1] = cl[0][1]
    for _, P, N in cl[1:]:
        nd = [[INF, INF] for _ in range(m + 1)]
        for j in range(m + 1):
            for s in range(2):
                if dp[j][s] >= INF: continue
                for s2 in range(2):
                    j2 = j + (s2 != s)
                    if j2 > m: continue
                    cost = N if s2 == 0 else P
                    nd[j2][s2] = min(nd[j2][s2], dp[j][s] + cost)
        dp = nd
    return min(min(r) for r in dp), len(cl)


def changes(vals, nodes):
    """sign changes of the measure sum vals_i delta_{nodes_i} (equal nodes merged, zeros dropped)"""
    idx = sorted(range(len(vals)), key=lambda i: nodes[i]); g = []
    for i in idx:
        if g and abs(nodes[i] - g[-1][0]) <= TOL: g[-1][1] += vals[i]
        else: g.append([nodes[i], vals[i]])
    sc = [1 if v > 0 else -1 for _, v in g if abs(v) > TOL]
    return sum(1 for x, y in zip(sc, sc[1:]) if x != y), len(sc)


def main():
    fn = sys.argv[1]; P = int(sys.argv[2]); kmax = int(sys.argv[3]) if len(sys.argv) > 3 else (P - 1) // 2 + 1
    A, b, n = load(fn); c = [mp.fsum(r) for r in A]
    print('#', os.path.basename(fn), 'stages', n, 'test order', P, 'dps', mp.dps, 'tol', mp.nstr(TOL, 3)); sys.stdout.flush()
    bmax = max(abs(x) for x in b)
    order = sorted(range(n), key=lambda i: c[i])
    sg = ''.join('+' if b[i] > 0 else ('-' if b[i] < 0 else '0') for i in order)
    print('1. nodes in increasing order (stage:node:sign b):')
    print('   ' + ' '.join('%d:%s:%s' % (i + 1, mp.nstr(c[i], 4), sg[k]) for k, i in enumerate(order)))
    print('   signs of b by node:', sg, ' sign changes V =', changes(b, c)[0], ' #b>0 =', sg.count('+'), ' #b<0 =', sg.count('-'))
    gaps = sorted((abs(c[order[k + 1]] - c[order[k]]), order[k] + 1, order[k + 1] + 1) for k in range(n - 1))
    print('   smallest node gaps:', ', '.join('%s (%d,%d)' % (mp.nstr(g, 3), i, j) for g, i, j in gaps[:5]))
    print('   |b_i| < 1e-3 * max|b|:', [(i + 1, mp.nstr(b[i], 3)) for i in range(n) if abs(b[i]) < bmax * mpf('1e-3')])
    print('   range of c: [%s, %s]; max|b| %s' % (mp.nstr(min(c), 4), mp.nstr(max(c), 4), mp.nstr(bmax, 4))); sys.stdout.flush()

    W = word_pairs(A, c, n, kmax)
    Fo = forest_pairs(A, n, min(kmax, int(os.environ.get('FKMAX', str(kmax)))))
    print('2. word pairs: smallest accepted / largest rejected norm %s / %s' % (
        mp.nstr(min(O.acc for O in W), 3), mp.nstr(max(O.rej for O in W), 3)))
    print('   forest pairs: smallest accepted / largest rejected norm %s / %s' % (
        mp.nstr(min(O.acc for O in Fo), 3), mp.nstr(max(O.rej for O in Fo), 3)))
    Ev, Fv, Efv, Hv = [], [], [], []
    EB, FB, HB, EfB = {}, {}, {}, {}
    for k in range(kmax + 1):
        V, K, ill = split(W[k], n); Ev += V; Fv += K
        EB[k] = span(Ev, n); FB[k] = span(Fv, n)
        line = '   k=%d: dim E_k %d, d_k %d%s' % (k, len(EB[k]), len(FB[k]), ' ILL-DEFINED(words)' if ill else '')
        if k < len(Fo):
            V2, K2, ill2 = split(Fo[k], n); Efv += V2; Hv += K2
            EfB[k] = span(Efv, n); HB[k] = span(Hv, n)
            line += '; forests: dim E^f_k %d, dim H_k %d%s' % (len(EfB[k]), len(HB[k]), ' ILL-DEFINED(forests)' if ill2 else '')
        sup = [i + 1 for i in range(n) if max([abs(x[i]) for x in FB[k]] + [mpf(0)]) > mpf(10) ** -30]
        line += '; supp F_k: %s' % (('%d stages, first %d' % (len(sup), sup[0])) if sup else '-')
        print(line); sys.stdout.flush()

    print('3. real tests (Lemma R and Corollaries 1-3 of NOTES), order P =', P)
    for k in range(1, kmax + 1):
        m = P - 1 - 2 * k
        if m < 0: break
        X = FB[k]; d = len(X)
        # (a)
        ga = mpf(0)
        for j in range(m + 1):
            for x in X:
                for y in X:
                    ga = max(ga, abs(mp.fsum(b[i] * c[i] ** j * x[i] * y[i] for i in range(n))))
        # (b)
        E = EB[k]; inert = []
        for name, Q, dq in (('1', lambda t: 1, 0), ('t', lambda t: t, 1), ('1-t', lambda t: 1 - t, 1), ('t(1-t)', lambda t: t * (1 - t), 2)):
            if dq > m: continue
            beta = [b[i] * Q(c[i]) for i in range(n)]
            M = mp.matrix(len(E), len(E))
            for p_ in range(len(E)):
                for q_ in range(p_, len(E)):
                    M[p_, q_] = M[q_, p_] = mp.fsum(beta[i] * E[p_][i] * E[q_][i] for i in range(n))
            ev = mp.eigsy(M, eigvals_only=True)
            sc = max(abs(e) for e in ev)
            npos = sum(1 for e in ev if e > sc * mpf(10) ** -30); nneg = sum(1 for e in ev if e < -sc * mpf(10) ** -30)
            mneg = min(ev)
            inert.append('%s:(+%d,-%d,min %s)' % (name, npos, nneg, mp.nstr(mneg / sc, 2)))
        # (c)
        sup = [i for i in range(n) if max([abs(x[i]) for x in X] + [mpf(0)]) > mpf(10) ** -30 and abs(b[i]) > TOL * bmax]
        r, sacc, srej = rank_on(X, sup)
        rgap = '(rank gap %s/%s)' % (mp.nstr(sacc, 2), mp.nstr(srej, 2))
        if sup:
            g, ncl = gbound([1 if b[i] > 0 else -1 for i in sup], [c[i] for i in sup], m)
            Vs = changes([b[i] for i in sup], [c[i] for i in sup])[0]
        else:
            g, ncl, Vs = 0, 0, 0
        print('   k=%d m=%d d_k=%d: (a) max|x diag(b c^j) y| = %s; (b) inertia on E_k %s; (c) r_k=%d, |live supp|=%d, V(b on live supp)=%d, g_m=%d %s %s' % (
            k, m, d, mp.nstr(ga, 3), ' '.join(inert), r, len(sup), Vs, g, 'OK' if r <= g else 'VIOLATED', rgap))
        if d == 1:
            x = X[0]; Vx, nx = changes([b[i] * x[i] ** 2 for i in range(n)], c)
            print('       (d) single defect: sign changes of b x^2 by node = %d (need >= %d), nonzero nodes %d' % (Vx, m + 1, nx))
        # (e) sign counts of Corollary 4: Q >= 0 on [0,1], deg Q <= m
        Qs = [('1', lambda t: mpf(1), 0)]
        if m >= 1:
            Qs += [('t', lambda t: t, 1), ('1-t', lambda t: 1 - t, 1)]
            Qs += [('t-(%s)' % mp.nstr(a, 3), (lambda a: lambda t: t - a + mpf(10) ** -60)(a), 1) for a in sorted(set(c)) if a < 0]
            Qs += [('(%s)-t' % mp.nstr(a, 3), (lambda a: lambda t: a + mpf(10) ** -60 - t)(a), 1) for a in sorted(set(c)) if a > 1]
        if m >= 2:
            Qs += [('t(1-t)', lambda t: t * (1 - t), 2)]
            Qs += [('(t-c%d)^2' % (i + 1), (lambda a: lambda t: (t - a) ** 2)(c[i]), 2) for i in range(n)]
        worst = None
        for name, Q, dq in Qs:
            beta = [b[i] * Q(c[i]) for i in range(n)]
            bm = max(abs(x) for x in beta)
            SQ = [i for i in range(n) if abs(beta[i]) > bm * mpf(10) ** -40]
            rQ = rank_on(X, SQ)[0]
            npos = sum(1 for i in SQ if beta[i] > 0); nneg = len(SQ) - npos
            sl = (npos - (k + 1 + rQ), nneg - rQ)
            if worst is None or min(sl) < min(worst[1]): worst = (name, sl, npos, nneg, rQ)
        print('       (e) Cor. 4 sign counts: worst Q = %s: n+ - (k+1+r) = %d, n- - r = %d (n+ %d, n- %d, r %d) %s' % (
            worst[0], worst[1][0], worst[1][1], worst[2], worst[3], worst[4], 'OK' if min(worst[1]) >= 0 else 'VIOLATED'))
        # (f) Gordan test of Corollary 5: is some row in R_m = span{b w : |w| <= m} positive on T = supp F_k ?
        if X:
            T = [i for i in range(n) if max(abs(x[i]) for x in X) > mpf(10) ** -30]
            for lab, R in (('b Q(C)', [[b[i] * c[i] ** j for i in range(n)] for j in range(m + 1)]), ('all bw', rowspace(A, b, c, n, m))):
                print('       (f) Gordan LP, rows %s (dim %d), |T| = %d: margin %s' % (lab, len(R), len(T), gordan(R, T)))
        sys.stdout.flush()


def rowspace(A, b, c, n, m):
    O = Ortho(n); O.add(b); level = [b]
    for _ in range(m):
        new = []
        for r in level:
            for v in ([mp.fsum(r[i] * A[i][j] for i in range(j, n)) for j in range(n)], [r[i] * c[i] for i in range(n)]):
                if O.add(v): new.append(O.B[-1])
        level = new
    return O.B


def gordan(R, T):
    """max t subject to (sum_l al_l R_l)_i >= t on T, |al_l| <= 1 (float LP). t > 0: a row positive on T exists."""
    import numpy as np
    from scipy.optimize import linprog
    sc = [max(abs(x) for x in r) for r in R]                     # scale of each row over ALL stages (a scale over T
    Rf = np.array([[float(r[i] / s_) for i in T] for r, s_ in zip(R, sc)])   # alone blew rounding noise up; NOTES Sec. 2)
    L = Rf.shape[0]
    cobj = np.zeros(L + 1); cobj[-1] = -1
    Aub = np.hstack([-Rf.T, np.ones((len(T), 1))]); bub = np.zeros(len(T))
    res = linprog(cobj, A_ub=Aub, b_ub=bub, bounds=[(-1, 1)] * L + [(None, 1)], method='highs')
    if res.status != 0: return 'LP status %d' % res.status
    # recheck in mpmath: rho = sum al_l R_l / max|R_l| with the LP's al; min over T of rho_i / max_T |rho_i|
    al = res.x[:L]
    rho = [mp.fsum(mpf(float(al[l])) * R[l][i] / sc[l] for l in range(L)) for i in T]
    return '%.3g (mp recheck: min rho on T = %s, max|rho| on T = %s)' % (-res.fun, mp.nstr(min(rho), 3), mp.nstr(max(abs(x) for x in rho), 3))


if __name__ == '__main__':
    main()
