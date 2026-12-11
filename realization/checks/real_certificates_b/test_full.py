"""Checker B: Lemma R, Lemma R' and Corollaries 1-5 of
realization/real_certificates/NOTES.md on a method of order p (all trees),
in mpmath.  Usage: python3 test_full.py FILE p [dps]

Also used (with --lin) for tableaux that satisfy only the linear (word)
conditions: then the equalities of Lemma R are not expected, and the sign
tests (Corollaries 2-5) are evaluated with the word defects F_k.
"""
import sys, random, time
import mpmath as mp
import numpy as np
from scipy.optimize import linprog
from rklib import *

TOL = mp.mpf('1e-80')      # eigenvalue threshold (squared singular values)
NODETOL = mp.mpf('1e-40')
BTOL = mp.mpf('1e-60')


def nstr(x, n=3):
    return mp.nstr(x, n)


def gordan(Bcols, T, s):
    q = len(Bcols)
    if q == 0 or not T:
        return None
    Bf = np.array([[float(col[i]) for col in Bcols] for i in range(s)])
    cobj = np.zeros(q + 1)
    cobj[-1] = -1.0
    rows, rhs = [], []
    for i in T:
        rows.append(np.concatenate([-Bf[i], [1.0]])); rhs.append(0.0)
    for i in range(s):
        rows.append(np.concatenate([Bf[i], [0.0]])); rhs.append(1.0)
        rows.append(np.concatenate([-Bf[i], [0.0]])); rhs.append(1.0)
    res = linprog(cobj, A_ub=np.array(rows), b_ub=np.array(rhs),
                  bounds=[(None, None)] * (q + 1), method='highs')
    if res.status != 0:
        raise RuntimeError('LP failed: ' + res.message)
    lam = res.x[:q]
    rho = [mp.fsum(mp.mpf(lam[a]) * Bcols[a][i] for a in range(q)) for i in range(s)]
    mx = max(abs(r) for r in rho)
    marg = min(rho[i] for i in T) / mx if mx > 0 else mp.mpf(0)
    # dual (Gordan alternative): y >= 0 on T, sum y = 1, B_T^T y = 0 (L1 residual)
    nT = len(T)
    BT = Bf[T, :]                       # nT x q
    # variables y (nT), ep (q), em (q)
    c2 = np.concatenate([np.zeros(nT), np.ones(2 * q)])
    Aeq = np.zeros((q + 1, nT + 2 * q))
    Aeq[:q, :nT] = BT.T
    Aeq[:q, nT:nT + q] = -np.eye(q)
    Aeq[:q, nT + q:] = np.eye(q)
    Aeq[q, :nT] = 1.0
    beq = np.zeros(q + 1); beq[q] = 1.0
    res2 = linprog(c2, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * (nT + 2 * q), method='highs')
    dres = res2.fun if res2.status == 0 else float('nan')
    return res.x[-1], marg, dres


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    lin = '--lin' in sys.argv
    fname, p = args[0], int(args[1])
    mp.mp.dps = int(args[2]) if len(args) > 2 else 130
    random.seed(12345)
    t0 = time.time()
    A, b, c = read_tableau(fname)
    s = len(b)
    one = mp.mpf(1)
    st = Stages(A, b, c, one)
    K = (p - 1) // 2
    F = forests_upto(K)
    print('# file %s  stages %d  p %d  dps %d  mode %s' % (fname, s, p, mp.mp.dps, 'linear' if lin else 'full'))
    live = [i for i in range(s) if abs(b[i]) > BTOL]
    z0 = [i for i in range(s) if i not in live]
    print('# live stages %d, zero-weight stages %s; min |b| on live %s; max |b| on Z0 %s' % (
        len(live), [i + 1 for i in z0], nstr(min(abs(b[i]) for i in live)),
        nstr(max([abs(b[i]) for i in z0], default=mp.mpf(0)))))
    cl = clusters(c, list(range(s)), NODETOL)
    rep = {}
    for g in cl:
        r = c[g[0]]
        if abs(r) <= NODETOL: r = mp.mpf(0)
        if abs(r - 1) <= NODETOL: r = mp.mpf(1)
        for i in g: rep[i] = r
    nodes = sorted(set(rep.values()))
    seq = ''.join(('+' if b[i] > 0 else '-') if i in live else '0' for g in cl for i in g)
    print('# signs of b by node (clusters of equal nodes adjacent): %s' % seq)
    print('# clusters with >1 stage: %s' % [[i + 1 for i in g] for g in cl if len(g) > 1])
    print('# nodes outside [0,1]: %s' % [nstr(x, 4) for x in nodes if x < 0 or x > 1])
    lv = [b[i] for g in cl for i in g if i in live]
    print('# sign changes of b by node V = %d, #b>0 = %d, #b<0 = %d' % (
        sign_changes(lv), sum(1 for x in lv if x > 0), sum(1 for x in lv if x < 0)))

    # ---------------- linear conditions (all words of length <= p-1) ----------------
    nr, ncl = (p) // 2, (p - 1) // 2
    R = st.rows(nr)
    W = words_upto(ncl)
    maxerr = mp.mpf(0)
    for m1 in range(nr + 1):
        for w1 in (words_upto(m1)[m1]):
            r = R[w1]
            for m2 in range(0, min(ncl, p - 1 - m1) + 1):
                for w2 in W[m2]:
                    phi = word_forest(w2)
                    val = mp.fdot(r, st.v(phi))
                    ex = row_value_on_monomial(w1, m2, word_poly_coef(w2))
                    e = abs(val - mp.mpf(ex.numerator) / ex.denominator)
                    if e > maxerr: maxerr = e
    print('# linear (word) conditions, all words of length <= %d: max error %s' % (p - 1, nstr(maxerr)))

    # ---------------- Lemma R: sum b c^j v(phi) v(psi) = int t^j P_phi P_psi ----------------
    if not lin:
        maxerr, maxterm, npair = mp.mpf(0), mp.mpf(0), 0
        for j in range(p):
            Kj = (p - 1 - j) // 2
            fl = [phi for m in range(Kj + 1) for phi in F[m]]
            bcj = [b[i] * c[i] ** j for i in range(s)]
            for a, phi in enumerate(fl):
                wv = [x * y for x, y in zip(bcj, st.v(phi))]
                for psi in fl[a:]:
                    vp = st.v(psi)
                    lhs = mp.fdot(wv, vp)
                    rhs = mp.mpf(1) / ((j + size(phi) + size(psi) + 1) * gamma(phi) * gamma(psi))
                    e = abs(lhs - rhs)
                    tm = mp.fsum(abs(x * y) for x, y in zip(wv, vp))
                    npair += 1
                    if e > maxerr: maxerr = e
                    if tm > maxterm: maxterm = tm
        print('LemmaR: %d triples (j, phi, psi) with j + 2 max(|phi|,|psi|) <= p-1: max |lhs - rhs| = %s '
              '(largest sum of |terms| %s)' % (npair, nstr(maxerr), nstr(maxterm)))

    # ---------------- per degree k ----------------
    for k in range(2, K + 1):
        m = p - 1 - 2 * k
        fl = [phi for mm in range(k + 1) for phi in F[mm]]
        cn = {n: [ci ** n for ci in c] for n in range(k + 1)}
        gE = [(st.v(phi), norm(st.v(phi))) for phi in fl]
        Wb, evE, ek, gapE = orth_from_gens(gE, s, TOL)
        gH = []
        for phi in fl:
            n = size(phi)
            if n < 2: continue
            g = gamma(phi)
            vv = st.v(phi)
            gH.append(([g * x - y for x, y in zip(vv, cn[n])], g * norm(vv) + norm(cn[n])))
        UH, evH, hk, gapH = orth_from_gens(gH, s, TOL)
        gF = []
        for n in range(2, k + 1):
            for w in words_upto(n)[n]:
                phi = word_forest(w)
                g = gamma(phi)
                vv = st.v(phi)
                gF.append(([g * x - y for x, y in zip(vv, cn[n])], g * norm(vv) + norm(cn[n])))
        UF, evF, dk, gapF = orth_from_gens(gF, s, TOL)
        print('\n== k = %d, m = %d: dim E^f_k = %d, dim H_k = %d, d_k = dim F_k = %d (E^f - H = %d, expected k+1 = %d)'
              % (k, m, ek, hk, dk, ek - hk, k + 1))
        print('   rank gaps (largest zero eigenvalue, smallest nonzero): E %s %s; H %s %s; F %s %s' % (
            nstr(gapE[0]), nstr(gapE[1]), nstr(gapH[0]), nstr(gapH[1]), nstr(gapF[0]), nstr(gapF[1])))
        # Corollary 1 / Lemma R on bases: x in H_k (or F_k for --lin), y in E^f_k (or E_k)
        UD = UF if lin else UH
        if lin:
            gEw = []
            for n in range(0, k + 1):
                for w in words_upto(n)[n]:
                    vv = st.v(word_forest(w)); gEw.append((vv, norm(vv)))
            Wb, _, ek_w, _ = orth_from_gens(gEw, s, TOL)
        iso = mp.mpf(0)
        for j in range(m + 1):
            bcj = [b[i] * c[i] ** j for i in range(s)]
            for x in UD:
                bx = [u * v for u, v in zip(bcj, x)]
                for y in Wb:
                    iso = max(iso, abs(mp.fdot(bx, y)))
        print('   Cor1 isotropy: max |x^T diag(b c^j) y|, x in %s (orthonormal), y in %s, j <= m: %s' % (
            'F_k' if lin else 'H_k', 'E_k' if lin else 'E^f_k', nstr(iso)))
        # supports
        for name, U in (('H', UH), ('F', UF)):
            if lin and name == 'H':
                continue
            S, gS = support(U, TOL)
            SL = [i for i in S if i in live]
            r, gr = rank_restricted(U, SL, TOL)
            clS = clusters(c, SL, NODETOL)
            cnt = [(sum(1 for i in g if b[i] > 0), sum(1 for i in g if b[i] < 0)) for g in clS]
            gm = g_m(cnt, m)
            print('   %s_k: support %d stages (not in support: %s; gap %s %s); live support %d; rank on live support r = %d '
                  '(gap %s %s); Cor3 bound g_m = %d: %s' % (
                      name, len(S), [i + 1 for i in range(s) if i not in S], nstr(gS[0]), nstr(gS[1]), len(SL), r,
                      nstr(gr[0]), nstr(gr[1]), gm, 'holds' if r <= gm else 'VIOLATED'))
        # Corollary 2: sign changes of the measure b x^2 for x in D
        worst = None
        vecs = [('basis%d' % a, x) for a, x in enumerate(UD)]
        for t in range(5):
            if UD:
                co = [mp.mpf(random.gauss(0, 1)) for _ in UD]
                vecs.append(('rand%d' % t, [mp.fsum(co[a] * UD[a][i] for a in range(len(UD))) for i in range(s)]))
        nviol = 0
        for name, x in vecs:
            xn = norm(x)
            masses = [mp.fsum(b[i] * (x[i] / xn) ** 2 for i in g) for g in cl]
            nz = [w for w in masses if abs(w) > mp.mpf('1e-60')]
            V = sign_changes(nz)
            ok = (len(nz) == 0) or (V >= m + 1)
            if not ok: nviol += 1
            if worst is None or (len(nz) > 0 and V < worst[1]):
                worst = (name, V if nz else None, len(nz))
        print('   Cor2: %d vectors of %s tested; violations %d; fewest sign changes among nonzero measures: %s (need >= m+1 = %d)'
              % (len(vecs), 'F_k' if lin else 'H_k', nviol, worst, m + 1))
        # Corollary 4: positivity counts
        SD, _ = support(UD, TOL)
        cache = {}
        Qs = q_candidates(nodes, m)
        best = None
        nfail = 0
        for name, lead, roots in Qs:
            sgn = [0 if i not in live else (1 if b[i] > 0 else -1) * q_sign(lead, roots, rep[i]) for i in range(s)]
            SQ = tuple(i for i in range(s) if sgn[i] != 0)
            npos = sum(1 for x in sgn if x > 0); nneg = sum(1 for x in sgn if x < 0)
            key = tuple(i for i in SQ if i in SD)
            if key not in cache:
                cache[key] = rank_restricted(UD, list(key), TOL)[0]
            r = cache[key]
            slack = min(npos - (k + 1 + r), nneg - r)
            if slack < 0: nfail += 1
            if best is None or slack < best[0]:
                best = (slack, name, npos, nneg, r)
        print('   Cor4: %d polynomials Q (%s); failures %d; smallest slack %d at Q = %s (n+ = %d, n- = %d, r = %d; need n+ >= %d, n- >= %d)'
              % (len(Qs), 'complete up to sign pattern' if m <= 2 else 'sample', nfail, best[0], best[1], best[2], best[3],
                 best[4], k + 1 + best[4], best[4]))
        if not lin:
            # inertia of diag(b Q(c)) on E^f_k for a few Q
            for name, lead, roots in Qs[:3] + Qs[-2:]:
                qv = [b[i] * q_value(lead, roots, c[i]) for i in range(s)]
                ne = len(Wb)
                M = mp.zeros(ne, ne)
                for a in range(ne):
                    qa = [qv[i] * Wb[a][i] for i in range(s)]
                    for bb in range(a, ne):
                        M[a, bb] = mp.fdot(qa, Wb[bb]); M[bb, a] = M[a, bb]
                E, _ = mp.eigsy(M)
                ev = [E[i] for i in range(ne)]
                sc = max(abs(e) for e in ev)
                npos = sum(1 for e in ev if e > sc * mp.mpf('1e-60'))
                nneg = sum(1 for e in ev if e < -sc * mp.mpf('1e-60'))
                zer = [abs(e) for e in ev if abs(e) <= sc * mp.mpf('1e-60')]
                pos = [e for e in ev if e > sc * mp.mpf('1e-60')]
                print('   Cor4 inertia on E^f_k, Q = %s: (+%d, -%d, 0x%d); smallest positive %s, largest |zero| %s' % (
                    name, npos, nneg, ne - npos - nneg, nstr(min(pos)) if pos else '-', nstr(max(zer)) if zer else '-'))
        # Corollary 5: rows b w, |w| <= m
        Rm = st.rows(m)
        if not lin:
            # Lemma R': (bw)^T (v(phi) o v(psi)) = exact value, |phi|,|psi| <= k
            err = mp.mpf(0)
            npairs = 0
            for a, phi in enumerate(fl):
                for psi in fl[a:]:
                    pr = [x * y for x, y in zip(st.v(phi), st.v(psi))]
                    n = size(phi) + size(psi)
                    cf = Fraction(1, gamma(phi) * gamma(psi))
                    for w, row in Rm.items():
                        ex = row_value_on_monomial(w, n, cf)
                        e = abs(mp.fdot(row, pr) - mp.mpf(ex.numerator) / ex.denominator)
                        if e > err: err = e
                        npairs += 1
            print("   LemmaR': %d triples (w, phi, psi), |w| <= %d: max error %s" % (npairs, m, nstr(err)))
        gR = [(row, norm(row)) for row in Rm.values()]
        B, evR, qR, gapR = orth_from_gens(gR, s, TOL)
        orth = mp.mpf(0)
        for x in UD:
            xx = [xi * xi for xi in x]
            for col in B:
                orth = max(orth, abs(mp.fdot(col, xx)))
        T = SD
        rT = rank_restricted(B, T, TOL)[0]
        out = gordan(B, T, s)
        print('   Cor5: dim R_m = %d (gap %s %s), |T| = |supp| = %d, rank of R_m on T = %d; max |R_m (x o x)| over basis x: %s'
              % (qR, nstr(gapR[0]), nstr(gapR[1]), len(T), rT, nstr(orth)))
        if out is not None:
            print('   Cor5 Gordan LP: float margin %.3e, mp margin %s, dual residual (L1 of B_T^T y, y>=0, sum y = 1) %.3e'
                  % (out[0], nstr(out[1]), out[2]))
        sys.stdout.flush()
    print('\n# done in %.1f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
