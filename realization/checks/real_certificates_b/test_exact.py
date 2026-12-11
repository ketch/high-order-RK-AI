"""Checker B: exact (rational) test of Lemma R, Lemma R' and Corollaries 2-5 on
methods with rational coefficients.  Usage: python3 test_exact.py FILE p [kmax]
Every statement printed here is an exact computation over Q."""
import sys, random, time
from fractions import Fraction
from rklib import *


def echelon(vecs):
    """exact row echelon form; returns list of independent reduced vectors"""
    basis = []  # list of (pivot, vector)
    for v in vecs:
        w = list(v)
        for piv, bv in basis:
            if w[piv] != 0:
                f = w[piv] / bv[piv]
                w = [x - f * y for x, y in zip(w, bv)]
        nz = [i for i, x in enumerate(w) if x != 0]
        if nz:
            basis.append((nz[0], w))
    return [bv for _, bv in basis]


def rank_on(vecs, S):
    return len(echelon([[v[i] for i in S] for v in vecs]))


def inertia(M):
    """exact inertia of a symmetric rational matrix by symmetric elimination;
    returns (npos, nneg, nzero) or raises if a 2x2 block is needed (then the
    matrix is indefinite unless the block is zero)"""
    M = [list(r) for r in M]
    n = len(M)
    idx = list(range(n))
    npos = nneg = 0
    while idx:
        piv = next((i for i in idx if M[i][i] != 0), None)
        if piv is None:
            if any(M[i][j] != 0 for i in idx for j in idx):
                return ('indefinite (zero diagonal, nonzero off-diagonal)',)
            break
        d = M[piv][piv]
        if d > 0: npos += 1
        else: nneg += 1
        rest = [i for i in idx if i != piv]
        for i in rest:
            f = M[i][piv] / d
            if f != 0:
                for j in rest:
                    M[i][j] -= f * M[piv][j]
        idx = rest
    return (npos, nneg, n - npos - nneg)


def main():
    fname, p = sys.argv[1], int(sys.argv[2])
    K = (p - 1) // 2
    kmax = int(sys.argv[3]) if len(sys.argv) > 3 else K
    random.seed(4242)
    t0 = time.time()
    A, b, c = read_tableau(fname, exact=True)
    s = len(b)
    st = Stages(A, b, c, Fraction(1))
    F = forests_upto(K)
    live = [i for i in range(s) if b[i] != 0]
    print('# file %s  stages %d  p %d  (exact over Q)' % (fname, s, p))
    cl = clusters(c, list(range(s)), 0)
    nodes = sorted(set(c))
    seq = ''.join(('+' if b[i] > 0 else '-') if i in live else '0' for g in cl for i in g)
    print('# signs of b by node: %s; zero weights at stages %s; nodes outside [0,1]: %s' % (
        seq, [i + 1 for i in range(s) if i not in live], [str(x) for x in nodes if x < 0 or x > 1]))
    # Lemma R
    nbad, ntot = 0, 0
    for j in range(p):
        Kj = (p - 1 - j) // 2
        fl = [phi for m in range(Kj + 1) for phi in F[m]]
        bcj = [b[i] * c[i] ** j for i in range(s)]
        for a, phi in enumerate(fl):
            wv = [x * y for x, y in zip(bcj, st.v(phi))]
            for psi in fl[a:]:
                lhs = sum(x * y for x, y in zip(wv, st.v(psi)))
                rhs = Fraction(1, (j + size(phi) + size(psi) + 1) * gamma(phi) * gamma(psi))
                ntot += 1
                if lhs != rhs: nbad += 1
    print('LemmaR exact: %d triples, %d with lhs != rhs' % (ntot, nbad))
    sys.stdout.flush()
    for k in range(2, kmax + 1):
        m = p - 1 - 2 * k
        fl = [phi for mm in range(k + 1) for phi in F[mm]]
        cn = {n: [ci ** n for ci in c] for n in range(k + 1)}
        gens = [[gamma(phi) * x - y for x, y in zip(st.v(phi), cn[size(phi)])] for phi in fl if size(phi) >= 2]
        H = echelon(gens)
        E = echelon([st.v(phi) for phi in fl])
        T = [i for i in range(s) if any(g[i] != 0 for g in H)]
        SL = [i for i in T if i in live]
        r = rank_on(H, SL)
        clS = clusters(c, SL, 0)
        gm = g_m([(sum(1 for i in g if b[i] > 0), sum(1 for i in g if b[i] < 0)) for g in clS], m)
        print('\n== k = %d, m = %d: dim E^f_k = %d, dim H_k = %d (difference %d, expected %d); supp H_k = %s; '
              'live part %d stages, rank there r = %d, Cor3 bound g_m = %d: %s' % (
                  k, m, len(E), len(H), len(E) - len(H), k + 1, [i + 1 for i in T], len(SL), r, gm,
                  'holds' if r <= gm else 'VIOLATED'))
        # Corollary 2 on basis vectors and random integer combinations
        vecs = list(H) + [[sum(co * h[i] for co, h in zip([random.randint(-9, 9) for _ in H], H)) for i in range(s)]
                          for _ in range(5)] if H else []
        nv, minV = 0, None
        for x in vecs:
            masses = [sum(b[i] * x[i] ** 2 for i in g) for g in cl]
            nz = [w for w in masses if w != 0]
            V = sign_changes(nz)
            if nz and V < m + 1: nv += 1
            if nz and (minV is None or V < minV): minV = V
            for j in range(m + 1):
                if sum(w * g_[0] ** j for w, g_ in zip(masses, [[c[gg[0]]] for gg in cl])) != 0:
                    nv += 1
        print('   Cor2: %d vectors; violations %d; fewest sign changes of a nonzero measure %s (need %d)' % (
            len(vecs), nv, minV, m + 1))
        # Corollary 4
        Qs = q_candidates(nodes, m)
        worst, nfail, cache = None, 0, {}
        for name, lead, roots in Qs:
            sg = [0 if i not in live else (1 if b[i] > 0 else -1) * q_sign(lead, roots, c[i]) for i in range(s)]
            SQ = tuple(i for i in T if sg[i] != 0)
            if SQ not in cache: cache[SQ] = rank_on(H, list(SQ))
            rq = cache[SQ]
            npos = sum(1 for x in sg if x > 0); nneg = sum(1 for x in sg if x < 0)
            sl = min(npos - (k + 1 + rq), nneg - rq)
            if sl < 0: nfail += 1
            if worst is None or sl < worst[0]: worst = (sl, name, npos, nneg, rq)
        # inertia for Q = 1 and the worst Q
        ines = []
        for name, lead, roots in [Qs[0]] + [q for q in Qs if q[0] == worst[1]]:
            qb = [b[i] * q_value(lead, roots, c[i]) for i in range(s)]
            M = [[sum(qb[i] * u[i] * v[i] for i in range(s)) for v in E] for u in E]
            ines.append((name, inertia(M)))
        print('   Cor4: %d Q; failures %d; smallest slack %d at Q = %s (n+ %d, n- %d, r %d); inertia on E^f_k %s' % (
            len(Qs), nfail, worst[0], worst[1], worst[2], worst[3], worst[4], ines))
        # Lemma R' and Corollary 5
        Rm = st.rows(m)
        bad, tot = 0, 0
        for a, phi in enumerate(fl):
            for psi in fl[a:]:
                pr = [x * y for x, y in zip(st.v(phi), st.v(psi))]
                n = size(phi) + size(psi)
                cf = Fraction(1, gamma(phi) * gamma(psi))
                for w, row in Rm.items():
                    tot += 1
                    if sum(x * y for x, y in zip(row, pr)) != row_value_on_monomial(w, n, cf):
                        bad += 1
        # Gordan dual certificate: x generic in H_k with supp x = T, y = x o x
        cert = 'H_k = 0'
        if H:
            x = [sum(co * h[i] for co, h in zip([random.randint(1, 10 ** 6) for _ in H], H)) for i in range(s)]
            sx = [i for i in range(s) if x[i] != 0]
            y = [xi * xi for xi in x]
            orth = all(sum(rw[i] * y[i] for i in range(s)) == 0 for rw in Rm.values())
            cert = 'x o x >= 0 with supp = T: %s; R_m (x o x) = 0 exactly: %s' % (sx == T, orth)
        print("   LemmaR' exact: %d triples (|w| <= %d), %d wrong; Cor5 dual certificate: %s" % (tot, m, bad, cert))
        sys.stdout.flush()
    print('\n# done in %.1f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
