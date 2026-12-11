"""Checker B of game_search2: the finish end of a stored explicit method as a one-end play, numerically (mpmath).
Written from the definitions (growth_measure/NOTES.md, Section 1; game_search2/NOTES.md, Section 0), not from play.py.

usage: python endc.py METHOD.txt p [K] [dps] [tolexp] [what]
  what: comma list of  d (d-sequence, default), orders (orders h_m, node classes, useful levels, first NST stages),
        locus:ST:H:Lc (rank-drop locus of X(y) [+ U_(Lc-1)] before stage ST, as in NOTES Section 2)

Finish end: stages reversed, A' = reversed A^T, c' = 1 - c, eta = reversed b.
V_j = span{(w(A',C')eta, w(J,t)1) : |w| <= j}.  dim E'_j by column-pivoted Gram-Schmidt (largest residual first,
two projections), with the relative residual threshold 10^tolexp; the smallest accepted and the largest rejected relative
residual are printed for every level.
F_j = {x : (x, 0) in V_j};  order h_m = largest j <= K at which stage m is not a pivot of F_j (rows in stage order).
U_j(m) = {q : (x, q) in V_j, x_1 = ... = x_m = 0}  (the annihilator of M_j(m) when the system is admissible at j).
A stage m is useful at level j if dim U_j(m) < dim U_j(m-1).
"""
import sys, random
import mpmath as mp

STAT = {}


def read(fn):
    A, b, n = {}, {}, 0
    for line in open(fn):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        if f[0] == 'a':
            i, j = int(f[1]) - 1, int(f[2]) - 1
            A[(i, j)] = mp.mpf(f[3]); n = max(n, i + 1)
        elif f[0] == 'b':
            i = int(f[1]) - 1
            b[i] = mp.mpf(f[2]); n = max(n, i + 1)
    return n, A, b


def dot(u, v):
    return mp.fsum(a * b for a, b in zip(u, v))


def nrm(u):
    return mp.sqrt(dot(u, u))


def proj_out(w, Q):
    for _ in range(2):
        for q in Q:
            s = dot(w, q)
            if s:
                w = [a - s * b for a, b in zip(w, q)]
    return w


def pgs(vecs, tol, Q0=(), key='rank'):
    """column-pivoted Gram-Schmidt of vecs against the orthonormal list Q0.
    returns (indices accepted in order, new orthonormal vectors, accepted residuals, max rejected residual)"""
    Q = list(Q0)
    res = []
    for v in vecs:
        nv = nrm(v)
        w = proj_out(list(v), Q)
        res.append([w, nv])
    acc, newQ, accr = [], [], []
    alive = [i for i in range(len(vecs)) if res[i][1] > 0]
    while alive:
        rel = {i: nrm(res[i][0]) / res[i][1] for i in alive}
        i = max(alive, key=lambda t: rel[t])
        if rel[i] <= tol:
            break
        w = res[i][0]
        q = [a / nrm(w) for a in w]
        q = proj_out(q, Q + newQ)
        q = [a / nrm(q) for a in q]
        newQ.append(q); acc.append(i); accr.append(rel[i])
        alive.remove(i)
        for t in alive:
            s = dot(res[t][0], q)
            res[t][0] = [a - s * b for a, b in zip(res[t][0], q)]
    rej = max([nrm(res[i][0]) / res[i][1] for i in alive], default=mp.mpf(0))
    st = STAT.setdefault(key, [mp.inf, mp.mpf(0)])
    if accr:
        st[0] = min(st[0], min(accr))
    st[1] = max(st[1], rej)
    return acc, newQ, accr, rej


def nullspace(rows, ncols, tol):
    """orthonormal basis of {a : row . a = 0 for all rows}"""
    _, Qr, _, _ = pgs(rows, tol, key='null-rows')
    E = [[mp.mpf(1) if i == j else mp.mpf(0) for i in range(ncols)] for j in range(ncols)]
    _, N, _, _ = pgs(E, tol, Q0=Qr, key='null-compl')
    assert len(Qr) + len(N) == ncols
    return N


def main():
    fn, p = sys.argv[1], int(sys.argv[2])
    K = int(sys.argv[3]) if len(sys.argv) > 3 and sys.argv[3] != '-' else p // 2
    mp.mp.dps = int(sys.argv[4]) if len(sys.argv) > 4 else 130
    tol = mp.mpf(10) ** int(sys.argv[5]) if len(sys.argv) > 5 else mp.mpf(10) ** -40
    what = sys.argv[6].split(',') if len(sys.argv) > 6 else ['d']
    n, A, b = read(fn)
    c = [mp.fsum(A.get((i, j), 0) for j in range(i)) for i in range(n)]
    # reflected system: stage i of the end = stage n-1-i of the method
    Ar = [[A.get((n - 1 - j, n - 1 - i), mp.mpf(0)) if j < i else mp.mpf(0) for j in range(n)] for i in range(n)]
    cr = [1 - c[n - 1 - i] for i in range(n)]
    eta = [b.get(n - 1 - i, mp.mpf(0)) for i in range(n)]
    resid = max(abs(mp.fsum(Ar[i][j] * eta[j] for j in range(i)) - cr[i] * eta[i]) for i in range(n))
    print(f"{fn.split('/')[-1]}: p = {p}, n = {n}, K = {K}, dps = {mp.mp.dps}, tol = {mp.nstr(tol, 3)}; "
          f"max|A'eta - C'eta| = {mp.nstr(resid, 3)}; c'_1 = {mp.nstr(cr[0], 5)}", flush=True)
    D = K + 1                     # polynomial coefficients t^0..t^K
    # closure; pairs: (level, x, poly) normalized by |x|
    Q, pairs = [], []
    acc, newQ, accr, rej = pgs([eta], tol, key='closure')
    Q += newQ
    nv = nrm(eta)
    pairs.append((0, [a / nv for a in eta], [mp.mpf(1) / nv] + [mp.mpf(0)] * K))
    new = [pairs[0]]
    dims = [1]
    for lev in range(1, K + 1):
        cand = []
        for (_, x, q) in new:
            xa = [mp.fsum(Ar[i][j] * x[j] for j in range(i)) for i in range(n)]
            qa = [mp.mpf(0)] + [q[s] / (s + 1) for s in range(K)]
            xc = [cr[i] * x[i] for i in range(n)]
            qc = [mp.mpf(0)] + q[:K]
            assert q[K] == 0
            cand += [(xa, qa), (xc, qc)]
        ia, newQ, accr, rej = pgs([x for (x, _) in cand], tol, Q0=Q, key='closure')
        Q += newQ
        new = []
        for i in ia:
            x, q = cand[i]
            s = nrm(x)
            pr = (lev, [a / s for a in x], [a / s for a in q])
            pairs.append(pr); new.append(pr)
        dims.append(len(Q))
        print(f"  level {lev}: dim E'_{lev} = {len(Q)}, d_{lev} = {len(Q) - lev - 1}; smallest accepted "
              f"{mp.nstr(min(accr), 3) if accr else '-'}, largest rejected {mp.nstr(rej, 3)}", flush=True)
    d = [dims[j] - (j + 1) for j in range(K + 1)]
    print("d_1..d_K:", d[1:], flush=True)

    def basis(j):
        P_ = [pr for pr in pairs if pr[0] <= j]
        return [pr[1] for pr in P_], [pr[2][:j + 1] for pr in P_]

    def U(j, m):
        """basis (pgs-orthonormalized) of U_j(m) in the coefficient space of P_j"""
        if j < 0:
            return []
        X, Pq = basis(j)
        Dm = len(X)
        if m == 0:
            N = [[mp.mpf(1) if i == t else mp.mpf(0) for i in range(Dm)] for t in range(Dm)]
        else:
            rows = [[X[i][s] for i in range(Dm)] for s in range(m)]
            N = nullspace(rows, Dm, tol)
        polys = [[mp.fsum(a[i] * Pq[i][s] for i in range(Dm)) for s in range(j + 1)] for a in N]
        _, Ub, _, _ = pgs(polys, tol, key='U')
        return Ub

    cls, reps = [], []
    for m in range(n):
        lab = next((cls[q] for q in range(m) if abs(cr[q] - cr[m]) < mp.mpf(10) ** -30), None)
        if lab is None:
            lab = len(reps); reps.append(cr[m])
        cls.append(lab)

    for wh in what:
        if wh == 'orders':
            # pivots of F_j in stage order
            piv = []
            for j in range(K + 1):
                X, Pq = basis(j)
                Dm = len(X)
                rows = [[Pq[i][s] for i in range(Dm)] for s in range(j + 1)]
                N = nullspace(rows, Dm, tol)                 # coefficient vectors of F_j
                Fcols = [[mp.fsum(a[i] * X[i][r] for i in range(Dm)) for r in range(n)] for a in N]
                _, FQ, _, _ = pgs(Fcols, tol, key='F')        # orthonormal basis of F_j (columns)
                assert len(FQ) == d[j], (j, len(FQ), d[j])
                # rows of FQ in stage order: pivot if not in the span of the earlier rows
                RQ, pv = [], set()
                for r in range(n):
                    row = [f[r] for f in FQ]
                    w = proj_out(row, RQ)
                    if nrm(w) > mp.sqrt(tol):              # absolute, the columns are orthonormal
                        RQ.append([a / nrm(w) for a in w]); pv.add(r)
                        st = STAT.setdefault('F-rows', [mp.inf, mp.mpf(0)]); st[0] = min(st[0], nrm(w))
                    else:
                        st = STAT.setdefault('F-rows', [mp.inf, mp.mpf(0)]); st[1] = max(st[1], nrm(w))
                assert len(pv) == d[j]
                piv.append(pv)
            h = []
            for m in range(n):
                js = [j for j in range(K + 1) if m not in piv[j]]
                h.append(max(js))
                assert all((m in piv[j]) == (j > h[-1]) for j in range(K + 1))
            assert [sum(1 for x in h if x < j) for j in range(K + 1)] == d
            print("orders h_m (end order):", h)
            print("stages per order 1..K-1:", [sum(1 for x in h if x == j) for j in range(1, K)])
            NST = min(n, 28)
            prevu = [len(U(j, 0)) for j in range(K + 1)]
            seen = {}
            for m in range(NST):
                u = [len(U(j, m + 1)) for j in range(K + 1)]
                useful = [j for j in range(K + 1) if u[j] < prevu[j]]
                rep = cls[m] in seen
                seen.setdefault(cls[m], m + 1)
                print(f"  stage {m+1:2d}: order {h[m]:2d}  node {mp.nstr(cr[m], 8):>12}  class {cls[m]:2d}"
                      f"{' R(of stage %d)' % seen[cls[m]] if rep else '              '}  useful at {useful}  u after = {u}", flush=True)
                prevu = u
        elif wh.startswith('locus'):
            _, ST, H, Lc = wh.split(':')
            ST, H, Lc = int(ST), int(H), int(Lc)
            m = ST - 1
            UH = U(H - 1, m)
            UL = U(Lc - 1, m) if Lc > 0 else []
            print(f"locus before stage {ST} (H = {H}, Lc = {Lc}): dim U_{H-1}({m}) = {len(UH)}, dim U_{Lc-1}({m}) = {len(UL)}; "
                  f"node of stage {ST}: {mp.nstr(cr[ST-1], 15)}; earlier nodes: {sorted(set(mp.nstr(cr[q], 6) for q in range(m)))}")

            def Xy(y):
                rows = []
                for u in UH:
                    Ju = [mp.mpf(0)] + [u[s] / (s + 1) for s in range(H)]
                    tu = [mp.mpf(0)] * (H + 1)
                    for s in range(H):
                        tu[s + 1] += u[s]; tu[s] -= y * u[s]
                    rows += [Ju, tu]
                rows += [list(u) + [mp.mpf(0)] * (H + 1 - len(u)) for u in UL]
                return rows

            def rk(y):
                ia, _, accr, rej = pgs(Xy(y), tol, key='locus')
                return len(ia), (min(accr) if accr else None), rej

            rnd = random.Random(11)
            gens = [rk(mp.mpf(rnd.random()) * 4 - 1) for _ in range(3)]
            r0 = gens[0][0]
            assert all(g[0] == r0 for g in gens)
            print(f"  generic rank {r0} (3 random y; smallest accepted {mp.nstr(min(g[1] for g in gens), 3)}, "
                  f"largest rejected {mp.nstr(max(g[2] for g in gens), 3)})")
            rootsets = []
            for trial in range(2):
                nr = len(Xy(mp.mpf(0)))
                Lm = mp.matrix([[mp.mpf(rnd.random()) - 0.5 for _ in range(nr)] for _ in range(r0)])
                Rm = mp.matrix([[mp.mpf(rnd.random()) - 0.5 for _ in range(r0)] for _ in range(H + 1)])
                xs = [mp.mpf(i) / (r0 + 1) * 4 - 2 for i in range(r0 + 1)]
                vals = [mp.det(Lm * mp.matrix(Xy(x)) * Rm) for x in xs]
                V = mp.matrix([[x ** e for e in range(r0 + 1)] for x in xs])
                co = mp.lu_solve(V, mp.matrix(vals))
                cs = [co[i] for i in range(r0 + 1)]
                while len(cs) > 1 and abs(cs[-1]) < mp.mpf(10) ** -60 * max(abs(v) for v in cs):
                    cs.pop()
                rts = mp.polyroots(cs[::-1], maxsteps=500, extraprec=500) if len(cs) > 1 else []
                rootsets.append(rts)
                print(f"  det(L X(y) R), trial {trial}: degree {len(cs)-1}, real roots "
                      f"{[mp.nstr(mp.re(r), 10) for r in rts if abs(mp.im(r)) < 1e-30]}")
            common = [mp.re(r) for r in rootsets[0] if abs(mp.im(r)) < 1e-30 and
                      any(abs(r - s) < mp.mpf(10) ** -30 for s in rootsets[1])]
            for y in common:
                rr = rk(y)
                print(f"  root common to both trials y = {mp.nstr(y, 15)}: rank {rr[0]} (smallest accepted "
                      f"{mp.nstr(rr[1], 3) if rr[1] else '-'}, largest rejected {mp.nstr(rr[2], 3)})")
            # complex roots common to both trials (rank drops at non-real y)
            cc = [r for r in rootsets[0] if abs(mp.im(r)) >= 1e-30 and any(abs(r - s) < mp.mpf(10) ** -30 for s in rootsets[1])]
            print(f"  non-real roots common to both trials: {[mp.nstr(r, 8) for r in cc]}")
        elif wh.startswith('u'):
            # u_j(m) for the stages listed: u:9-12
            a_, b_ = [int(x) for x in wh.split(':')[1].split('-')]
            for m in range(a_, b_ + 1):
                print(f"  u_j after stage {m}: {[len(U(j, m)) for j in range(K + 1)]}", flush=True)
    for k_, v in STAT.items():
        print(f"rank decisions [{k_}]: smallest accepted {mp.nstr(v[0], 3)}, largest rejected {mp.nstr(v[1], 3)}")
    print("node classes (value):", [mp.nstr(x, 10) for x in reps])


if __name__ == '__main__':
    main()
