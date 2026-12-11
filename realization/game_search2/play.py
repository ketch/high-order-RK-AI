"""Extract the one-end-game play made by the finish end of a stored explicit RK method (numerical, mpmath).

usage: python play.py METHOD.txt p [K] [dps] [out.json]

The finish end E'_k = span{w(A^T, C) b} is the system (A', C', eta) with the stages in reverse order,
A' = reversed A^T, nodes c' = 1 - c and eta = reversed b; the polynomial of w(A', C') eta is w(J, tau) 1 in
tau = 1 - s (NOTES.md, Section 1). For this system the program computes, for every stage m (reflected order):
  h_m   = order of the stage (Lemma A of growth_measure/NOTES.md): the largest j <= K at which the stage is not a
          pivot of F_j (rows of order j on stages <= m gain a dimension at m);
  node  = c'_m and its class (equal nodes within 1e-30);
  the dimensions u_j(m) = dim U_j(m) after the stage;
  rank of X(y) = J U_(H-1) + (t-y) U^(y)_(H-1) at the true node, against a random node (special node test),
  feasible-space dimension f = H+1 - rank X, and whether the stage could have had order H+1 at its node.
All rank decisions use relative tolerances; the smallest accepted and the largest rejected pivot are printed.
"""
import sys, json, random
import mpmath as mp


def read(fn):
    A = {}; b = {}; n = 0
    for line in open(fn):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        if f[0] == 'a':
            i, j = int(f[1]), int(f[2]); A[(i - 1, j - 1)] = mp.mpf(f[3]); n = max(n, i)
        elif f[0] == 'b':
            i = int(f[1]); b[i - 1] = mp.mpf(f[2]); n = max(n, i)
    return n, A, b


GAP = {'acc': mp.inf, 'rej': mp.mpf(0)}


def echelon(rows, order, tol):
    """Row echelon form with partial pivoting, columns visited in `order`.
    Returns list of (pivot column, row). Rows must be pre-scaled (max abs ~ 1)."""
    M = [list(r) for r in rows]
    out = []
    for col in order:
        if not M:
            break
        bi, bv = -1, mp.mpf(0)
        for i, r in enumerate(M):
            v = abs(r[col])
            if v > bv:
                bi, bv = i, v
        if bv <= tol:
            if bv > GAP['rej']:
                GAP['rej'] = bv
            continue
        if bv < GAP['acc']:
            GAP['acc'] = bv
        pr = M.pop(bi)
        piv = pr[col]
        newM = []
        for r in M:
            f = r[col] / piv
            if f != 0:
                r = [x - f * y for x, y in zip(r, pr)]
            r[col] = mp.mpf(0)
            newM.append(r)
        M = newM
        out.append((col, pr))
    return out


def rank(rows, L, tol):
    if not rows:
        return 0
    sc = []
    for r in rows:
        m = max(abs(x) for x in r)
        if m > 0:
            sc.append([x / m for x in r])
    return len(echelon(sc, list(range(L)), tol))


def main():
    fn, p = sys.argv[1], int(sys.argv[2])
    K = int(sys.argv[3]) if len(sys.argv) > 3 and sys.argv[3] != '-' else p // 2
    mp.mp.dps = int(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[4] != '-' else 100
    out = sys.argv[5] if len(sys.argv) > 5 else None
    tol = mp.mpf(10) ** (-(mp.mp.dps * 3 // 10))      # 1e-30 at 100 digits
    n, A, b = read(fn)
    c = [mp.fsum(A.get((i, j), 0) for j in range(i)) for i in range(n)]
    # reflected system
    R = lambda i: n - 1 - i
    Ar = [[A.get((R(j), R(i)), mp.mpf(0)) for j in range(n)] for i in range(n)]   # Ar[i][j] = A[R(j)][R(i)]
    cr = [1 - c[R(i)] for i in range(n)]
    eta = [b.get(R(i), mp.mpf(0)) for i in range(n)]
    for i in range(n):
        for j in range(i, n):
            assert Ar[i][j] == 0
    d1 = max(abs(mp.fsum(Ar[i][j] * eta[j] for j in range(i)) - cr[i] * eta[i]) for i in range(n))
    print(f"{fn.split('/')[-1]} p={p} n={n} K={K} dps={mp.mp.dps}  max|A'eta - C'eta| = {mp.nstr(d1, 3)}", flush=True)
    L = K + 1
    # closure: pairs (level, poly, col); independence on the columns (Gram-Schmidt twice)
    Q = []
    pairs = []

    def addvec(lev, pol, col):
        nv = mp.sqrt(mp.fsum(x * x for x in col))
        w = list(col)
        for _ in range(2):
            for q in Q:
                dd = mp.fsum(a * b_ for a, b_ in zip(w, q))
                w = [a - dd * b_ for a, b_ in zip(w, q)]
        nw = mp.sqrt(mp.fsum(x * x for x in w))
        if nv > 0 and nw / nv > tol:
            Q.append([x / nw for x in w])
            pairs.append((lev, [x / nv for x in pol], [x / nv for x in col]))
            return True, nw / nv
        return False, (nw / nv if nv > 0 else mp.mpf(0))

    pol0 = [mp.mpf(0)] * L; pol0[0] = mp.mpf(1)
    addvec(0, pol0, eta)
    new = [pairs[0]]
    acc_min, rej_max = mp.inf, mp.mpf(0)
    for lev in range(1, K + 1):
        nxt = []
        for (_, pol, col) in new:
            pJ = [mp.mpf(0)] + [pol[i] / (i + 1) for i in range(L - 1)]
            assert pol[L - 1] == 0 or lev <= K
            pT = [mp.mpf(0)] + pol[:L - 1]
            cA = [mp.fsum(Ar[i][j] * col[j] for j in range(i)) for i in range(n)]
            cC = [cr[i] * col[i] for i in range(n)]
            for (pp, cc) in ((pJ, cA), (pT, cC)):
                ok, r = addvec(lev, pp, cc)
                if ok:
                    acc_min = min(acc_min, r); nxt.append(pairs[-1])
                else:
                    rej_max = max(rej_max, r)
        new = nxt
    dimE = [sum(1 for pr in pairs if pr[0] <= j) for j in range(K + 1)]
    d = [dimE[j] - (j + 1) for j in range(K + 1)]
    print(f"closure gap: smallest kept {mp.nstr(acc_min, 3)}, largest rejected {mp.nstr(rej_max, 3)}")
    print("d:", d[1:], flush=True)

    def rows_at(j):
        rr = []
        for (lev, pol, col) in pairs:
            if lev <= j:
                v = pol + col
                m = max(abs(x) for x in v)
                rr.append([x / m for x in v])
        return rr

    # orders h_m: pivot stages of F_j (echelon with the polynomial columns first)
    pivots = []
    for j in range(K + 1):
        ech = echelon(rows_at(j), list(range(L)) + [L + i for i in range(n)], tol)
        npol = sum(1 for (cc, _) in ech if cc < L)
        assert npol == j + 1, (j, npol)
        pv = set(cc - L for (cc, _) in ech if cc >= L)
        assert len(pv) == d[j], (j, len(pv), d[j])
        pivots.append(pv)
    h = []
    for m in range(n):
        js = [j for j in range(K + 1) if m in pivots[j]]
        hm = (min(js) - 1) if js else K
        assert all(m in pivots[j] for j in range(hm + 1, K + 1))
        h.append(hm)
    print("orders h (reflected stage order):", h, flush=True)
    assert [sum(1 for x in h if x < j) for j in range(K + 1)] == d
    # node classes
    cls = []
    reps = []
    for m in range(n):
        lab = None
        for q in range(m):
            if abs(cr[q] - cr[m]) < mp.mpf(10) ** -30:
                lab = cls[q]; break
        if lab is None:
            lab = len(reps); reps.append(cr[m])
        cls.append(lab)

    # U_j(m) for all m: echelon with the stage columns first
    Uall = []
    for j in range(K + 1):
        ech = echelon(rows_at(j), [L + i for i in range(n)] + list(range(L)), tol)
        assert all(cc >= L for (cc, _) in ech)          # admissible: no pair with zero column
        Uall.append([(cc - L, r[:j + 1]) for (cc, r) in ech])

    def U(j, m):          # polys of columns of E_j vanishing on stages 0..m-1
        if j < 0:
            return []
        return [pl for (pv, pl) in Uall[j] if pv >= m]

    def Uy(j, m, y):      # vanishing on stages 0..m-1 except those with node y
        if j < 0:
            return []
        same = [q for q in range(m) if cls[q] == cls[m]]
        if not same:
            return U(j, m)
        first = [L + q for q in range(m) if q not in same]
        rest = [L + q for q in range(n) if L + q not in first]
        ech = echelon(rows_at(j), first + rest + list(range(L)), tol)
        return [r[:j + 1] for (cc, r) in ech if cc not in first]

    def Jp(u):
        return [mp.mpf(0)] + [u[i] / (i + 1) for i in range(len(u))]

    def Tp(u, y):
        o = [mp.mpf(0)] * (len(u) + 1)
        for i, x in enumerate(u):
            o[i + 1] += x; o[i] -= y * x
        return o

    def pad(v, LL):
        return list(v) + [mp.mpf(0)] * (LL - len(v))

    def Xrows(H, m, y, fresh):
        LL = H + 1
        rws = [pad(Jp(u), LL) for u in U(H - 1, m)]
        Ub = U(H - 1, m) if fresh else Uy(H - 1, m, y)
        rws += [pad(Tp(u, y), LL) for u in Ub]
        return rws

    rnd = random.Random(1)
    info = []
    print("stage node-class  rep  h   u_j after (j=0..K)   rankX(y) rankX(rand)  f(y)  next-order-feasible  special")
    for m in range(n):
        H = h[m]
        y = cr[m]
        rep = any(cls[q] == cls[m] for q in range(m))
        u_after = [rank(U(j, m + 1), j + 1, tol) for j in range(K + 1)]
        if H == 0:
            info.append(dict(stage=m + 1, cls=cls[m], rep=rep, h=H, u=u_after))
            print(f"{m+1:3d}  {cls[m]:3d}  {'R' if rep else ' '}  {H:2d}  {u_after}")
            continue
        X = Xrows(H, m, y, fresh=not rep)
        yr = mp.mpf(rnd.random()) * 3 - 1
        Xr = Xrows(H, m, yr, fresh=True)
        rX, rXr = rank(X, H + 1, tol), rank(Xr, H + 1, tol)
        # order H+1 feasible at node y: exists nu in P_(H+1)^* annihilating X_(H+1)(y) but not U_(H+1)(m)
        nf = None
        if H < K:
            X1 = Xrows(H + 1, m, y, fresh=not rep)
            r1 = rank(X1, H + 2, tol)
            r2 = rank(X1 + [pad(u, H + 2) for u in U(H + 1, m)], H + 2, tol)
            nf = r2 > r1
        spec = (not rep) and rX < rXr
        info.append(dict(stage=m + 1, cls=cls[m], rep=rep, h=H, u=u_after, rankX=rX, rankXrand=rXr,
                         f=H + 1 - rX, next_feasible=nf, special=spec, node=mp.nstr(y, 20)))
        print(f"{m+1:3d}  {cls[m]:3d}  {'R' if rep else ' '}  {H:2d}  {u_after}  {rX:3d} {rXr:3d}  {H+1-rX:3d}  {nf}  {'SPECIAL' if spec else ''}",
              flush=True)
    # generic-rank signature after each of the first PLAY_SIG stages: rank of J U_(H-1) + (t-y) U_(H-1) + U_(Lc-1)
    # for a random fresh node y, all 1 <= H <= K and 0 <= Lc <= H (compared with modular states in sigcmp.py)
    import os
    nsig = int(os.environ.get('PLAY_SIG', '0'))
    sigs = []
    for m in range(1, nsig + 1):
        yr = mp.mpf(rnd.random()) * 3 - 1
        sg = {}
        for H in range(1, K + 1):
            base = Xrows(H, m, yr, fresh=True)
            for Lc in range(H + 1):
                extra = [pad(u, H + 1) for u in U(Lc - 1, m)] if Lc > 0 else []
                sg[f"{H},{Lc}"] = rank(base + extra, H + 1, tol)
        sigs.append(sg)
        print(f"signature after stage {m}: " + ' '.join(f"{H}:" + ','.join(str(sg[f'{H},{Lc}']) for Lc in range(H + 1)) for H in range(1, K + 1)), flush=True)
    if nsig:
        info.append({"signatures": sigs})
    # PLAY_DIV="m:j:y_stage,...": roots of the (one-dimensional) U_j(m) and whether U_j(m)/(t - c'_y) lies in U_(j+1)(m)
    for spec in [x for x in os.environ.get('PLAY_DIV', '').split(',') if x]:
        m, j, ys = [int(x) for x in spec.split(':')]
        Uj = [u for u in U(j, m) if max(abs(x) for x in u) > tol]
        print(f"U_{j} after stage {m}: rank {rank(Uj, j + 1, tol)}")
        if rank(Uj, j + 1, tol) == 1:
            v0 = Uj[0]
            cs = list(v0)
            while abs(cs[-1]) < tol * max(abs(x) for x in cs):
                cs.pop()
            rts = mp.polyroots(cs[::-1], maxsteps=400, extraprec=400)
            print("  v0 coefficients:", [mp.nstr(x / cs[-1], 10) for x in cs])
            print("  roots of v0:", [mp.nstr(r, 10) for r in rts])
            y = cr[ys - 1]
            # synthetic division by (t - y)
            q = [mp.mpf(0)] * (len(cs) - 1); rem = mp.mpf(0)
            acc = mp.mpf(0)
            for i in range(len(cs) - 1, -1, -1):
                acc = acc * y + cs[i]
                if i > 0:
                    q[i - 1] = acc
                else:
                    rem = acc
            print(f"  v0(c'_{ys}) relative: {mp.nstr(rem / max(abs(x) for x in cs), 5)}")
            U1 = U(j + 1, m)
            r1 = rank(U1, j + 2, tol); r2 = rank(U1 + [pad(q, j + 2)], j + 2, tol)
            print(f"  v0/(t - c'_{ys}) in U_{j+1}({m}): {r1 == r2} (ranks {r1}, {r2})")
    # rank-drop locus before a stage: PLAY_LOCUS="stage:H:Lc,..." -> roots of det(L X(y) R) (random real L, R)
    for spec in [x for x in os.environ.get('PLAY_LOCUS', '').split(',') if x]:
        st, H, Lc = [int(x) for x in spec.split(':')]
        m = st - 1                      # state after the first st-1 stages
        extra = [pad(u, H + 1) for u in U(Lc - 1, m)] if Lc > 0 else []
        def Xy(y):
            return Xrows(H, m, y, fresh=True) + extra
        r0 = rank(Xy(mp.mpf(rnd.random()) * 3 - 1), H + 1, tol)
        nr = len(Xy(mp.mpf(0)))
        Lm = mp.matrix([[mp.mpf(rnd.random()) - 0.5 for _ in range(nr)] for _ in range(r0)])
        Rm = mp.matrix([[mp.mpf(rnd.random()) - 0.5 for _ in range(r0)] for _ in range(H + 1)])
        xs = [mp.mpf(i) / 3 - 1 for i in range(r0 + 1)]
        ys = [mp.det(Lm * mp.matrix(Xy(x)) * Rm) for x in xs]
        # Newton interpolation -> monomial coefficients
        V = mp.matrix([[x ** e for e in range(r0 + 1)] for x in xs])
        coef = mp.lu_solve(V, mp.matrix(ys))
        cs = [coef[i] for i in range(r0 + 1)]
        while len(cs) > 1 and abs(cs[-1]) < mp.mpf(10) ** -40 * max(abs(c) for c in cs):
            cs.pop()
        rts = mp.polyroots(cs[::-1], maxsteps=400, extraprec=400) if len(cs) > 1 else []
        out = []
        for r in rts:
            if abs(mp.im(r)) < mp.mpf(10) ** -20:
                rr = mp.re(r)
                out.append((mp.nstr(rr, 12), rank(Xy(rr), H + 1, mp.mpf(10) ** -20)))
            else:
                out.append((mp.nstr(r, 8), None))
        print(f"locus before stage {st} (H={H}, Lc={Lc}): generic rank {r0}, det degree {len(cs)-1}, roots (value, rank there): {out}; "
              f"node of stage {st}: {mp.nstr(cr[st-1], 12)}", flush=True)
    print(f"rank-test gap: smallest accepted pivot {mp.nstr(GAP['acc'], 3)}, largest rejected {mp.nstr(GAP['rej'], 3)}")
    print("nodes c' by class:", [mp.nstr(x, 12) for x in reps])
    if out:
        json.dump(dict(file=fn, p=p, K=K, n=n, d=d, h=h, cls=cls, nodes=[mp.nstr(x, 40) for x in cr], info=info,
                       gap=[mp.nstr(GAP['acc'], 3), mp.nstr(GAP['rej'], 3)],
                       closure_gap=[mp.nstr(acc_min, 3), mp.nstr(rej_max, 3)]), open(out, 'w'), indent=0)


if __name__ == '__main__':
    main()
