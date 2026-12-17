#!/usr/bin/env python3
"""Independent check of RKGen round 3, item 4 (non-vacuity): the joined method built the Lean way.

Exact rationals (fractions.Fraction). Every quantity follows the Lean definition of the same name:
* inputs: tableaux a1 (FrontA at e on range N1) and a2 (FrontA and FrontB at e' on range N2), checked here by exact
  rank computations (own code); N1 = 1 + Delta(0,e) + tauCnt(0,e), N2 = 1 + Delta(0,e') + e' (the counts of
  `gL_linear_joined`, values from `#eval` of the Lean definitions in Chk3.lean);
* `gK_join_ordinary` (JoinOrdinary.lean): coefficient rows B_d of a1, B2_d of a2 (arbitrary rows for `lcoeff d`, here
  particular solution + random null rows, as `choose` may return any), FrontB rows R_s (random rows nonzero at s),
  nu_s(t^d) = R_s . c^d, eps_s = R_s - sum_d nu_s(t^d) B2_d, kappa_d = <(1-t)^d t^(e+1)>,
  G_s(mu) = sum_d kappa_d B2_d[s] mu^d + sum_s' kappa_0 eps_s'[s] mu^(e'+1+s'); mu random (asserted: mu != 0,
  mu != nodes(a2)_s, G_s(mu) != 0); E = sum_s' mu^(e'+1+s') eps_s'; Bt_d = mu^d B2_d + [d = 0] E; then h random
  (asserted: h != 0, xs_sigma - h c_v != 0, eta != 0);
* `gJ_core` / `gJ_Data` (JoinCore.lean) for b1 = gJ_smulTab h a1, b2 = gJ_smulTab (1/mu) a2, B = h^-d B_d, Bt:
  phiL, yL, X2, reflTab, c1, x2, L1, L2, R (matrix of x -> y(L^ phi(x) - phi(L1 x))), Lp, W, T, Ti, zp, bp, gtab
  (A = T Lp_A Ti, c = (c1, x2), eta = T zp, b = bp Ti, block order of finSumFinEquiv);
* `gL_rescale` (Join.lean): M = D A Di, D = diag(1/eta), Di = diag(eta), b'_i = b_i eta_i.
Checked (asserts): GTab fields (A strictly lower, A eta = C eta), eta on the first block = 1 and on the second block =
formula (E) of `gJ_core`, all eta != 0; T.HasOrder(e+e'+2) (b w(A,C) eta = <w(J,t)1> for |w| <= e+e'+1); the classical
method: M strictly lower, caterpillar conditions b' w(M, diag(M1)) 1 = <w(J,t)1> for |w| <= e+e'+1 (MCaterpillarOrder,
via hasOrder_classicalTab_iff), and some word of length e+e'+2 fails (order exactly e+e'+2). Positive control: a
perturbed entry of M fails a caterpillar condition. The classical tableau is written in the layout `a i j value` /
`b i value` (1-based indices) and checked with realization/checks/tools/spancheck/spancheck.py at P = e+e'+2 (all rooted trees; reported
as information: only the caterpillar subset is claimed).

Inputs: random rational tableaux for small e, e'; for larger e the pipeline tableaux of join/jlib.py (`pipeline(k,
'tri')`, `pipeline(k, 'all')`, the blueprint's transcription of gL_pipeline_tri / gL_pipeline_all) are used only as
input generators; their FrontA/FrontB and stage counts are checked here with own code.

Usage: python3 join_lean_way.py OUTDIR [seed]
"""
import importlib.util
import itertools
import os
import random
import subprocess
import sys
from fractions import Fraction as Fr
from math import factorial

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "../../../.."))
SPANCHECK = os.path.join(REPO, "realization/checks/tools/spancheck/spancheck.py")

# Lean `#eval` values (Chk3.lean): k -> (1 + Delta 0 k + tauCnt 0 k, 1 + Delta 0 k + k)
LEAN_COUNTS = {1: (2, 3), 2: (6, 7), 3: (8, 10), 4: (14, 16), 5: (17, 20)}

# ------------------------------------------------------------------ polynomials (lists, index = degree)


def ptrim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def padd(a, b):
    n = max(len(a), len(b))
    return ptrim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def psub(a, b):
    return padd(a, [-x for x in b])


def pscale(c, a):
    return ptrim([c * x for x in a])


def pmul(a, b):
    if not a or not b:
        return []
    r = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return ptrim(r)


def polyJ(a):  # RK.polyJ: t^k -> t^(k+1)/(k+1)
    return ptrim([Fr(0)] + [x / (k + 1) for k, x in enumerate(a)])


def pX(a):
    return ptrim([Fr(0)] + list(a))


def ang(a):  # RKShort.ang: t^k -> 1/(k+1)
    return sum((x / (k + 1) for k, x in enumerate(a)), Fr(0))


def ppow(a, n):
    r = [Fr(1)]
    for _ in range(n):
        r = pmul(r, a)
    return r


def coeff(a, d):
    return a[d] if d < len(a) else Fr(0)


def wpoly(w, f):  # RK.wpoly: A :: w -> polyJ (wpoly w f), C :: w -> X * wpoly w f
    for Z in reversed(w):
        f = polyJ(f) if Z == 'A' else pX(f)
    return f


def words(L):
    return list(itertools.product('AC', repeat=L))


def words_upto(j):
    return [w for L in range(j + 1) for w in words(L)]

# ------------------------------------------------------------------ tableaux (RK.Tab restricted to N x N)


def nodes(a):  # RK.nodes = mulA a 1, sum over j < i
    return [sum((a[i][j] for j in range(i)), Fr(0)) for i in range(len(a))]


def act(a, w, v):  # RK.act
    c = nodes(a)
    N = len(a)
    for Z in reversed(w):
        if Z == 'A':
            v = [sum((a[i][j] * v[j] for j in range(i)), Fr(0)) for i in range(N)]
        else:
            v = [c[i] * v[i] for i in range(N)]
    return v


def smulTab(h, a):  # gJ_smulTab
    return [[h * x for x in row] for row in a]

# ------------------------------------------------------------------ exact linear algebra


def rref(M):
    M = [list(r) for r in M]
    piv = []
    r = 0
    ncol = len(M[0]) if M else 0
    for c in range(ncol):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = 1 / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    return M[:r], piv


def rank(M):
    return len(rref(M)[0]) if M else 0


def nullspace(M, n):
    """Basis of {x in K^n : M x = 0}."""
    if not M:
        return [[Fr(int(i == j)) for i in range(n)] for j in range(n)]
    R, piv = rref(M)
    free = [j for j in range(n) if j not in piv]
    out = []
    for f in free:
        x = [Fr(0)] * n
        x[f] = Fr(1)
        for i, p in enumerate(piv):
            x[p] = -R[i][f]
        out.append(x)
    return out


def solve_any(M, rhs, n):
    """One solution x of M x = rhs (M: m x n), or None."""
    aug = [list(M[i]) + [rhs[i]] for i in range(len(M))]
    R, piv = rref(aug)
    if n in piv:
        return None
    x = [Fr(0)] * n
    for i, p in enumerate(piv):
        x[p] = R[i][n]
    return x


def rows_system(a, j):
    """Columns w(A,C)1 (N x W) and polynomial coefficients (j+1) x W for |w| <= j."""
    ws = words_upto(j)
    N = len(a)
    cols = [act(a, w, [Fr(1)] * N) for w in ws]
    polys = [wpoly(w, [Fr(1)]) for w in ws]
    return ws, cols, polys


def row_for(a, j, nu_vals, rnd):
    """A row r on range N of order j with functional nu (given by nu(t^d), d <= j), plus random null rows."""
    ws, cols, polys = rows_system(a, j)
    N = len(a)
    M = [[cols[k][i] for i in range(N)] for k in range(len(ws))]  # r . col_w = nu(w^)
    rhs = [sum((coeff(polys[k], d) * nu_vals[d] for d in range(j + 1)), Fr(0)) for k in range(len(ws))]
    x = solve_any(M, rhs, N)
    if x is None:
        return None
    for nb in nullspace(M, N):
        cf = Fr(rnd.randint(-3, 3))
        x = [xi + cf * yi for xi, yi in zip(x, nb)]
    return x


def frontA(a, j):
    ws, cols, polys = rows_system(a, j)
    N = len(a)
    Cm = [[cols[k][i] for k in range(len(ws))] for i in range(N)]  # N x W
    Pm = [[coeff(polys[k], d) for k in range(len(ws))] for d in range(j + 1)]
    return rank(Cm + Pm) == rank(Cm)


def frontB(a, j):
    """For each stage s some row of order j (any functional) is nonzero at s: rows r with r.Cm in rowspace(Pm)."""
    ws, cols, polys = rows_system(a, j)
    N = len(a)
    W = len(ws)
    # unknowns (r_0..r_{N-1}, lam_0..lam_j): sum_i r_i col_w[i] - sum_d lam_d coeff(w^, d) = 0 for all w
    M = [[cols[k][i] for i in range(N)] + [-coeff(polys[k], d) for d in range(j + 1)] for k in range(W)]
    ns = nullspace(M, N + j + 1)
    return all(any(v[s] != 0 for v in ns) for s in range(N))

# ------------------------------------------------------------------ matrices


def matmul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), Fr(0)) for j in range(len(B[0]))] for i in range(len(A))]


def matvec(A, x):
    return [sum((A[i][k] * x[k] for k in range(len(x))), Fr(0)) for i in range(len(A))]


def vecmat(x, A):
    return [sum((x[k] * A[k][j] for k in range(len(x))), Fr(0)) for j in range(len(A[0]))]


def dot(x, y):
    return sum((a * b for a, b in zip(x, y)), Fr(0))


def diag(v):
    n = len(v)
    return [[v[i] if i == j else Fr(0) for j in range(n)] for i in range(n)]


def blocks(A11, A12, A21, A22):  # fromBlocks, then reindexed by finSumFinEquiv (inl v -> v, inr s -> N1 + s)
    return [r1 + r2 for r1, r2 in zip(A11, A12)] + [r1 + r2 for r1, r2 in zip(A21, A22)]


def zeros(m, n):
    return [[Fr(0)] * n for _ in range(m)]


def eye(n):
    return diag([Fr(1)] * n)


def word_mat_vec(Lt, w, v):  # gJ_wd L w *v v, word Z1...Zk acts as Z1(Z2(...))
    for Z in reversed(w):
        v = matvec(Lt[Z], v)
    return v

# ------------------------------------------------------------------ the construction


def gK_join_ordinary(a1, a2, e, e2, rnd):
    N1, N2 = len(a1), len(a2)
    # first system: coefficient rows B_d (lcoeff d) on range N1
    B = [row_for(a1, e, [Fr(int(d == dd)) for dd in range(e + 1)], rnd) for d in range(e + 1)]
    assert all(r is not None for r in B), "FrontA of a1 fails"
    # second system: coefficient rows B2_d, FrontB rows R_s, nu_s(t^d), null rows eps_s
    B2 = [row_for(a2, e2, [Fr(int(d == dd)) for dd in range(e2 + 1)], rnd) for d in range(e2 + 1)]
    assert all(r is not None for r in B2), "FrontA of a2 fails"
    ws, cols, polys = rows_system(a2, e2)
    Ns = nullspace([[cols[k][i] for i in range(N2)] + [-coeff(polys[k], d) for d in range(e2 + 1)]
                    for k in range(len(ws))], N2 + e2 + 1)
    c2 = nodes(a2)
    R = []
    for s in range(N2):
        while True:
            v = [Fr(0)] * (N2 + e2 + 1)
            for nb in Ns:
                cf = Fr(rnd.randint(-4, 4))
                v = [x + cf * y for x, y in zip(v, nb)]
            if v[s] != 0:
                break
        R.append(v[:N2])
    nu = [[dot(R[s], [c2[i] ** d for i in range(N2)]) for d in range(e2 + 1)] for s in range(N2)]
    eps = [[R[s][i] - sum((nu[s][d] * B2[d][i] for d in range(e2 + 1)), Fr(0)) for i in range(N2)]
           for s in range(N2)]
    # eps_s is a null row of order e2 (checked)
    for s in range(N2):
        for k, w in enumerate(ws):
            assert dot(eps[s], cols[k]) == 0
    kappa = [ang(pmul(ppow([Fr(1), Fr(-1)], d), ppow([Fr(0), Fr(1)], e + 1))) for d in range(e2 + 1)]
    assert all(kp != 0 for kp in kappa)

    def G(s, mu):
        return (sum((kappa[d] * B2[d][s] * mu ** d for d in range(e2 + 1)), Fr(0))
                + sum((kappa[0] * eps[sp][s] * mu ** (e2 + 1 + sp) for sp in range(N2)), Fr(0)))
    while True:
        mu = Fr(rnd.randint(-40, 40), rnd.randint(1, 9))
        if mu != 0 and all(mu != c2[s] for s in range(N2)) and all(G(s, mu) != 0 for s in range(N2)):
            break
    E = [sum((mu ** (e2 + 1 + sp) * eps[sp][i] for sp in range(N2)), Fr(0)) for i in range(N2)]
    Bt = [[mu ** d * B2[d][i] + (E[i] if d == 0 else 0) for i in range(N2)] for d in range(e2 + 1)]
    b2 = smulTab(1 / mu, a2)
    xs = [1 - nodes(b2)[N2 - 1 - sg] for sg in range(N2)]
    assert all(x != 0 for x in xs)
    c1 = nodes(a1)
    for _ in range(200):
        h = Fr(rnd.randint(-40, 40), rnd.randint(1, 9))
        if h == 0 or any(xs[sg] - h * c1[v] == 0 for sg in range(N2) for v in range(N1)):
            continue
        Bs = [[x / h ** d for x in B[d]] for d in range(e + 1)]
        out = gJ_core(smulTab(h, a1), b2, Bs, Bt, e, e2)
        if all(x != 0 for x in out['eta']):
            out.update(mu=mu, h=h, G=[G(s, mu) for s in range(N2)])
            return out
    raise AssertionError("no admissible h with all eta != 0 in 200 tries")


def gJ_core(b1, b2, B, Bt, e, e2):
    N1, N2 = len(b1), len(b2)
    c1 = nodes(b1)
    nb2 = nodes(b2)
    X2 = [1 - nb2[N2 - 1 - sg] for sg in range(N2)]
    for v in range(N1):
        for sg in range(N2):
            assert c1[v] != X2[sg], "hnode fails"

    def phi(x):  # gJ_phi
        p = []
        for d in range(e + 1):
            p = padd(p, pscale(sum((B[d][v] * x[v] for v in range(N1)), Fr(0)), [Fr(0)] * d + [Fr(1)]))
        return p

    def y(q):  # gJ_y as a column on Fin N2
        return [sum((ang(pmul(ppow([Fr(1), Fr(-1)], d), q)) * Bt[d][N2 - 1 - sg] for d in range(e2 + 1)), Fr(0))
                for sg in range(N2)]
    ofTab1 = [[b1[i][j] if j < i else Fr(0) for j in range(N1)] for i in range(N1)]
    reflTab = [[b2[N2 - 1 - sp][N2 - 1 - sg] if sp < sg else Fr(0) for sp in range(N2)] for sg in range(N2)]
    L1 = {'A': ofTab1, 'C': diag(c1)}
    L2 = {'A': reflTab, 'C': diag(X2)}
    unit = [[Fr(int(i == v)) for i in range(N1)] for v in range(N1)]
    Rm = {}
    for Z in 'AC':
        colsR = []
        for v in range(N1):
            x = unit[v]
            q = psub(wpoly((Z,), phi(x)), phi(matvec(L1[Z], x)))
            colsR.append(y(q))
        Rm[Z] = [[colsR[v][sg] for v in range(N1)] for sg in range(N2)]
    Lp = {Z: blocks(L1[Z], zeros(N1, N2), Rm[Z], L2[Z]) for Z in 'AC'}
    W = [[Rm['C'][sg][v] / (X2[sg] - c1[v]) for v in range(N1)] for sg in range(N2)]
    T = blocks(eye(N1), zeros(N1, N2), W, eye(N2))
    Ti = blocks(eye(N1), zeros(N1, N2), [[-x for x in r] for r in W], eye(N2))
    zp = [Fr(1)] * N1 + [Fr(0)] * N2
    bp = [ang(phi(unit[v])) for v in range(N1)] + [Fr(1)] * N2
    A = matmul(matmul(T, Lp['A']), Ti)
    Cm = matmul(matmul(T, Lp['C']), Ti)
    c = c1 + X2
    eta = matvec(T, zp)
    b = vecmat(bp, Ti)
    n = N1 + N2
    assert Cm == diag(c), "T C' T^-1 is not diag(c)"
    assert all(A[i][j] == 0 for i in range(n) for j in range(n) if i <= j), "A not strictly lower"
    assert matvec(A, eta) == [c[i] * eta[i] for i in range(n)], "A eta != C eta"
    assert eta[:N1] == [Fr(1)] * N1
    # formula (E) of gJ_core
    for sg in range(N2):
        val = sum((y(pmul([-c1[v], Fr(1)], phi(unit[v])))[sg] / (1 - nb2[N2 - 1 - sg] - c1[v]) for v in range(N1)),
                  Fr(0))
        assert eta[N1 + sg] == val, "eta differs from formula (E)"
    return dict(A=A, c=c, eta=eta, b=b)


def gL_rescale(G):
    eta = G['eta']
    n = len(eta)
    D = diag([1 / x for x in eta])
    Di = diag(eta)
    M = matmul(matmul(D, G['A']), Di)
    bb = [G['b'][i] * eta[i] for i in range(n)]
    return M, bb


def caterpillar_fail(M, b, L):
    """Words of length L whose condition b w(M, diag(M1)) 1 = <w(J,t)1> fails (classicalTab)."""
    n = len(M)
    c = matvec(M, [Fr(1)] * n)
    Lt = {'A': M, 'C': diag(c)}
    return [w for w in words(L) if dot(b, word_mat_vec(Lt, w, [Fr(1)] * n)) != ang(wpoly(w, [Fr(1)]))]


def gtab_fail(G, L):
    n = len(G['eta'])
    Lt = {'A': G['A'], 'C': diag(G['c'])}
    return [w for w in words(L) if dot(G['b'], word_mat_vec(Lt, w, G['eta'])) != ang(wpoly(w, [Fr(1)]))]


def random_tab(N, rnd):
    return [[Fr(rnd.randint(-9, 9), rnd.randint(1, 5)) if j < i else Fr(0) for j in range(N)] for i in range(N)]


def write_tab(path, M, b, header):
    with open(path, "w") as f:
        f.write(header)
        for i in range(len(M)):
            for j in range(i):
                if M[i][j] != 0:
                    f.write(f"a {i + 1} {j + 1} {M[i][j]}\n")
        for i in range(len(b)):
            f.write(f"b {i + 1} {b[i]}\n")


def main():
    outdir = sys.argv[1]
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    os.makedirs(outdir, exist_ok=True)
    rnd = random.Random(seed)
    spec = importlib.util.spec_from_file_location("jlib", os.path.join(HERE, "..", "join", "jlib.py"))
    jlib = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(jlib)
    cases = []
    for e, e2 in [(1, 1), (1, 2), (2, 1), (2, 2), (2, 3)]:
        cases.append((e, e2, "random", random_tab(LEAN_COUNTS[e][0], rnd), random_tab(LEAN_COUNTS[e2][1], rnd)))
    for e, e2 in [(3, 1), (3, 3), (4, 2)]:
        cases.append((e, e2, "pipeline", jlib.pipeline(e, 'tri', rnd), jlib.pipeline(e2, 'all', rnd)))
    allok = True
    for e, e2, src, a1, a2 in cases:
        p = e + e2 + 2
        N1, N2 = len(a1), len(a2)
        assert (N1, N2) == (LEAN_COUNTS[e][0], LEAN_COUNTS[e2][1]), (N1, N2)
        fa1, fa2, fb2 = frontA(a1, e), frontA(a2, e2), frontB(a2, e2)
        assert fa1 and fa2 and fb2, (fa1, fa2, fb2)
        out = gK_join_ordinary(a1, a2, e, e2, rnd)
        for L in range(p):
            assert not gtab_fail(out, L), f"GTab order fails at length {L}"
        M, bb = gL_rescale(out)
        n = len(M)
        assert all(M[i][j] == 0 for i in range(n) for j in range(n) if i <= j)
        for L in range(p):
            assert not caterpillar_fail(M, bb, L), f"caterpillar condition fails at length {L}"
        nfail = len(caterpillar_fail(M, bb, p))
        assert nfail > 0, "order is not exact"
        # positive control: perturb one entry
        Mp = [r[:] for r in M]
        Mp[n - 1][0] += 1
        ctrl = any(caterpillar_fail(Mp, bb, L) for L in range(p))
        assert ctrl, "perturbed tableau passes (control failed)"
        name = f"join_e{e}_e{e2}_{src}_seed{seed}.txt"
        path = os.path.join(outdir, name)
        hdr = (f"# joined method (check3/join_lean_way.py), e={e}, e'={e2}, N1={N1}, N2={N2}, {n} stages, "
               f"inputs: {src}, mu={out['mu']}, h={out['h']}; exact over Q; caterpillar order {p} [X]\n")
        write_tab(path, M, bb, hdr)
        sc = subprocess.run([sys.executable, SPANCHECK, path, str(p)], capture_output=True, text=True)
        res = [ln[:110] for ln in sc.stdout.splitlines() if ln.startswith("[X]") or "hold" in ln] or [sc.stderr.strip()[-200:]]
        print(f"(e,e')=({e},{e2}) {src}: N1={N1} N2={N2} n={n}; FrontA/FrontB ok; mu={out['mu']} h={out['h']}; "
              f"all G_s(mu) != 0; all eta != 0 (second block: {sum(1 for x in out['eta'][N1:] if x != 0)}/{N2} nonzero); "
              f"GTab HasOrder {p} ok; caterpillar order {p} ok; words of length {p} failing: {nfail}/{2 ** p}; "
              f"control detected; spancheck P={p}: exit {sc.returncode}: {res[0] if res else ''}", flush=True)
    print("ALL ASSERTIONS PASSED" if allok else "FAILURES")


if __name__ == "__main__":
    main()
