#!/usr/bin/env python3
"""Independent check of RKGen round 2, item 5: the endpoint method `EndData.tab`, `EndData.weights` of
lean/RKGen/Endpoint.lean, built over Q for small p from data that satisfies `EndData.Valid`, written out and checked
with the project tool realization/checks/tools/spancheck/spancheck.py (exact, all rooted trees).

Own implementation (not bpN_test_endpoint.py): exact rationals (fractions.Fraction), polynomials as coefficient
lists. Every quantity follows the Lean definition of the same name (X2, A2, piPoly, z2, ycol, Ycoef, Ydcoef, xStage,
Fcoef, Fpi, sStage, Gcoef, Wcoef, secRow, tab, weights, stages; gN_predRow; gN_psi; gL_LinRow with RK.act and
RK.wpoly).

Data, for p = 3..6 (n = (p-1)//2, e = p-n-2; n <= 2, where the dense method is explicit):
* dense method: n = 1: one stage, b_0 = X (gN_hasDense_one, `HasDense K 1 1`); n = 2: Lean's `gN_hasDense_two`
  (a_10 = 1, b_0 = X - X^2/2, b_1 = X^2/2); s0 = Dcount n = n.
* second system: a random strictly lower triangular rational tableau with n2 = 1 + Delta(0, e) + e stages (the
  count of `gN_second_system`); rows Bt_d (functional lcoeff d) and rho (functional psi) of order e in the linear
  sense found by exact linear algebra, rho with all entries nonzero (random element of the solution space);
  nodes xs_0 = 0, xs_1..xs_n random, distinct, different from 1 - ct_s.
The script asserts every field of `EndData.Valid`, the explicit form (secRow vanishes at j >= sStage), writes the
tableau, and runs spancheck at P = p (expect: all hold) and P = p + 1; positive control: a perturbed entry must fail.

Usage: python3 endpoint_spancheck.py OUTDIR [seed]
"""
import itertools
import os
import random
import subprocess
import sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "../../../.."))
SPANCHECK = os.path.join(REPO, "realization/checks/tools/spancheck/spancheck.py")

# ------------------------------------------------------------------ polynomials (coefficient lists, index = degree)


def ptrim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def padd(a, b):
    n = max(len(a), len(b))
    return ptrim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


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


def peval(a, x):
    r = Fr(0)
    for c in reversed(a):
        r = r * x + c
    return r


def pderiv(a):
    return ptrim([i * a[i] for i in range(1, len(a))])


def pJ(a):  # RK.polyJ: integral from 0
    return ptrim([Fr(0)] + [a[i] / (i + 1) for i in range(len(a))])


def ang(a):  # RKShort.ang: integral over [0, 1]
    return sum((a[i] / (i + 1) for i in range(len(a))), Fr(0))


def pcomp_1mX(a):  # f(1 - X)
    r = []
    q = [Fr(1)]
    for c in a:
        r = padd(r, pscale(c, q))
        q = pmul(q, [Fr(1), Fr(-1)])
    return r


def ppow(a, k):
    r = [Fr(1)]
    for _ in range(k):
        r = pmul(r, a)
    return r


def lagrange(xs, vals):  # Lagrange.interpolate over the nodes xs
    r = []
    for i, xi in enumerate(xs):
        L = [Fr(1)]
        for k, xk in enumerate(xs):
            if k != i:
                L = pmul(L, [-xk / (xi - xk), 1 / (xi - xk)])
        r = padd(r, pscale(vals[i], L))
    return r

# ------------------------------------------------------------------ counting functions (Spec.lean)


def tri(m):
    return m * (m + 1) // 2


def rnum(i):
    r = 0
    for k in range(i):
        r = r if k + 1 <= tri(r) else r + 1
    return r


def Fsum(m):
    return sum(rnum(i) for i in range(1, m + 1))


def Ucnt(m):
    return tri(max(rnum(m) - 1, 0))


def Delta(q, k):
    return max(Fsum(k) - Fsum(q), 0) + Ucnt(k)

# ------------------------------------------------------------------ linear algebra over Q


def solve(M, rhs, rng):
    """A random solution x of M x = rhs (rows of M: equations), or None. Returns (x, nullspace basis)."""
    m, ncol = len(M), len(M[0])
    A = [list(M[i]) + [rhs[i]] for i in range(m)]
    piv = []
    r = 0
    for c in range(ncol):
        pr = next((i for i in range(r, m) if A[i][c] != 0), None)
        if pr is None:
            continue
        A[r], A[pr] = A[pr], A[r]
        inv = 1 / A[r][c]
        A[r] = [x * inv for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c)
        r += 1
    if any(A[i][ncol] != 0 for i in range(r, m)):
        return None, None
    free = [c for c in range(ncol) if c not in piv]
    basis = []
    for fc in free:
        v = [Fr(0)] * ncol
        v[fc] = Fr(1)
        for i, pc in enumerate(piv):
            v[pc] = -A[i][fc]
        basis.append(v)
    x = [Fr(0)] * ncol
    for i, pc in enumerate(piv):
        x[pc] = A[i][ncol]
    return x, basis

# ------------------------------------------------------------------ RK.act, RK.wpoly


def nodes(a, s):
    return [sum(a[i][j] for j in range(i)) for i in range(s)]


def act(a, s, w, v):  # RK.act: act (Z :: w) v = Z (act w v)
    for Z in reversed(w):
        if Z == "A":
            v = [sum(a[i][j] * v[j] for j in range(i)) for i in range(s)]
        else:
            c = nodes(a, s)
            v = [c[i] * v[i] for i in range(s)]
    return v


def wpoly(w, f):  # RK.wpoly
    for Z in reversed(w):
        f = pJ(f) if Z == "A" else pmul([Fr(0), Fr(1)], f)
    return f


def words(e):
    for l in range(e + 1):
        for w in itertools.product("AC", repeat=l):
            yield list(w)


def is_linrow(a, s, r, e, nu):  # gL_LinRow a r e nu
    return all(sum(r[i] * v for i, v in enumerate(act(a, s, w, [Fr(1)] * s))) == nu(wpoly(w, [Fr(1)]))
               for w in words(e))

# ------------------------------------------------------------------ the construction


def build(p, rng):
    n = (p - 1) // 2
    e = p - n - 2
    if n == 1:
        s0, a0, bp = 1, [[Fr(0)]], [[Fr(0), Fr(1)]]
    elif n == 2:
        s0, a0 = 2, [[Fr(0), Fr(0)], [Fr(1), Fr(0)]]
        bp = [[Fr(0), Fr(1), Fr(-1, 2)], [Fr(0), Fr(0), Fr(1, 2)]]
    else:
        raise SystemExit("n <= 2 only")
    n2 = 1 + Delta(0, e) + e
    W = list(words(e))
    for _ in range(1000):
        aT = [[Fr(rng.randint(-9, 9), rng.randint(1, 6)) if j < i else Fr(0) for j in range(n2)] for i in range(n2)]
        ct = nodes(aT, n2)
        M = [act(aT, n2, w, [Fr(1)] * n2) for w in W]  # equations: sum_s r_s M[w][s] = nu(wpoly w 1)
        Bt = []
        ok = True
        for d in range(e + 1):
            x, _ = solve(M, [(wpoly(w, [Fr(1)]) + [Fr(0)] * (d + 1))[d] for w in W], rng)
            if x is None:
                ok = False
                break
            Bt.append(x)
        if not ok:
            continue
        xs = [Fr(0)] + [Fr(rng.randint(2, 60), rng.randint(3, 13)) for _ in range(n)]
        if len(set(xs)) < n + 1 or any(x == 1 - c for x in xs for c in ct):
            continue
        piP = [Fr(1)]
        for x in xs:
            piP = pmul(piP, [-x, Fr(1)])
        psi = lambda f: ang(pmul(piP, pcomp_1mX(f)))
        x, basis = solve(M, [psi(wpoly(w, [Fr(1)])) for w in W], rng)
        if x is None:
            continue
        rho = list(x)
        for v in basis:
            c = Fr(rng.randint(1, 97), rng.randint(1, 11))
            rho = [r + c * vi for r, vi in zip(rho, v)]
        if any(r == 0 for r in rho):
            continue
        break
    else:
        raise SystemExit("no valid data found")
    # EndData.Valid
    assert n >= 1 and e <= n and n2 >= 1
    for d in range(e + 1):
        assert is_linrow(aT, n2, Bt[d], e, lambda f, d=d: (f + [Fr(0)] * (d + 1))[d])
    assert is_linrow(aT, n2, rho, e, psi) and all(r != 0 for r in rho)
    assert xs[0] == 0 and len(set(xs)) == n + 1 and all(x != 1 - c for x in xs for c in ct)
    # IsDense a0 s0 bp n is the Lean lemma gN_hasDense_one / gN_hasDense_two; here only deg and value at 0
    assert all(len(b) - 1 <= n and peval(b, 0) == 0 for b in bp)

    X2 = lambda s: 1 - ct[n2 - 1 - s]
    A2 = lambda s, s1: aT[n2 - 1 - s1][n2 - 1 - s]
    z2 = lambda s: rho[n2 - 1 - s] / peval(piP, X2(s))
    ycol = lambda P, s: sum((ang(pmul(ppow([Fr(1), Fr(-1)], d), P)) * Bt[d][n2 - 1 - s] for d in range(e + 1)), Fr(0))
    NS = s0 + n + n2
    Ycoef = lambda t, j: peval(bp[j], t) if j < s0 else Fr(0)
    Ydcoef = lambda t, j: peval(pderiv(bp[j]), t) if j < s0 else Fr(0)
    xStage = lambda i: 0 if i == 0 else s0 + i - 1
    Fcoef = lambda i, j: (1 if j == xStage(i) else 0) - Ydcoef(xs[i], j)
    Fpi = [lagrange(xs, [Fcoef(i, j) for i in range(n + 1)]) for j in range(NS + 3)]
    sStage = lambda s: s0 + n + s
    G = [[z2(s) * ((1 if j == sStage(s) else 0) - Ydcoef(X2(s), j) - peval(Fpi[j], X2(s))) for j in range(NS + 3)]
         for s in range(n2)]
    Wc = [[ycol(pJ(Fpi[j]), s) + sum((A2(s, s1) * G[s1][j] for s1 in range(s)), Fr(0)) for j in range(NS + 3)]
          for s in range(n2)]
    secRow = [[Ycoef(X2(s), j) + Wc[s][j] / z2(s) for j in range(NS + 3)] for s in range(n2)]
    # explicitness (secRow_supp) and weights_supp, checked a few columns beyond the last stage
    for s in range(n2):
        assert all(secRow[s][j] == 0 for j in range(sStage(s), NS + 3)), ("secRow_supp fails", s)
    wts = [Ycoef(1, j) + ang(Fpi[j]) + sum((G[s][j] for s in range(n2)), Fr(0)) for j in range(NS + 3)]
    assert all(wts[j] == 0 for j in range(NS, NS + 3)), "weights_supp fails"

    def tab(i, j):
        if i < s0:
            return a0[i][j] if j < s0 else Fr(0)
        if i < s0 + n:
            return peval(bp[j], xs[i - s0 + 1]) if j < s0 else Fr(0)  # gN_predRow
        return secRow[i - s0 - n][j]
    A = [[tab(i, j) if j < i else Fr(0) for j in range(NS)] for i in range(NS)]  # RK.ofTab
    return dict(n=n, e=e, s0=s0, n2=n2, NS=NS, A=A, b=wts[:NS])


def construction_count(p):
    """`construction(p)` of figures/stage_bounds.py (imported, not copied)."""
    sys.path.insert(0, os.path.join(REPO, "figures"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.savefig = lambda *a, **k: None
    import contextlib
    import io
    with contextlib.redirect_stdout(io.StringIO()):
        import stage_bounds
    return stage_bounds.construction(p)


def result_line(r):
    lines = [ln for ln in r.stdout.splitlines() if ln.startswith("[")]
    return lines[-1][:150] if lines else r.stderr[-200:]


def main():
    out = sys.argv[1]
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    os.makedirs(out, exist_ok=True)
    rng = random.Random(seed)
    for p in (3, 4, 5, 6):
        D = build(p, rng)
        path = os.path.join(out, f"endpoint_p{p}_seed{seed}.txt")
        with open(path, "w") as f:
            f.write(f"# EndData.tab / EndData.weights of lean/RKGen/Endpoint.lean, p = {p}, n = {D['n']}, e = {D['e']}, "
                    f"s0 = {D['s0']}, n2 = {D['n2']}, stages = {D['NS']}; random valid data, seed {seed}\n")
            for i in range(D["NS"]):
                for j in range(i):
                    if D["A"][i][j] != 0:
                        f.write(f"a {i + 1} {j + 1} {D['A'][i][j]}\n")
            for i in range(D["NS"]):
                f.write(f"b {i + 1} {D['b'][i]}\n")
        res = {}
        for P in (p, p + 1):
            r = subprocess.run([sys.executable, SPANCHECK, path, str(P)], capture_output=True, text=True)
            res[P] = (r.returncode, result_line(r))
        # positive control: perturb the last weight-bearing entry a_{NS, 1}
        r = subprocess.run([sys.executable, SPANCHECK, path, str(p), "--perturb", str(D["NS"]), "1", "1/7"],
                           capture_output=True, text=True)
        print(f"p={p}: stages={D['NS']} (s0={D['s0']} + n={D['n']} + n2={D['n2']}), construction(p)={construction_count(p)}")
        print(f"   spancheck P={p}: exit {res[p][0]}: {res[p][1]}")
        print(f"   spancheck P={p + 1}: exit {res[p + 1][0]}: {res[p + 1][1]}")
        print(f"   control (a_{D['NS']},1 + 1/7) P={p}: exit {r.returncode}: {result_line(r)}")


if __name__ == "__main__":
    main()
