"""Local dimension of the solution set of the caterpillar conditions near a stored method, by projection [N].

tangent.py gives the dimension of the tangent space at the stored method x0; second.py showed that some stored DIRKs are
singular points (the tangent space is too large). Here: perturb x0 by a random vector of relative size EPS, project back
onto the solution set by Gauss-Newton (normal equations with a tiny shift, mpmath with 60 digits), and compute the rank
of the Jacobian at the new point x1, which is a generic point of a component through x0 (for EPS small enough to stay in
the basin, large enough to leave the singular locus). Several perturbations show the dimensions of the components.
The equations are N random products g(x) = b M_1 .. M_(p-1) 1 - <M_1(J,t) .. M_(p-1)(J,t) 1> (tangent.py), whose
common zeros near x0 are those of all caterpillar conditions (N > number of unknowns, generic combinations).

Usage (repository root): python3 realization/erk_dirk_map/proj.py NAME [keepO] [EPS] [NTRIALS]
"""
import random
import sys
from fractions import Fraction
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tangent as T  # noqa: E402

R = T.R
mp.mp.dps = 60
WRITE = False


def exact_product(co):
    """<M_1(J,t) ... M_L(J,t) 1>, M = al J + be t + ga, exactly."""
    f = {0: Fraction(1)}
    for al, be, ga in reversed(co):
        g = {}
        for k, v in f.items():
            g[k + 1] = g.get(k + 1, 0) + al * v / (k + 1) + be * v
            g[k] = g.get(k, 0) + ga * v
        f = g
    val = sum(v / (k + 1) for k, v in f.items())
    return mp.mpf(val.numerator) / val.denominator


def main():
    name = sys.argv[1]
    keepO = "keepO" in sys.argv[2:]
    rest = [a for a in sys.argv[2:] if a not in ("keepO", "write")]
    eps = mp.mpf(rest[0]) if rest else mp.mpf("1e-6")
    ntr = int(rest[1]) if len(rest) > 1 else 3
    global WRITE
    WRITE = "write" in sys.argv[2:]
    nm, f, s, p, kind, digits = T.FILES[name]
    if name == "rk4":
        nm = "erk4"
    else:
        R.METHODS[nm] = (f, s, p, kind, digits, "")
    M = R.Method(nm)
    idx = T.unknowns(M, kind, keepO)
    nA = len(idx)
    n = nA + s
    tom = lambda z: mp.mpf(int(z)) / mp.mpf(2) ** R.BITS
    x0 = [tom(M.A[i, j]) for (i, j) in idx] + [tom(M.b[i]) for i in range(s)]
    fixed = {}
    if keepO:
        fixed[(s - 1, s - 1)] = mp.mpf(0)
    rng = random.Random(11)
    L = p - 1
    N = n + 30
    cos = [[(rng.randint(-3, 3), rng.randint(-3, 3), rng.randint(1, 4) * rng.choice((-1, 1))) for _ in range(L)]
           for _ in range(N)]
    ex = [exact_product(co) for co in cos]

    def unpack(x):
        A = [[mp.mpf(0)] * s for _ in range(s)]
        for t, (i, j) in enumerate(idx):
            A[i][j] = x[t]
        return A, x[nA:]

    def FJ(x, jac=True):
        A, b = unpack(x)
        c = [sum(A[i]) for i in range(s)]
        Fv, Jm = [], []
        for co, e in zip(cos, ex):
            right = [None] * (L + 1)
            right[L] = [mp.mpf(1)] * s
            for k in range(L - 1, -1, -1):
                al, be, ga = co[k]
                r = right[k + 1]
                right[k] = [al * mp.fsum(A[i][j] * r[j] for j in range(i + 1)) + be * c[i] * r[i] + ga * r[i] for i in range(s)]
            Fv.append(mp.fsum(b[i] * right[0][i] for i in range(s)) - e)
            if not jac:
                continue
            left = [None] * (L + 1)
            left[0] = list(b)
            for k in range(L):
                al, be, ga = co[k]
                u = left[k]
                left[k + 1] = [al * mp.fsum(u[i] * A[i][j] for i in range(j, s)) + be * c[j] * u[j] + ga * u[j] for j in range(s)]
            g = [mp.mpf(0)] * n
            for k in range(L):
                al, be, ga = co[k]
                lk, rk = left[k], right[k + 1]
                for t, (i, j) in enumerate(idx):
                    g[t] += al * lk[i] * rk[j] + be * lk[i] * rk[i]
            for i in range(s):
                g[nA + i] = right[0][i]
            Jm.append(g)
        if keepO:
            Fv.append(c[s - 1] - 1)
            if jac:
                Jm.append([mp.mpf(1) if (i == s - 1) else mp.mpf(0) for (i, j) in idx] + [mp.mpf(0)] * s)
        return Fv, Jm

    F0, _ = FJ(x0, jac=False)
    print(f"{name} keepO={keepO}: unknowns {n}, equations {len(F0)}, |F(x0)| = {mp.nstr(max(abs(v) for v in F0), 3)}", flush=True)
    for trial in range(ntr):
        x = [xi + eps * (1 + abs(xi)) * (2 * rng.random() - 1) for xi in x0]
        for it in range(12):
            Fv, Jm = FJ(x)
            res = max(abs(v) for v in Fv)
            print(f"   trial {trial} it {it}: |F| = {mp.nstr(res, 3)}", flush=True)
            if res < mp.mpf(10) ** -45:
                break
            # row scaling, then normal equations with a tiny shift
            sc = [1 / max(max(abs(v) for v in g), mp.mpf(10) ** -30) for g in Jm]
            Jmat = mp.matrix([[v * w for v in g] for g, w in zip(Jm, sc)])
            rhs = mp.matrix([-v * w for v, w in zip(Fv, sc)])
            G = Jmat.T * Jmat
            for i in range(n):
                G[i, i] += mp.mpf(10) ** -40
            dx = mp.lu_solve(G, Jmat.T * rhs)
            lam = mp.mpf(1)
            while True:  # backtracking on the largest residual
                y = [x[i] + lam * dx[i] for i in range(n)]
                if max(abs(v) for v in FJ(y, jac=False)[0]) < res or lam < mp.mpf(10) ** -3:
                    break
                lam /= 2
            x = y
        Fv, Jm = FJ(x)
        dist = max(abs(x[i] - x0[i]) for i in range(n))
        # rank of the Jacobian at x by the fixed-point echelon form
        V = R.zeros(n, len(Jm))
        for k, g in enumerate(Jm):
            m = max(abs(v) for v in g)
            if m == 0:
                continue
            for i in range(n):
                V[i, k] = int(mp.nint(g[i] / m * mp.mpf(2) ** 200)) << (R.BITS - 200)
        out = []
        for d in (15, 25, 35):
            piv, B, small, large = R.echelon(V, R.ONE // 10 ** d)
            out.append(f"tol 1e-{d}: rank {len(piv)} (pivots {R.flt(small):.1e} / rejected {R.flt(large):.1e})")
        print(f"   trial {trial}: |F(x1)| = {mp.nstr(max(abs(v) for v in Fv), 3)}, |x1 - x0| = {mp.nstr(dist, 3)}; " + "; ".join(out), flush=True)
        if WRITE and max(abs(v) for v in Fv) < mp.mpf(10) ** -40:
            fn = HERE / "methods" / f"near_{name}_{trial}.txt"
            A1, b1 = unpack(x)
            with open(fn, "x") as fh:
                fh.write(f"# point of the solution set of the caterpillar conditions (linear problems, order {p}) near {name}\n")
                fh.write(f"# proj.py, perturbation {mp.nstr(eps, 3)}, trial {trial}; residual of {len(Fv)} random products {mp.nstr(max(abs(v) for v in Fv), 3)}\n")
                for i in range(s):
                    for j in range(i + 1):
                        if A1[i][j] != 0:
                            fh.write(f"a {i + 1} {j + 1} {mp.nstr(A1[i][j], 58)}\n")
                for i in range(s):
                    fh.write(f"b {i + 1} {mp.nstr(b1[i], 58)}\n")


if __name__ == "__main__":
    main()
