"""How do the stage rows act on polynomials?  Explicit vs DIRK [N].

For a stage m that is not a pivot of F_k (k = combined order of m), there is a row r on stages 2..m, ending at m,
orthogonal to F_k (unique up to a factor if the space is one-dimensional). It acts on V_k (polynomials of degree <= k
vanishing at 0) by f -> r f(C) 1, so its moments are mom_j = r c^j = sum_i r_i c_i^j, j = 1..k.

A Riemann-Liouville integral of order al at the point xi, f -> int_0^xi f(t) (xi-t)^(al-1) dt / Gamma(al), has
mom_(j+1)/mom_j = xi (j+1)/(j+1+al): al = 0 is the value f(xi), al = 1 the integral over [0, xi], al = 2 the double
integral; al = -1 the derivative at xi (up to the factor). In explicit methods the rows near the start act as such
functionals with integer al (short_proofs.tex, Lemma "Opening"; FINDINGS 49). This program fits (xi, al) to the ratios
of consecutive moments by least squares (two unknowns, k-1 ratios) and prints the residual of the fit.

Usage (repository root): python3 realization/erk_dirk_map/rows.py NAME   (NAME from profiles.FILES or 'zhang10')
"""
import sys
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT / "figures" / "structure"))
sys.path.insert(0, str(HERE))
import rkstruct as R  # noqa: E402
import profiles as P  # noqa: E402

mp.mp.dps = 60
FILES = {t[0]: t for t in P.FILES}
FILES["zhang10"] = ("zhang10", "realization/erk_dirk_map/methods/zhang_dirk_s11_p10.txt", 11, 10, "DIRK", 70)


def tomp(x):
    return mp.mpf(int(x)) / mp.mpf(2) ** R.BITS


def fit(mom, kmax):
    """Least-squares fit of mom_(j+1)/mom_j = xi (j+1)/(j+1+al), j = 1..kmax-1, written as
    mom_(j+1) (j+1+al) = xi (j+1) mom_j: linear in (al, xi) after moving terms."""
    rows, rhs = [], []
    for j in range(1, kmax):
        rows.append([mom[j + 1], -(j + 1) * mom[j]])
        rhs.append(-(j + 1) * mom[j + 1])
    if len(rows) < 2:
        return None
    M = mp.matrix(rows)
    v = mp.matrix(rhs)
    sol = mp.lu_solve(M.T * M, M.T * v)
    al, xi = sol[0], sol[1]
    res = max(abs(sum(M[i, k] * sol[k] for k in range(2)) - v[i]) for i in range(len(rows)))
    scale = max(abs(x) for x in rhs)
    return al, xi, res / scale


def scan(A, cfix, z, p, digits, label, quiet=False):
    """Rows ending at each stage, for the tableau (A, C, z) with the column z of polynomial 1 (z = 1, or the reflected
    weights). Prints the fit (al, xi) and the test xi = c_m + al a_mm. Returns {stage: (order, al, xi, residual)}."""
    out_all = {}
    if quiet:
        print_ = lambda *a, **k: None
    else:
        print_ = print
    s = len(cfix)
    F, E, Fb, g = R.defect_spaces(A, cfix, z, p, digits)
    comb = R.combined_orders(F, s)
    c = [tomp(x) for x in cfix]
    zz = [tomp(x) for x in z]
    diag = [tomp(A[i, i]) for i in range(s)]
    print_(label)
    for m in range(1, s):  # 0-based stage index m, stage number m+1
        k = comb[m]
        if k == R.INF or k < 2 or k >= len(Fb):
            continue
        B = Fb[k]
        cols = B.shape[1]
        Mt = mp.matrix(cols, m)
        for a in range(cols):
            for i in range(m):
                Mt[a, i] = tomp(B[i + 1, a])
        G = Mt.T * Mt
        ev, Q = mp.eigsy(G)
        top = max(abs(ev[i]) for i in range(m))
        null = [Q.column(i) for i in range(m) if abs(ev[i]) < mp.mpf(10) ** -40 * max(1, top)]
        if len(null) != 1:
            print_(f"  stage {m + 1}: order {k}, {len(null)} rows ending here or earlier; skipped")
            continue
        r = null[0]
        if abs(r[m - 1]) < mp.mpf(10) ** -20:
            print_(f"  stage {m + 1}: order {k}: the row does not end at this stage; skipped")
            continue
        mom = {j: sum(r[i] * c[i + 1] ** j * zz[i + 1] for i in range(m)) for j in range(1, k + 1)}
        out = fit(mom, k)
        if out is None:
            print_(f"  stage {m + 1}: order {k}: too few moments")
            continue
        al, xi, res = out
        nchk = k - 3  # number of ratios beyond the two that any (al, xi) can fit
        print_(f"  stage {m + 1}: order {k} ({nchk} checks), node {mp.nstr(c[m], 8)}, a_mm {mp.nstr(diag[m], 6)}: "
              f"al = {mp.nstr(al, 10)}, xi = {mp.nstr(xi, 10)}, residual {mp.nstr(res, 2)}; "
              f"xi - c_m - al a_mm = {mp.nstr(xi - c[m] - al * diag[m], 3)}")
        out_all[m + 1] = (k, al, xi, res)
    return out_all


def main():
    name = sys.argv[1]
    nm, f, s, p, kind, digits = FILES[name]
    R.METHODS[nm] = (f, s, p, kind, digits, "")
    M = R.Method(nm)
    one = R.zeros(s)
    one.fill(R.ONE)
    scan(M.A, M.c, one, p, digits, f"{name}: {s} stages, order {p}, {kind}; left end (stages numbered from the start)")
    Ar, cr, zr = M.reflected()
    scan(Ar, cr, zr, p, digits, f"{name}: right end (reflected: stage m is stage {s}+1-m of the method, node 1-c)")


if __name__ == "__main__":
    main()
