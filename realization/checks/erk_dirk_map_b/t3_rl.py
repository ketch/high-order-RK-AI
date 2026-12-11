"""Task 3: Riemann-Liouville fits of the rows of stages 4, 5 (and n-1) at both ends.
For stage m with combined order k (m not a pivot of F_k): rows r on stages 2..m orthogonal to F_k; moments
mu_j = r D^j z (j = 1..k); fit mu_j / mu_(j+1) = (j+1+al) / (xi (j+1)) = u + v/(j+1) by least squares
(xi = 1/u, al = v/u); report the largest relative misfit, and xi - (c_m + al a_mm).
Usage: python3 t3_rl.py"""
import sys, os
import mpmath as mp
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import rkb

mp.mp.dps = 150
TOL = mp.mpf(10) ** -40


def row_fit(A, D, z, P, co, m):
    n = len(z)
    k = co[m - 1]
    Fb = P["F"][k]
    assert all(abs(f[0]) < mp.mpf(10) ** -60 for f in Fb), "F_k does not vanish at stage 1"
    # orthonormal basis of the restrictions of F_k to stages 2..m (0-based 1..m-1)
    W = []
    rkb.pivoted_gs(W, [np.array(f[1:m], dtype=object) for f in Fb], TOL)
    basisW = list(W)
    eye = []
    for i in range(m - 1):
        e = np.array([mp.mpf(0)] * (m - 1), dtype=object)
        e[i] = mp.mpf(1)
        eye.append(e)
    tmp = list(basisW)
    new, amin, rmax = rkb.pivoted_gs(tmp, eye, mp.mpf(10) ** -30)
    dimrow = len(new)
    if dimrow != 1:
        return dict(k=k, dimrow=dimrow)
    r = new[0]
    last = r[-1]
    Dz = [np.array(z, dtype=object)]
    for j in range(k):
        Dz.append(D * Dz[-1])
    mu = [rkb.dot(r, Dz[j][1:m]) for j in range(k + 1)]   # mu[0] unused
    ys = [(mu[j] / mu[j + 1], mp.mpf(1) / (j + 1)) for j in range(1, k)]
    # least squares y = u + v x
    M = mp.matrix([[1, x] for _, x in ys])
    Y = mp.matrix([y for y, _ in ys])
    sol = mp.lu_solve(M.T * M, M.T * Y)
    u, v = sol[0], sol[1]
    mis = max(abs(y - u - v * x) / abs(y) for y, x in ys)
    xi, al = 1 / u, v / u
    return dict(k=k, dimrow=1, last=last, xi=xi, al=al, mis=mis, nchk=len(ys) - 2,
                lemR=xi - (D[m - 1] + al * A[m - 1, m - 1]))


def run(name, A, b):
    n = len(b)
    print("== %s (n = %d)" % (name, n))
    out = {}
    for side, tri in (("left", rkb.left_triple), ("right", rkb.right_triple)):
        Ar, Dr, zr = tri(A, b)
        P = rkb.profile(Ar, Dr, zr, 8, TOL)
        co = rkb.combined_orders(P["piv"], n)
        res = {}
        for m in (4, 5):
            f = row_fit(Ar, Dr, zr, P, co, m)
            res[m] = f
            if f["dimrow"] != 1:
                print("  %s stage %d: k = %d, rows orthogonal to F_k on 2..m: dim %d (not unique)" % (side, m, f["k"], f["dimrow"]))
                continue
            print("  %s stage %d: k = %d, a_mm = %s, c_m = %s | I^al_xi with al = %s, xi = %s; checks %d, max rel. misfit %s; xi - (c_m + al a_mm) = %s" % (
                side, m, f["k"], mp.nstr(Ar[m - 1, m - 1], 6), mp.nstr(Dr[m - 1], 10), mp.nstr(f["al"], 8), mp.nstr(f["xi"], 10),
                f["nchk"], rkb.fmt(f["mis"]), rkb.fmt(f["lemR"])))
        if res[4]["dimrow"] == 1 and res[5]["dimrow"] == 1:
            al5, xi5 = res[5]["al"], res[5]["xi"]
            print("  %s: al(4) - al(5) - 1 = %s; xi(4) - xi(5) = %s; c_4 + (al5+1) a_44 - c_5 = %s; a_55 = %s; xi5 - c_5 = %s" % (
                side, rkb.fmt(res[4]["al"] - al5 - 1), rkb.fmt(res[4]["xi"] - xi5),
                rkb.fmt(Dr[3] + (al5 + 1) * Ar[3, 3] - Dr[4]), mp.nstr(Ar[4, 4], 5), rkb.fmt(xi5 - Dr[4])))
        out[side] = res
    sys.stdout.flush()
    return out


def main():
    A, b, *_ = rkb.zhang_exact()
    run("Zhang DIRK (10,11), exact export at 150 digits", A, b)
    for key in ["d14f", "d14s", "d15f", "d16f", "d16s", "d17", "d18f", "d19"]:
        run(key + " " + str(rkb.DIRK[key].relative_to(rkb.ROOT)), *rkb.read_method(rkb.DIRK[key]))
    for key in ["e12s", "e14s", "e16"]:
        run(key + " (ERK control) " + str(rkb.ERK[key].relative_to(rkb.ROOT)), *rkb.read_method(rkb.ERK[key]))


if __name__ == "__main__":
    main()
