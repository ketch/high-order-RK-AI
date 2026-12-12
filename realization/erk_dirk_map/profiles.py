"""Task 1: dimension profiles d_k = dim F_k, dh_k = dim Fh_k and per-stage orders of explicit (p, s) and DIRK (p+2, s+1) pairs.

Uses the fixed-point linear algebra of figures/structure/rkstruct.py (defect_spaces, own_orders, combined_orders), which was
checked against an independent reader in figures/structure/final/check_structure.py. Nothing is written outside this folder.

Usage (repository root):  python3 realization/erk_dirk_map/profiles.py  > realization/erk_dirk_map/logs/profiles_NEW.log
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(ROOT / "figures" / "structure"))
import rkstruct as R  # noqa: E402

M_ = "realization/"
# (name, file, stages, order, kind, digits)
FILES = [
    ("erk12_smallcoef", M_ + "../search/solutions/s19_p12_realization_smallcoef.txt", 19, 12, "explicit", 100),
    ("erk12_balanced", M_ + "../search/solutions/s19_p12_realization_balanced.txt", 19, 12, "explicit", 100),
    ("dirk14_first", M_ + "dirk/order14_nonlinear/methods/s20_p14_first.txt", 20, 14, "DIRK", 90),
    ("dirk14_second", M_ + "dirk/order14_nonlinear/methods/s20_p14_second.txt", 20, 14, "DIRK", 90),
    ("erk13_first", M_ + "../search/solutions/s22_p13_realization_first.txt", 22, 13, "explicit", 100),
    ("dirk15_first", M_ + "dirk/order15/methods/s23_p15_first.txt", 23, 15, "DIRK", 100),
    ("dirk15_second", M_ + "dirk/order15/methods/s23_p15_second.txt", 23, 15, "DIRK", 100),
    ("erk14_small", M_ + "../search/solutions/s25_p14_realization_small.txt", 25, 14, "explicit", 100),
    ("erk14_first", M_ + "../search/solutions/s25_p14_realization_first.txt", 25, 14, "explicit", 100),
    ("dirk16_first", M_ + "dirk/order16b/methods/s26_p16_first.txt", 26, 16, "DIRK", 100),
    ("dirk16_small", M_ + "dirk/order16b/methods/s26_p16_small.txt", 26, 16, "DIRK", 100),
    ("erk15_cert", M_ + "../search/solutions/s28_p15_realization_first.txt", 28, 15, "explicit", 120),
    ("dirk17_first", M_ + "dirk/order17/methods/s29_p17_first.txt", 29, 17, "DIRK", 100),
    ("erk16_first", M_ + "../search/solutions/s31_p16_realization_first.txt", 31, 16, "explicit", 110),
    ("dirk18_first", M_ + "dirk/order18b/methods/s32_p18_first.txt", 32, 18, "DIRK", 100),
    ("dirk18_second", M_ + "dirk/order18b/methods/s32_p18_second.txt", 32, 18, "DIRK", 100),
    ("dirk18_small", M_ + "dirk/order18b/methods/s32_p18_small.txt", 32, 18, "DIRK", 100),
    ("erk17_first", M_ + "../search/solutions/s35_p17_realization_first.txt", 35, 17, "explicit", 100),
    ("dirk19_first", M_ + "dirk/order20/methods/s36_p19_first.txt", 36, 19, "DIRK", 100),
]


def analyse(name, f, s, p, kind, digits):
    R.METHODS[name] = (f, s, p, kind, digits, "")
    M = R.Method(name)
    one = R.zeros(s)
    one.fill(R.ONE)
    F, E, _, g = R.defect_spaces(M.A, M.c, one, p, digits)
    Fh, Eh, _, gh = R.defect_spaces(*M.reflected(), p, digits)
    lin, gl = R.own_orders(M, words=True)
    comb = R.combined_orders(F, s)            # left end, stage i (0-based)
    combh = R.combined_orders(Fh, s)[::-1]    # right end, reflected back to the original numbering
    diag = [R.flt(M.A[i, i]) for i in range(s)]
    return dict(d=[len(x) for x in F], dh=[len(x) for x in Fh], own=lin[:s], comb=comb, combh=combh,
                gap=(min(x[0] for x in g + gh), max(x[1] for x in g + gh)),
                c1=R.flt(M.c[0]), cn=R.flt(M.c[-1]), a11=diag[0], ann=diag[-1],
                impl=[i + 1 for i in range(s) if abs(diag[i]) > 1e-30])


def main():
    res = {}
    for t in FILES:
        res[t[0]] = r = analyse(*t)
        print(f"{t[0]}: {t[2]} stages, order {t[3]}, smallest pivot / largest rejected {r['gap'][0]:.1e} / {r['gap'][1]:.1e}")
        print("  d  ", r["d"])
        print("  dh ", r["dh"])
        print("  c_1, c_n, a_11, a_nn:", r["c1"], r["cn"], r["a11"], r["ann"], " implicit stages:", r["impl"])
        print("  own order (linear) per stage   ", r["own"])
        print("  combined order, left (F)       ", r["comb"])
        print("  combined order, right (Fh)     ", r["combh"])
    pairs = [("erk12_smallcoef", "dirk14_first"), ("erk12_balanced", "dirk14_second"), ("erk13_first", "dirk15_first"),
             ("erk13_first", "dirk15_second"), ("erk14_small", "dirk16_first"), ("erk14_first", "dirk16_small"),
             ("erk15_cert", "dirk17_first"), ("erk16_first", "dirk18_first"), ("erk16_first", "dirk18_second"),
             ("erk16_first", "dirk18_small"), ("erk17_first", "dirk19_first")]
    print("\nPairs: d_k(ERK) vs d_(k+1)(DIRK), dh likewise; combined orders compared stage by stage")
    for e, dd in pairs:
        E, D = res[e], res[dd]
        dk = [(k, E["d"][k], D["d"][k + 1]) for k in range(len(E["d"])) if k + 1 < len(D["d"]) and E["d"][k] != D["d"][k + 1]]
        dhk = [(k, E["dh"][k], D["dh"][k + 1]) for k in range(len(E["dh"])) if k + 1 < len(D["dh"]) and E["dh"][k] != D["dh"][k + 1]]
        # left end: ERK stage i <-> DIRK stage i (stage 1 is explicit in both); right end: the m-th stage from the end
        sE, sD = len(E["comb"]), len(D["comb"])
        cl = "".join("=" if E["comb"][i] + 1 == D["comb"][i] else ("." if E["comb"][i] == R.INF else "x") for i in range(sE))
        cr = "".join("=" if E["combh"][sE - 1 - m] + 1 == D["combh"][sD - 1 - m] else ("." if E["combh"][sE - 1 - m] == R.INF else "x")
                     for m in range(sE))[::-1]
        print(f"{e} / {dd}: d differs at (k, ERK, DIRK) {dk}; dh differs at {dhk}")
        print(f"   left,  ERK stage i vs DIRK stage i, '=' if j(DIRK) = j(ERK)+1:            {cl}")
        print(f"   right, ERK stage s-m vs DIRK stage s+1-m (aligned at the end):           {cr}")


if __name__ == "__main__":
    main()
