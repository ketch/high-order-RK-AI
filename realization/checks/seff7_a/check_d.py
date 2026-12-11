"""Checker A, part (d): complex solutions of the (7,7) system restricted to trees with at most 3 leaves
(seff7/data/complex_L3_s7_candidates.sol; layout of eosearch2.jl tableau_of: 27 real parts, then 27 imaginary parts;
A rows 2..7 cols 1..i-1, then b_2..b_7, b_1 = 1 - sum).  My evaluation (chk_lib.py), (A, b, d) formulation.

  python3 check_d.py control            positive control: stored method s8_p7_eff_p7s8A_1.txt (480-bit), full and leaves<=3
  python3 check_d.py refine IDX dps tgt refine entry IDX, report residual, nodes, Im parts, singular values
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from refine import *
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
SOL = os.path.join(HERE, "../../effective_order/seff7/data/complex_L3_s7_candidates.sol")
METH = os.path.join(HERE, "../../effective_order/methods/s8_p7_eff_p7s8A_1.txt")
def P(*a): print(*a, flush=True)

def control():
    mp.mp.dps = 150
    A = [[mp.mpf(0)] * 8 for _ in range(8)]; b = [mp.mpf(0)] * 8
    for ln in open(METH):
        if ln.startswith("#") or not ln.strip(): continue
        w = ln.split()
        if w[0] == "a": A[int(w[1]) - 1][int(w[2]) - 1] = mp.mpf(w[3])
        elif w[0] == "b": b[int(w[1]) - 1] = mp.mpf(w[2])
    P(f"control: sum b - 1 = {mp.nstr(mp.fsum(b) - 1, 3)}")
    z = [A[i][j] for i in range(1, 8) for j in range(i)] + b[1:]
    for fam in ["all", "leaves3"]:
        pr = Problem("ab", 8, 7, fam=fam)
        d = pr.init_d(z)
        r = pr.resid(z + d)
        P(f"control s8_p7 ({fam}, {len(pr.eqt)} equations, {len(pr.dtr)} d-unknowns): max|gamma E| with d from "
          f"order-by-order least squares = {mp.nstr(max(abs(v) for v in r), 3)}")
    # negative control: perturb one coefficient
    z2 = list(z); z2[5] += mp.mpf("1e-3")
    pr = Problem("ab", 8, 7, fam="all"); d = pr.init_d(z2)
    P(f"negative control (a coefficient changed by 1e-3): {mp.nstr(max(abs(v) for v in pr.resid(z2 + d)), 3)}")

def read_cplx():
    out = []; hdr = None
    for ln in open(SOL):
        if ln.startswith("#"): hdr = ln.strip(); continue
        y = [mp.mpf(v) for v in ln.split()]
        n = len(y) // 2
        out.append((hdr, [mp.mpc(y[k], y[n + k]) for k in range(n)]))
    return out

def refine(idx, dps, tgt):
    mp.mp.dps = dps
    hdr, z = read_cplx()[idx - 1]
    P(f"=== entry {idx}: {hdr}")
    pr = Problem("ab", 7, 7, fam="leaves3", cplx=True)
    nfam = len(pr.F)
    P(f"family leaves<=3: {nfam} trees (per order {[sum(1 for t in pr.F if order(t) == n) for n in range(1, 8)]}); "
      f"unknowns {pr.nm} (A, b_2..b_7) + {len(pr.dtr)} (d) = {pr.nm + len(pr.dtr)}; equations {len(pr.eqt)} (E(.) = 0 by b_1)")
    d0 = pr.init_d(z); x = z + d0
    P(f"stored point, d fitted: max|gamma E| = {mp.nstr(max(abs(v) for v in pr.resid(x)), 3)}")
    x, r, hist = lm(pr, x, mp.mpf(10) ** (-tgt))
    A, b = ab_unpack(x[:27], 7, mp.mpf(0), mp.mpf(1))
    c = [mp.fsum(A[i]) for i in range(7)]
    ab = [A[i][j] for i in range(1, 7) for j in range(i)] + b
    P(f"refined: max|gamma E| = {mp.nstr(max(abs(v) for v in r), 3)}; max|A,b| = {mp.nstr(max(abs(v) for v in ab), 4)}; "
      f"max|Im(A,b)| = {mp.nstr(max(abs(mp.im(v)) for v in ab), 4)}; max|d| = {mp.nstr(max(abs(v) for v in x[27:]), 4)}")
    P("nodes c = " + "  ".join(mp.nstr(v, 6) for v in c))
    mg = min(abs(c[i] - c[j]) for i in range(7) for j in range(i))
    P(f"min node gap = {mp.nstr(mg, 4)}")
    P("b = " + "  ".join(mp.nstr(v, 5) for v in b))
    P(f"max |Im(z) - Im(stored)| ... distance refined - stored: {mp.nstr(max(abs(x[k] - z[k]) for k in range(27)), 3)}")
    (U, S, Vh), Jn = svals(pr, x)
    P(f"complex Jacobian {Jn.shape}: largest sv {S[0]:.3e}; smallest 6: {['%.2e' % v for v in sorted(S)[:6]]}")
    # same with unscaled equations (E instead of gamma E) and a rescaled-variables check: rank is formulation-invariant
    P("first 6 coordinates of the refined point (A_21, A_31, A_32, ...):")
    for k in range(6): P("   ", mp.nstr(x[k], 40))
    return x

if __name__ == "__main__":
    if sys.argv[1] == "control": control()
    elif sys.argv[1] == "all":
        for k in range(1, len(read_cplx()) + 1):
            try: refine(k, 30, 25)
            except Exception as e: P(f"entry {k}: exception {e!r}")
    else: refine(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
