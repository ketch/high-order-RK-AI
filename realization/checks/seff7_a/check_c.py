"""Checker A, part (c): stored (7,7) Newton-chart solutions (seff7/data/newton_s7p7_confluent.sol), my evaluation.

Modes:
  scan  IDX..      : for each entry: residual at the stored point (d fitted), then LM refinement with c_2 free
                     (dps 50, target 1e-40); print c_2 and the node gaps after refinement.
  detail IDX..     : for each entry: (1) refine with c_2 free (dps 90, target 1e-70); (2) refine with c_2 = 0 fixed;
                     (3) singular values of the Jacobian (local dimension, c_2 component of the null space);
                     (4) convert the c_2 = 0 point to a method with one derivative stage and compare its weights
                     (independent recursion) with the Newton-chart weights; (5) residual of the genuine RK methods
                     obtained by putting c_2 = eps (other coordinates of the derivative form fixed), d refitted.
  fixscan IDX c2val.. : refine with c_2 fixed at the given values, starting from entry IDX (dps 40, 60 iterations).
Entries are numbered from 1 in file order.
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from refine import *
import numpy as np

SOL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../effective_order/seff7/data/newton_s7p7_confluent.sol")
s = p = 7
def P(*a): print(*a, flush=True)

def gaps(c):
    pr = sorted((abs(c[i] - c[j]), i + 1, j + 1) for i in range(len(c)) for j in range(i))
    return pr

def nodes_of(x, fixc2):
    z = x[:26] if fixc2 is not None else x[:27]
    c, _, _ = newton_unpack(z, s, mp.mpf(1), mp.mpf(0), c2=fixc2)
    return c

def deriv_form(c, Ah, bh):
    """c_1 = c_2 = 0, c_3..c_7 distinct and nonzero.  Functionals in nodal form:
    b(P) = beta1 P(0) + beta2 P'(0) + sum_{j>=3} b_j P(c_j);  stage i >= 3: alpha_i P(0) + at_i P'(0) + sum a_ij P(c_j)."""
    O, Z = mp.mpf(1), mp.mpf(0)
    def Nk(k, x):
        v = O
        for l in range(k): v *= (x - c[l])
        return v
    def dNk0(k):  # derivative of N_k at 0 with c_1 = c_2 = 0: N_1 = t -> 1, N_0 -> 0, N_k (k>=2) has t^2 -> 0
        return O if k == 1 else Z
    # b
    H = mp.matrix(s, s)
    for k in range(s):
        H[k, 0] = Nk(k, Z); H[k, 1] = dNk0(k)
        for j in range(2, s): H[k, j] = Nk(k, c[j])
    w = mp.lu_solve(H, mp.matrix(bh))
    beta = [w[k] for k in range(s)]
    rows = {}
    for i in range(2, s):         # stage i+1 (0-based i), i+1 >= 3
        # rho_i(N_k) = sum_l Ah[l][k] N_l(c_i), k = 0..i-1 ; unknowns: alpha, at, a_ij (j = 3..i)
        n = i
        Hm = mp.matrix(n, n); rhs = mp.matrix(n, 1)
        for k in range(n):
            Hm[k, 0] = Nk(k, Z); Hm[k, 1] = dNk0(k)
            for jj in range(2, i): Hm[k, jj] = Nk(k, c[jj])
            rhs[k] = mp.fsum(Ah[l][k] * Nk(l, c[i]) for l in range(s))
        # consistency: rho_i(N_k) = 0 for k >= i
        extra = max([abs(mp.fsum(Ah[l][k] * Nk(l, c[i]) for l in range(s))) for k in range(n, s)] + [Z])
        sol = mp.lu_solve(Hm, rhs)
        rows[i] = ([sol[k] for k in range(n)], extra)
    return beta, rows

def deriv_weights(c, beta, rows, trees):
    """Weights of y1 = y0 + h(beta1 f(y0) + beta2 h f'(y0)f(y0) + sum b_j f(Y_j)),
    Y_i = y0 + h(alpha_i f(y0) + at_i h f'(y0) f(y0) + sum_{3<=j<i} a_ij f(Y_j)).
    Stage 'slots': slot 1 = f(y0) (weight 1 on . only), slot 2 = h f'f (weight 1 on [.] only), x_j = f(Y_j)."""
    O, Z = mp.mpf(1), mp.mpf(0)
    APx, al = {}, {}
    for t in trees:
        u0 = O if t == () else Z
        u1 = O if t == ((),) else Z
        x = {i: O for i in range(2, s)}
        for ch in t:
            for i in range(2, s): x[i] *= APx[ch][i]
        APx[t] = {}
        for i in range(2, s):
            co, _ = rows[i]
            APx[t][i] = co[0] * u0 + co[1] * u1 + mp.fsum(co[jj] * x[jj] for jj in range(2, i))
        al[t] = beta[0] * u0 + beta[1] * u1 + mp.fsum(beta[j] * x[j] for j in range(2, s))
    return al

def scan(idxs):
    mp.mp.dps = 50
    sols = read_sol(SOL)
    for k in idxs:
      try:
        hdr, z = sols[k - 1]
        pr = Problem("newton", s, p)
        d0 = pr.init_d(z); x = z + d0
        r0 = max(abs(v) for v in pr.resid(x))
        t0 = time.time()
        x, r, hist = lm(pr, x, mp.mpf(10) ** -40, maxit=25, log=lambda *a: None)
        c = nodes_of(x, None); g = gaps(c)
        P(f"entry {k} ({hdr[13:45]}): stored res {mp.nstr(r0, 3)} -> refined {mp.nstr(max(abs(v) for v in r), 3)} "
          f"in {len(hist)-1} it ({time.time()-t0:.0f}s); c_2 = {mp.nstr(c[1], 3)}; closest pair {g[0][1:]} "
          f"{mp.nstr(g[0][0], 3)}; next {g[1][1:]} {mp.nstr(g[1][0], 3)}; c = {[mp.nstr(v, 4) for v in c]}")
      except Exception as ex:
        P(f"entry {k}: exception {ex!r}")

def detail(idxs):
    mp.mp.dps = 90
    tgt = mp.mpf(10) ** -70
    sols = read_sol(SOL)
    T = all_trees(7)
    for k in idxs:
        hdr, z = sols[k - 1]
        P(f"=== entry {k}: {hdr}")
        pr = Problem("newton", s, p)
        d0 = pr.init_d(z); x = z + d0
        P(f"(0) stored point, d fitted: max|gamma E| = {mp.nstr(max(abs(v) for v in pr.resid(x)), 3)}; stored c_2 = {mp.nstr(z[0], 3)}")
        P("(1) refine, c_2 free")
        x1, r1, _ = lm(pr, x, tgt)
        c = nodes_of(x1, None)
        P(f"    c_2 after refinement: {mp.nstr(c[1], 3)}; nodes {[mp.nstr(v, 6) for v in c]}")
        P("(2) refine, c_2 = 0 fixed (start: stored point with c_2 dropped)")
        pr0 = Problem("newton", s, p, fixc2=mp.mpf(0))
        x2 = z[1:] + d0
        x2, r2, _ = lm(pr0, x2, tgt)
        res2 = max(abs(v) for v in r2)
        c, Ah, bh = newton_unpack(x2[:26], s, mp.mpf(1), mp.mpf(0), c2=mp.mpf(0))
        P(f"    max|gamma E| = {mp.nstr(res2, 3)}; max|z| = {mp.nstr(max(abs(v) for v in x2[:26]), 4)}; "
          f"max|d| = {mp.nstr(max(abs(v) for v in x2[26:]), 4)}; node gaps (c_3..c_7 vs 0 and each other): "
          f"{mp.nstr(min(g for g, i, j in gaps(c) if not (i == 2 and j == 1)), 3)}")
        P("    nodes c = " + " ".join(mp.nstr(v, 12) for v in c))
        # (3) local structure
        (U, S, Vh), Jn = svals(pr, x2[:0] + [mp.mpf(0)] + x2)   # Jacobian in the full chart (c_2 free) at c_2 = 0
        S = np.sort(S)
        rk = int(np.sum(S > 1e-9 * S[-1]))
        null = Vh[rk:, :]
        P(f"(3) full chart Jacobian {Jn.shape}: smallest singular values {['%.1e' % v for v in S[:8]]}; "
          f"rank {rk}, nullity {Jn.shape[1] - rk}; |c_2 component of null space| = "
          f"{np.linalg.norm(null[:, 0]) if null.shape[0] else 0:.2e}")
        # (4) derivative form
        beta, rows = deriv_form(c, Ah, bh)
        alN = newton_weights(c, Ah, bh, T, mp.mpf(1), mp.mpf(0))
        alD = deriv_weights(c, beta, rows, T)
        dif = max(abs(alN[t] - alD[t]) for t in T)
        P(f"(4) derivative form: max |alpha_Newton - alpha_derivative-method| over 85 trees = {mp.nstr(dif, 3)}; "
          f"consistency (explicitness) defect {mp.nstr(max(e for _, e in rows.values()), 3)}")
        P(f"    beta1 = {mp.nstr(beta[0], 8)}, beta2 (weight of h f'f in y1) = {mp.nstr(beta[1], 8)}, "
          f"b_3..b_7 = {[mp.nstr(v, 6) for v in beta[2:]]}")
        P("    at_i (weight of h f'f in stage i), i = 3..7: " + " ".join(mp.nstr(rows[i][0][1], 6) for i in range(2, s)))
        P("    row sums alpha_i + sum a_ij - c_i (should be 0): " +
          " ".join(mp.nstr(rows[i][0][0] + mp.fsum(rows[i][0][2:]) - c[i], 3) for i in range(2, s)))
        # tall-tree weight (stability function) and its value
        tall = ()
        for _ in range(6): tall = (tall,)
        P(f"    tall tree of order 7: alpha = {mp.nstr(alN[tall], 10)}, 1/7! = {mp.nstr(mp.mpf(1)/5040, 10)}")
        # (5) genuine RK methods with c_2 = eps
        P("(5) RK methods with c_2 = eps: a_21 = eps, a_i2 = at_i/eps, a_i1 = alpha_i - at_i/eps, b_2 = beta2/eps, "
          "b_1 = beta1 - beta2/eps (other entries fixed); d refitted (order-by-order LS, then 8 LM steps on d only)")
        for eps in ["1e-2", "1e-3", "1e-4", "1e-6", "1e-8"]:
            e = mp.mpf(eps)
            A = [[mp.mpf(0)] * s for _ in range(s)]; b = [mp.mpf(0)] * s
            A[1][0] = e
            for i in range(2, s):
                co, _ = rows[i]
                A[i][1] = co[1] / e; A[i][0] = co[0] - co[1] / e
                for jj in range(2, i): A[i][jj] = co[jj]
            b[0] = beta[0] - beta[1] / e; b[1] = beta[1] / e
            for j in range(2, s): b[j] = beta[j]
            al = rk_weights(A, b, T, mp.mpf(1), mp.mpf(0))
            dif = max(abs(al[t] - alN[t]) for t in T)
            zab = [A[i][j] for i in range(1, s) for j in range(i)] + b[1:]
            pab = Problem("ab", s, p)
            dd = pab.init_d(zab)
            # LM on d only
            class Donly:
                def resid(self_, dv): return pab.resid(zab + dv)
            dd, rr, _ = lm(Donly(), dd, mp.mpf(10) ** -60, maxit=8, log=lambda *a: None)
            P(f"    eps {eps}: max|alpha_RK - alpha_confluent| = {mp.nstr(dif, 3)}; min over d of max|gamma E| ~ "
              f"{mp.nstr(max(abs(v) for v in rr), 3)}; max|A,b| = {mp.nstr(max(abs(v) for v in zab), 3)}")

def fixscan(idx, vals):
    mp.mp.dps = 40
    sols = read_sol(SOL)
    hdr, z = sols[idx - 1]
    for v in vals:
        pr = Problem("newton", s, p, fixc2=mp.mpf(v))
        d0 = pr.init_d(z[1:]); x = z[1:] + d0
        x, r, hist = lm(pr, x, mp.mpf(10) ** -30, maxit=60, log=lambda *a: None)
        c = nodes_of(x, mp.mpf(v)); g = gaps(c)
        P(f"entry {idx} c_2 fixed {v}: max|gamma E| {mp.nstr(max(abs(q) for q in r), 3)} after {len(hist)-1} it; "
          f"closest pair {g[0][1:]} {mp.nstr(g[0][0], 3)}; c = {[mp.nstr(q, 5) for q in c]}; "
          f"max|z| {mp.nstr(max(abs(q) for q in x[:26]), 3)}")

def control66(nmax):
    """Positive control: (6,6) Newton-chart solutions with distinct nodes (seff7/data/newton_s6p6.sol)."""
    mp.mp.dps = 50
    fn = SOL.replace("newton_s7p7_confluent.sol", "newton_s6p6.sol")
    sols = read_sol(fn); k = 0
    T6 = all_trees(6)
    for hdr, z in sols:
        if float(hdr.split()[-1]) < 1e-6: continue
        k += 1
        if k > nmax: break
        pr = Problem("newton", 6, 6)
        x = z + pr.init_d(z)
        x, r, hist = lm(pr, x, mp.mpf(10) ** -40, maxit=25, log=lambda *a: None)
        c, Ah, bh = newton_unpack(x[:20], 6, mp.mpf(1), mp.mpf(0))
        g = gaps(c)
        # convert to (A, b) and evaluate in the (A, b) chart with the same d
        G = mp.matrix(6, 6)
        for i in range(6):
            for kk in range(6):
                v = mp.mpf(1)
                for l in range(kk): v *= (c[i] - c[l])
                G[i, kk] = v
        Am = G * mp.matrix(Ah) * G ** -1
        bm = (mp.matrix([bh]) * G ** -1)
        zab = [Am[i, j] for i in range(1, 6) for j in range(i)] + [bm[0, j] for j in range(1, 6)]
        pab = Problem("ab", 6, 6)
        rab = pab.resid(zab + x[20:])
        P(f"(6,6) {hdr[2:40]}: refined max|gamma E| {mp.nstr(max(abs(v) for v in r), 3)}; c_2 = {mp.nstr(c[1], 5)}; "
          f"min gap {mp.nstr(g[0][0], 3)}; same point as an (A, b) method: max|gamma E| {mp.nstr(max(abs(v) for v in rab), 3)}, "
          f"max|A,b| {mp.nstr(max(abs(v) for v in zab), 3)}, upper part of A {mp.nstr(max(abs(Am[i, j]) for i in range(6) for j in range(i, 6)), 3)}")

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "scan": scan([int(a) for a in sys.argv[2:]])
    elif mode == "detail": detail([int(a) for a in sys.argv[2:]])
    elif mode == "control66": control66(int(sys.argv[2]))
    elif mode == "fixscan": fixscan(int(sys.argv[2]), sys.argv[3:])
