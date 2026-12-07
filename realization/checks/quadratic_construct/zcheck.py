"""(1) For generic h1, h2 and generic extensions: z_s = 0 after joining exactly for the stages with unit column in F_{e'}.
(2) h1 -> 0: z_s -> X^(-e-1) y_s(t^(e+1)), X = node of s.  z_s(h) prod_v (X - h c_v) is interpolated as a polynomial in h.
(3) Two joined Euler extrapolations.  (4) counts N1 and lower bounds."""
import random
from core import *; from systems import SEQ; from pipeline import build, r, T
rnd = random.Random(4)
for e, e2 in ((2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (3, 8), (8, 9)):
    S1 = build_seq(SEQ[str(e)], e, rnd).full(); S2 = build_seq(SEQ[str(e2)], e2, rnd).full(); n2 = len(S2)
    z = join(S1, e, S2, e2, rnd)[3]; zz = sorted(int(n2 - 1 - (i - len(S1))) for i in np.flatnonzero(z == 0)); u = zero_units(S2, e2)
    print(f"(1) e={e}, e'={e2}: zeros of z at {zz}, unit columns in F: {u}"); assert zz == u
for k, k2 in ((2, 2), (3, 2), (3, 3), (4, 3)):
    A1 = build(k, True, 1).full(); A2 = build(k2, True, 2).full(); n1, n2 = len(A1), len(A2); c1 = A1.sum(1) % P; h2 = 12345; D = n1 + 1
    hs = list(range(1, D + 3)); vals = []
    for h in hs:
        _, _, c, z = join(A1, k, A2, k2, rnd, False, h, h2); row = []
        for s in range(n1, n1 + n2):
            pr = int(z[s])
            for v in c1: pr = pr * (int(c[s]) - h * int(v)) % P
            row.append(pr)
        vals.append(row)
    Bt = coef_rows(A2 * h2 % P, k2, rnd, False); from math import factorial as F
    def interp(pts, x):
        out = []
        for s in range(n2):
            t = 0
            for i, hi in enumerate(pts):
                w = vals[i][s]
                for j, hj in enumerate(pts):
                    if j != i: w = w * (x - hj) % P * inv(hi - hj) % P
                t = (t + w) % P
            out.append(t)
        return out
    assert interp(hs[:-1], hs[-1]) == vals[-1]           # it is a polynomial of degree <= D
    at0 = interp(hs, 0)
    for s in range(n2):
        X = int(c[n1 + s]); y = sum(F(d) * F(k + 1) * inv(F(d + k + 2)) * int(Bt[d][n2 - 1 - s]) for d in range(k2 + 1)) % P
        assert at0[s] == pow(X, n1 - k - 1, P) * y % P
    print(f"(2) pipelines k={k},{k2}: limit formula holds at all {n2} stages")
for q in range(2, 8):
    k = q - 1; A = [[0]]; first = True; rows = [[]]
    for m in range(2, k + 2):                              # chain with step 1/m, stages 0,..,(m-1)/m, first stage shared
        prev = []
        for j in range(1, m):
            rw = {0: inv(m)}; rw.update({p_: inv(m) for p_ in prev}); rows.append(rw); prev.append(len(rows) - 1)
    n = len(rows); A = np.zeros((n, n), np.int64)
    for i, rw in enumerate(rows):
        if rw:
            for j, x in rw.items(): A[i, j] = x
    pr = profile(A, k + 1); assert all(o for _, o in pr[:k + 1]) and pr[k][0] == n == 1 + k * (k + 1) // 2
    A2, b2, info = join_repaired(A, k, A, k, rnd); p = 2 * q; assert order(A2, b2, p + 1) == p and len(A2) * 4 == p * p - 2 * p + 8
    print(f"(3) Euler, e=e'={k}: {len(A2)} stages = (p^2-2p+8)/4, order exactly {p}; {info}")
N1 = lambda k: 1 + sum(r(i) for i in range(1, k + 1)) + T(r(k) - 1) if k else 1
D = [1]
for k in range(1, 1800):                                   # dimension sequence: +R, then +(R+1) between T(R-1) and T(R)
    R = r(k); D.append(D[-1] + (R if k == T(R - 1) + 1 else R + 1))
assert D[1] == 2 and all(D[T(R)] == N1(T(R)) for R in range(1, 60))
print("(4) N1(k), k=1..10:", [N1(k) for k in range(1, 11)], "dimension sequence", D[1:11], "N1/k^1.5 at k=T(1000):", (1 + 1000 * 1001 * 2001 / 6 + 1000 * 999 / 2) / (1000 * 1001 / 2) ** 1.5)
N = [1]; cum = 1
for k in range(1, 2700): cum += r(k); N.append(cum + T(r(k) - 1))
for p in (100, 200, 1000, 5000): v = min(N[e] + N[p - 2 - e] for e in range(max(0, p // 2 - 150), p // 2)); print("    p", p, "two pipelines, count N1:", v, "ratio %.4f" % (v / p ** 1.5))
from table import pairs
low = {4: 4, 5: 6, 6: 7, 7: 9, 8: 11, 9: 13, 10: 15, 11: 17, 13: 22}
for p, (n, e, e2) in pairs.items():
    lb = low.get(p, 5 * (p // 2) - (8 if p % 2 else 11)); q = p // 2; lb = max(lb, 2 / 3 * max(q - 3, 0) ** 1.5 - q / 2 if q >= 3 else 0); assert n >= lb, (p, n, lb)
print("(4) no entry of the table (p = 4..60) is below the lower bounds of stage_bounds.md"); assert pairs[40][0] >= 94
