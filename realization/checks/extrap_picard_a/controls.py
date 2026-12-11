"""Controls for the order checker of check_tableau.py (check A of extrap_picard, 2026-12-11).

positive: classical RK4 (order 4 holds, order 5 fails); Gragg's GBS(2,4,6) built here as an RK
          method (order 6, depth 6); the stored truncated GBS order-9 tableau of
          realization/checks/parallel_conj_a (order 9 holds, 10 fails).
negative: the stored odd-step p = 9 tableau with one b entry changed by 1/10^6; the odd-step
          p = 9 construction with the step numbers 1,3,5,7 extrapolated in h (not h^2) weights.
"""
from fractions import Fraction as F
import check_tableau as C

ROOT = "../../"


def run(name, s, A, b, qmax, expect_order):
    res = C.order_check_int(s, A, b, qmax)
    ok_to = max([q for q in res if all(res[k][1] == 0 for k in range(1, q + 1))], default=0)
    print(f"{name}: conditions hold through order {ok_to}; failing per order:",
          {q: res[q][1] for q in sorted(res)})
    assert ok_to == expect_order, (name, ok_to, expect_order)


# RK4
A = {(2, 1): F(1, 2), (3, 2): F(1, 2), (4, 3): F(1)}
b = {1: F(1, 6), 2: F(1, 3), 3: F(1, 3), 4: F(1, 6)}
run("RK4", 4, A, b, 5, 4)

# GBS(2,4,6): even step numbers, h^2 weights, midpoint chains with Euler start
def gbs(ns, weights_h2=True):
    labels = [("root",)]
    A, b = {}, {1: F(0)}
    m = len(ns)
    pw = 2 if weights_h2 else 1
    M = [[F(1, n ** (pw * j)) for n in ns] + [F(1 if j == 0 else 0)] for j in range(m)]
    for c in range(m):
        piv = next(r for r in range(c, m) if M[r][c] != 0)
        M[c], M[piv] = M[piv], M[c]
        pv = M[c][c]
        M[c] = [v / pv for v in M[c]]
        for r in range(m):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    w = {n: M[k][m] for k, n in enumerate(ns)}
    for n in ns:
        H = F(1, n)
        idx, coef = {0: 1}, {0: {}, 1: {1: H}}
        for k in range(1, n):
            labels.append(("chain", n, k))
            idx[k] = len(labels)
            for j, v in coef[k].items():
                A[(idx[k], j)] = v
            d = dict(coef[k - 1])
            d[idx[k]] = d.get(idx[k], F(0)) + 2 * H
            coef[k + 1] = d
        for j, v in coef[n].items():
            b[j] = b.get(j, F(0)) + w[n] * v
    s = len(labels)
    for i in range(1, s + 1):
        b.setdefault(i, F(0))
    return s, A, b

s, A, b = gbs([2, 4, 6])
run("GBS(2,4,6)", s, A, b, 7, 6)

s, A, b, _ = C.read_tableau(ROOT + "checks/parallel_conj_a/methods/s25_p9_d9_truncgbs246810_exact.txt")
run("truncated GBS order 9 (stored)", s, A, b, 10, 9)

# negative controls
s, A, b, _ = C.read_tableau(ROOT + "parallel/extrap_picard/methods/s21_p9_d9_oddgbs3_5_7_9_exact.txt")
b[5] += F(1, 10 ** 6)
res = C.order_check_int(s, A, b, 9)
print("odd-step p=9 with b_5 + 1e-6: failing per order:", {q: res[q][1] for q in sorted(res)})
assert sum(res[q][1] for q in res) > 0

s, A, b = gbs([1, 3, 5, 7, 9], weights_h2=False)
res = C.order_check_int(s, A, b, 9)
ok_to = max([q for q in res if all(res[k][1] == 0 for k in range(1, q + 1))], default=0)
print("odd-step n = 1..9 with h-extrapolation weights (wrong): holds through order", ok_to)
assert ok_to < 9
# odd-step through the gbs() builder must agree with order 9 (cross-check of builder)
s, A, b = gbs([1, 3, 5, 7, 9])
run("odd-step (1,3,5,7,9) via control builder", s, A, b, 10, 9)
print("CONTROLS OK")
