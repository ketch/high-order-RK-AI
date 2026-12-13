"""Degree bounds and coefficient bound for r, u_b, u_c (second check of o14_qi_E, 1.3 (a) and (c)).
Exact integer arithmetic (Python ints).  Usage: python3 bounds.py INPUT_FOLDER

Sylvester determinant with formal degrees m (rows of f: n of them) and n (rows of g: m of them) in v:
every term has weight <= n*A + m*B - m*n*w_v, A = max weight of f, B = max weight of g (proof in NOTES.md).
"""
import sys, math
from fractions import Fraction as Fr
from polys import load, deg, coeff_in

W, D, E, R1, lcD = load(sys.argv[1])
print("terms: W %d, D %d, E %d, R1 %d" % (len(W), len(D), len(E), len(R1)))
for name, P in [("W", W), ("D", D), ("E", E), ("R1", R1)]:
    print("%-2s deg_Y %2d deg_c %2d deg_b %2d  total %3d  max|coef| 2^%.1f" % (
        name, deg(P, 0), deg(P, 1), deg(P, 2), max(sum(e) for e in P), math.log2(max(abs(c) for c in P.values()))))
assert deg(W, 0) == 0 and deg(D, 0) == 3 and deg(E, 0) == 3 and deg(R1, 0) == 18
assert deg(W, 1) == 21 and deg(W, 2) == 21
# lc_Y(D) equals lcD.txt (coefficient of Y^3)
assert coeff_in(D, 0, 3) == lcD, "lc_Y(D) != lcD.txt"
print("lc_Y(D) equals lcD.txt: True")

def wt(P, w):
    return max(sum(Fr(a) * b for a, b in zip(e, w)) for e in P)

def wr(w):          # r = det Syl_Y(D, R1; 3, 18): 18 rows of D, 3 rows of R1
    return 18 * wt(D, w) + 3 * wt(R1, w) - 3 * 18 * w[0]

# deg_c r: minimize over a few weight vectors (wY, 1, 0); deg_b r: (wY, 0, 1)
best_c = min((wr((Fr(k, 2), 1, 0)), Fr(k, 2)) for k in range(-6, 7))
best_b = min((wr((Fr(k, 2), 0, 1)), Fr(k, 2)) for k in range(-6, 7))
print("deg_c r <= %s (best w_Y = %s among multiples of 1/2 in [-3,3])" % best_c)
print("deg_b r <= %s (best w_Y = %s)" % best_b)
dc_r, db_r = int(best_c[0]), int(best_b[0])
assert (dc_r, db_r) == (228, 258)
# u_b = det Syl_c(W, r; 21, 228): 228 rows of W, 21 rows of r. Weight vector (wY, wc, 1), weight of u_b = deg_b.
res_b = []
for a in range(-4, 5):
    for k in range(-4, 5):
        w = (Fr(a, 2), Fr(k, 2), 1)
        res_b.append((228 * wt(W, w) + 21 * wr(w) - 21 * 228 * w[1], w))
best_ub = min(res_b)
print("deg_b u_b <= %s (best weights (Y,c,b) = %s)" % (best_ub[0], tuple(str(x) for x in best_ub[1])))
print("   with (-1,-1,1): %s" % (228 * wt(W, (-1, -1, 1)) + 21 * wr((-1, -1, 1)) + 21 * 228))
# u_c = det Syl_b(W, r; 21, 258): 258 rows of W, 21 rows of r. Weight vector (wY, 1, wb), weight of u_c = deg_c.
res_c = []
for a in range(-4, 5):
    for k in range(-4, 5):
        w = (Fr(a, 2), 1, Fr(k, 2))
        res_c.append((258 * wt(W, w) + 21 * wr(w) - 21 * 258 * w[2], w))
best_uc = min(res_c)
print("deg_c u_c <= %s (best weights (Y,c,b) = %s)" % (best_uc[0], tuple(str(x) for x in best_uc[1])))
print("   with (0,1,0): %s = 258*21 + 21*228" % (258 * wt(W, (0, 1, 0)) + 21 * wr((0, 1, 0))))

# coefficient bound for u_c: |coef| <= ||u_c||_1 <= ||W||_1^258 * ||r||_1^21, ||r||_1 <= ||D||_1^18 ||R1||_1^3
l1 = lambda P: sum(abs(c) for c in P.values())
nW, nD, nR = l1(W), l1(D), l1(R1)
Hr = nD ** 18 * nR ** 3
H = nW ** 258 * Hr ** 21
print("log2 ||W||_1 = %.6f, log2 ||D||_1 = %.6f, log2 ||R1||_1 = %.6f" % (math.log2(nW), math.log2(nD), math.log2(nR)))
log2H = math.log2(H >> (H.bit_length() - 60)) + H.bit_length() - 60
print("H = ||W||_1^258 (||D||_1^18 ||R1||_1^3)^21: bit length %d, log2 H = %.4f" % (H.bit_length(), log2H))
if len(sys.argv) > 2:
    with open(sys.argv[2], "w") as f:
        f.write(hex(H) + "\n")
    print("wrote H (hex) to", sys.argv[2])
