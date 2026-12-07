"""Construction of Theorem 3 over Q, all rooted trees through order p+1 over Q: python3 run_rational.py p [plain]"""
import sys, time
import build as F, verify as V
F.setq()
p = int(sys.argv[1]); proof = len(sys.argv) < 3
t = time.time()
A, c, b, n, e = F.method(p, seed=3, proof=proof)
assert all(type(x) is F.Fraction or x == 0 for x in A.flat)
o, bad = V.tree_order(A, b, p + 1, None, True)
assert o == p and A.shape[0] == F.acount(p, proof)
assert all(A[i, j] == 0 for i in range(len(A)) for j in range(i, len(A)))
dig = max(len(str(x.denominator)) for x in list(A.flat) + list(b) if x != 0)
print("over Q:", "proof" if proof else "plain", "p", p, "stages", len(b), "order", o, "failures at p+1", bad[p + 1], "of", V.NTREES[p + 1],
      "max digits of a denominator", dig, "max |a_ij| %.2e" % max(abs(float(x)) for x in A.flat), "%.1fs" % (time.time() - t), flush=True)
