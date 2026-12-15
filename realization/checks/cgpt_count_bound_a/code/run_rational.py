"""Over Q: python3 run_rational.py MODE p OUTDIR. Builds the method of order p in MODE over Q, checks all rooted
trees through order p+1 over Q (verify.py), and writes the tableau (lines 'a i j value', 'b i value', 1-based)
to OUTDIR/s{stages}_p{p}_{MODE}_rational.txt for an independent check with spancheck.py."""
import sys, time
import build as F, verify as V, counts as C
F.setq()
mode, p, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
t = time.time()
A, c, b, n, e = F.method(p, seed=3, mode=mode)
assert all(type(x) is F.Fraction or x == 0 for x in A.flat)
N = len(b)
assert all(A[i, j] == 0 for i in range(N) for j in range(i, N))
assert N == F.acount(p, mode) == C.sim_a(p, 'written' if mode == 'proof' else 'tri')
o, bad = V.tree_order(A, b, p + 1, None, True)
assert o == p and bad[p + 1] > 0
dig = max(len(str(x.denominator)) for x in list(A.flat) + list(b) if x != 0)
msg = ("over Q: %s p %d stages %d order %d failures at p+1 %d of %d max digits of a denominator %d max |a_ij| %.2e %.1fs"
       % (mode, p, N, o, bad[p + 1], V.NTREES[p + 1], dig, max(abs(float(x)) for x in A.flat), time.time() - t))
fn = "%s/s%d_p%d_%s_rational.txt" % (out, N, p, mode)
with open(fn, "x") as fh:
    fh.write("# Explicit RK method of classical order %d with %d stages, exact rational entries. Source: construction of\n" % (p, N))
    fh.write("# realization/nonlinear/PROOF.md with the triangular-front refinement (mode %s), built by\n" % mode)
    fh.write("# realization/checks/cgpt_count_bound_a/code/build.py (random seed 3). Residual: exactly 0 for all rooted trees of\n")
    fh.write("# order <= %d (verify.py over Q); %d of %d trees of order %d fail. Not a record method (README: fewer stages known).\n"
             % (p, bad[p + 1], V.NTREES[p + 1], p + 1))
    for i in range(N):
        for j in range(i):
            if A[i, j] != 0:
                fh.write("a %d %d %s\n" % (i + 1, j + 1, A[i, j]))
    for i in range(N):
        fh.write("b %d %s\n" % (i + 1, b[i]))
print(msg, "->", fn.split('/')[-1], flush=True)
