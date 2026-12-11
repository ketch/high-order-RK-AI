"""fbuild_lm.py (rk_explicit33): fbuild.py with a version of parts.test_first that does not keep the stage vectors of the
trees of the highest order (only the lower orders are needed as subtrees); same test, about a third of the memory at K = 16.
python3 fbuild_lm.py FIRST.json METHOD [which last mark]"""
import sys; sys.dont_write_bytecode = True
import json
from parts import *
import fbuild
def test_first_lm(S, K, marks):
    n = S.n; A = S.A; N = K + 1; B = [S.row(K, [mpf(1) if i == d else mpf(0) for i in range(K + 1)]) for d in range(K + 1)]; U = {}; g = {}; we = wm = mpf(0); v = [99] * n; cnt = 0
    for k in range(1, N + 1):
        U[k] = []; g[k] = []
        for t in trees(k):
            X = [mpf(1)] * n; ga = mpf(k)
            for a, i in t: X = [x * y for x, y in zip(X, U[a][i])]; ga *= g[a][i]
            cnt += 1
            for d in range(K + 1): we = max(we, abs(dot(B[d], X) - (mpf(k) / ga if d == k - 1 else 0)))
            u = [mp.fsum(r[j] * X[j] for j in range(n) if r[j]) for r in A]
            if k < N: U[k].append(u); g[k].append(ga)
            for s in range(n):
                if v[s] == 99 and abs(u[s] - S.c[s] ** k / ga) > TOL(): v[s] = k
            for x, s in marks: wm = max(wm, abs(u[s] - x ** k / ga))
        print("  order %d done: %d trees so far, defects %s %s" % (k, cnt, mp.nstr(we, 3), mp.nstr(wm, 3)), flush=True)
    print(" TEST first part: %d trees through order %d; dense output defect %s, defect at the marks %s" % (cnt, N, mp.nstr(we, 3), mp.nstr(wm, 3))); print("  valuations of the stage errors (99: more than %d):" % N, v)
    assert we < TOL() and wm < TOL(); return B
if __name__ == "__main__":
    mp.mp.dps = 110; D = json.load(open(sys.argv[1])); S, m = fbuild.build_first(D, sys.argv[2], True, int(sys.argv[3]) if len(sys.argv) > 3 else 0); print("marks", [mp.nstr(x, 12) for x, _ in m], flush=True); test_first_lm(S, D["K"], m)
