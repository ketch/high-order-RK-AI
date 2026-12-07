import sys, time, random
from sympy import isprime
from construct import build_mod, Fp
from verify_mod import analyze
assert isprime(Fp.P)
P = Fp.P
for M in range(1, int(sys.argv[1]) + 1):
    t = time.time(); s = build_mod(M, seed=100 + M); A = [[x.v for x in r] for r in s.normalized()]
    k = M * (M + 1) // 2; n = len(A)
    c, out = analyze(A, P, k + 1)
    assert [int(x) for x in c] == [x.v for x in s.c] and len(set(c.tolist())) == n
    assert all(o["unique"] for o in out[:k + 1]) and not out[k + 1]["unique"]
    assert out[k]["rankX"] == n
    # negative control: one changed entry of A (c recomputed from A)
    rg = random.Random(M); i = rg.randrange(n // 2, n); jj = rg.randrange(0, i)
    A2 = [r[:] for r in A]; A2[i][jj] = (A2[i][jj] + 1) % P
    _, o2 = analyze(A2, P, k); f = next((o["j"] for o in o2 if not o["unique"]), None)
    print(f"M={M} k={k} n={n} 2k={2*k}: unique polynomials through k, not at k+1; dim E_k={n}; nodes distinct;"
          f" one entry changed: first failure at degree {f}; {time.time()-t:.1f}s", flush=True)
