import time, sys, sympy
from finite import *
assert sympy.isprime(PR) and PR < 2**31
table = {1: 1, 2: 2, 3: 4, 4: 14, 5: 21, 6: 52, 7: 58, 8: 76, 9: 101, 10: 113, 12: 200, 16: 323, 20: 522, 26: 792, 30: 1058, 37: 1475, 50: 2441}
pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 10
for p in range(1, pmax+1):
    t = time.time(); K, A, B, m = finite_method(p)
    bad = tree_residuals(K, A, B.sum(0) % PR, p+1)
    bd = tree_residuals(K, A, B, p, dense=True)
    assert m.R.raw <= 201*p**1.5
    print(f"p={p}: {len(A)} stages (preprint: {table.get(p)}), {m.R.raw} calls; failing conditions through order p: "
          f"endpoint {sum(bad[n] for n in range(1, p+1))}, dense {sum(bd.values())}; at order p+1: {bad[p+1]} of {A81[p+1]}; {time.time()-t:.1f}s", flush=True)
    assert all(bad[n] == 0 for n in range(1, p+1)) and not any(bd.values()) and bad[p+1]
