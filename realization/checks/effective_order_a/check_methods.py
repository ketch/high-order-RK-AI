import sys, time
from effv import *
mp.dps = 100
# usage: check_methods.py file p [cat]
fn, p = sys.argv[1], int(sys.argv[2]); cat = len(sys.argv) > 3
A, b = load(fn)
t0 = time.time()
al, d1, res = effective_order(A, b, p+1, is_cat if cat else None)
print(fn.split('/')[-1], "s=%d" % len(b), "restricted to caterpillars" if cat else "all trees",
      "| |sum b - 1| =", mp.nstr(d1, 3))
for n in sorted(res): print("   order %d: max |gamma*r| = %s" % (n, mp.nstr(res[n], 3)))
ok = all(res[n] < mpf(10)**-60 for n in range(2, p+1)) and d1 < mpf(10)**-60
fail = res[p+1] > mpf(10)**-20
print("   effective order >= %d: %s ; fails at %d: %s ; time %.0fs" % (p, ok, p+1, fail, time.time()-t0))
