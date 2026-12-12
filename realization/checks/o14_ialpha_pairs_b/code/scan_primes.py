# Checker B: find primes near 10^6 at which F keeps its degree, is squarefree, and has simple F_p-roots.
import sys, time, sympy as sp
sys.path.insert(0, "code")
from place import load_F, scan
Fc = load_F(sys.argv[1])
p = int(sys.argv[2]); count = int(sys.argv[3])
skip = {1000003, 998244353, 2013265921}
done = 0
while done < count:
    p = sp.nextprime(p)
    if p in skip:
        continue
    t0 = time.time()
    ok, gdeg, roots, simple = scan(Fc, p)
    print(f"p = {p}: lc unit {ok}, deg gcd(F,F') = {gdeg}, F_p-roots {roots}, simple {simple}  ({time.time()-t0:.1f} s)", flush=True)
    done += 1
