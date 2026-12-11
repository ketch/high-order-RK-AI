"""Order of every stored RKN method, two ways (trees, exact or 80 digits; Taylor series on random problems).
Usage: python3 run_orders.py file1 file2 ...
"""
import sys
import mpmath as mp
from fractions import Fraction as Fr
import rknb

mp.mp.dps = 80

def tomp(x):
    return mp.mpf(x.numerator) / x.denominator if isinstance(x, Fr) else mp.mpf(x)

for path in sys.argv[1:]:
    exact = rknb.is_exact_file(path)
    A, c, d, b = rknb.read_method(path, exact=exact)
    s = len(c)
    tol = 0 if exact else mp.mpf(10) ** -20
    res = rknb.tree_residuals(A, c, d, b, 11 if s >= 7 else 9)
    order = 0
    for n in sorted(res):
        rd, rb = res[n]
        if rd <= tol and rb <= tol:
            order = n
        else:
            break
    print(f"== {path}  ({'exact' if exact else '60-digit'}; {s} stages)")
    print("   tree residuals by n (max|d.Phi-gamma| over rho=n, max|b.Phi-gamma| over rho=n-1):")
    print("   " + "; ".join(f"{n}: {mp.nstr(tomp(Fr(rd)) if exact else rd, 2)}, {mp.nstr(tomp(Fr(rb)) if exact else rb, 2)}"
                          for n, (rd, rb) in sorted(res.items()) if n <= order + 1))
    print(f"   TREE ORDER = {order}")
    # linear-problem (caterpillar) order, for information
    resl = rknb.tree_residuals(A, c, d, b, order + 2, linear_only=True)
    lo = 0
    for n in sorted(resl):
        if resl[n][0] <= tol and resl[n][1] <= tol:
            lo = n
        else:
            break
    print(f"   order for linear problems (caterpillar conditions only) = {lo}")
    bhat = [b[i] - d[i] * (1 - c[i]) for i in range(s)]
    rowsum = [sum(A[i][j] for j in range(i)) - c[i] ** 2 / 2 for i in range(s)]
    fm = lambda v: [mp.nstr(tomp(x) if exact else x, 6) for x in v]
    print(f"   c = {fm(c)}")
    print(f"   max|bbar - b(1-c)| = {mp.nstr(max(abs(tomp(x) if exact else x) for x in bhat), 3)};"
          f"  max|abar 1 - c^2/2| = {mp.nstr(max(abs(tomp(x) if exact else x) for x in rowsum), 3)};"
          f"  bbar_s = {fm([b[-1]])[0]}")
    # Taylor check on two random problems
    Am = [[tomp(x) for x in row] for row in A]
    cm, dm, bm = [tomp(x) for x in c], [tomp(x) for x in d], [tomp(x) for x in b]
    N = order + 2
    for seed in (101, 202):
        prob = rknb.Problem(3, 5, seed)
        ey, ev = rknb.taylor_errors(prob, Am, cm, dm, bm, N)
        last_zero = max([q for q in range(N) if all(ey[k] < mp.mpf(10) ** -20 and ev[k] < mp.mpf(10) ** -20
                                                     for k in range(q + 1))] + [-1])
        print(f"   Taylor (problem {seed}): max|coef h^q| of y-error, y'-error for q=0..{N-1}:")
        print("     y : " + " ".join(mp.nstr(x, 2) for x in ey[:N]))
        print("     y': " + " ".join(mp.nstr(x, 2) for x in ev[:N]))
        print(f"     -> local errors vanish through h^{last_zero}: observed order {last_zero}")
    sys.stdout.flush()
