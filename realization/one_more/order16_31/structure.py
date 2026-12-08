"""structure.py FILE n k0: dimensions of F_2..F_k0 of a stored method (110 digits) and supports, by ranks with gaps."""
import sys
from mpmath import mp, mpf, fdot
mp.dps = 130; fn, n, K = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); A = [[mpf(0)]*n for _ in range(n)]; b = [mpf(0)]*n
for l in open(fn):
    w = l.split()
    if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = mpf(w[3])
    elif w[0] == 'b': b[int(w[1])-1] = mpf(w[2])
c = [sum(r) for r in A]; ap = lambda v: [fdot(A[i][:i], v[:i]) if i else mpf(0) for i in range(n)]
def reduce(basis, v):
    for p, u in basis: f = v[p]; v = [a-f*e for a, e in zip(v, u)] if f else v
    return v
basis = []; new = []; lo = mpf(1); hi = mpf(0)
def insert(v):
    global lo, hi
    s = max(map(abs, v))
    if s == 0: return
    v = reduce(basis, [a/s for a in v]); m = max(map(abs, v))
    if m < mpf(10)**-45: hi = max(hi, m); return
    lo = min(lo, m); p = max(range(n), key=lambda i: abs(v[i])); u = [a/v[p] for a in v]; basis.append((p, u)); new.append(u)
for k in range(2, K+1):
    old = [u for p, u in basis]
    for u in old: insert(ap(u)); insert([a*e for a, e in zip(c, u)])
    insert([a-e**k/k for a, e in zip(ap([e**(k-1) for e in c]), c)])
    Z = [i for i in range(n) if b[i] == 0]; live = [i+1 for i in range(n) if any(abs(u[i]) > mpf(10)**-40 for p, u in basis) and b[i] != 0]
    print('dim F_%d = %d ; stages with weight != 0 where F_%d is not 0:' % (k, len(basis), k), live)
print('zero weights', [i+1 for i in Z], 'smallest accepted', mp.nstr(lo, 3), 'largest rejected', mp.nstr(hi, 3))
