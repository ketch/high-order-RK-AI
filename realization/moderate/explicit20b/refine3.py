"""High precision for a zero of seedq3.py.   python3 refine3.py zeros.jsonl line out.seed [first.json]      out.seed: a i j value, b i value (115 digits), y6 in the header"""
from seedq2 import *
import seedq3
D = json.loads(open(sys.argv[1]).readlines()[int(sys.argv[2])-1]); F1 = sys.argv[4] if len(sys.argv) > 4 else D['first']; F = json.load(open(F1)); mp.mp.dps = 125; ST, df = stages8([mpf(x) for x in F['q']], mpf(F['s']), [mpf(t) for t in F['x']]); print("defects of the first part", [mp.nstr(t, 2) for t in df])
v = [mpf(x) for x in D['v']]; y6 = mpf(D['y6']); tol = mpf(10)**-114; P, N, k, s = basis(v); print("rank", k, "singular values", s[k-1]/s[0], s[k]/s[0]); v = corr(v, P, tol); assert v, "projection"; GP = None
def deriv(v, y6, N, q, ST, h): return np.array([[float((x-y)/h) for x, y in zip(Q(corr([a+h*mpf(float(b)) for a, b in zip(v, N[i])], P, tol) if i < len(N) else v, y6 if i < len(N) else y6+h, ST), q)] for i in range(len(N)+1)]).T
for it in range(40):
    q = Q(v, y6, ST); m = max(map(abs, q)); print("  refine", mp.nstr(m, 3), flush=True)
    if m < mpf(10)**-110: break
    if GP is None: G = deriv(v, y6, N, q, ST, mpf(10)**-30); print("singular values of the quadratic conditions", np.linalg.svd(G)[1]); GP = np.linalg.pinv(G)
    e = mpf(10)**int(mp.floor(mp.log10(m))); st = -GP @ np.array([float(x/e) for x in q]); v = corr([x+e*mpf(float(y)) for x, y in zip(v, st[:-1] @ N)], P, tol); y6 += e*mpf(float(st[-1])); assert v, "projection"
assert m < mpf(10)**-105
with open(sys.argv[3], 'x') as f:
    f.write("# 13-stage method of order 9, live stages 1, 5..13, moved within its family (seedq3.py, refine3.py)\n# y6 %s\n" % mp.nstr(y6, 118))
    for (i, j), x in zip(IDX, v): f.write("a %d %d %s\n" % (i+1, j+1, mp.nstr(x, 118)))
    for i in range(n): f.write("b %d %s\n" % (i+1, mp.nstr(v[NA+i], 118)))
print("WRITTEN")
