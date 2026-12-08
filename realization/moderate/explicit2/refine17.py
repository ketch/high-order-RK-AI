"""Refine the order 17 candidate (K = 7, e = 7) and print all nodes, including s6. python3 refine17.py candidates_file line [dps]"""
import json
from first import *
f, ln = sys.argv[1], int(sys.argv[2]); mp.mp.dps = int(sys.argv[3]) if len(sys.argv) > 3 else 140
c = json.loads(open(f).read().splitlines()[ln - 1]); e, K, I, br = c['e'], c['K'], c['I'], c['br']; assert (e, K) == (7, 7)
w, _ = refine_first(7, '0.1104647658', '0.6183639901', '0.0474009575'); print("first part x1,x2,s,h1,h2", [mp.nstr(x, 20) for x in w])
mk = [w[0], w[1]]; q = seedU(SEED[e], e - 3)[0]; U0 = seedU(SEED[e], e); assert len(U0) == 7
v, _ = start(c, e, I, br, q, marks=mk); fun = lambda u: residual(u, e, I, mk, br, q, U0)
print("start", [mp.nstr(x, 5) for x in fun(v)]); v = newton(fun, v); r, P, T1, T2, T3, s6 = residual(v, e, I, mk, br, q, U0, True)
print("a,d", mp.nstr(P.a, 12), mp.nstr(P.d, 12)); print("chain", [mp.nstr(x, 12) for x in P.x]); print("s1..s6", [mp.nstr(x, 12) for x in P.s + [s6]])
print("h,zeta,c0,c1", [mp.nstr(x, 12) for x in (P.h, P.zeta, P.c0, P.c1)]); print("marks", [mp.nstr(x, 12) for x in P.marks])
N = [('0', mpf(0)), ('1', mpf(1))] + [('x%d' % (i + 1), x) for i, x in enumerate(P.x)] + [('s%d' % (i + 1), x) for i, x in enumerate(P.s + [s6])]
D = sorted((abs(a[1] - b[1]), a[0], b[0]) for i, a in enumerate(N) for b in N[:i]); print("smallest distances", [(mp.nstr(x, 4), a, b) for x, a, b in D[:5]])
D = sorted((abs(1 - P.d * a[1] - m), a[0], mp.nstr(m, 6)) for a in N for m in P.marks); print("distance of 1-d*node to marks", [(mp.nstr(x, 4), a, b) for x, a, b in D[:5]])
json.dump(dict(e=e, K=K, I=I, br=br, source=f.split('/')[-1], line=ln, dps=mp.mp.dps, first=[mp.nstr(x, 120) for x in w], v=[mp.nstr(x, 120) for x in v]), open('data/refined17_%d.json' % ln, 'w'), indent=0)
