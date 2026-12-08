"""Refine a candidate for K = 7 or 8, any e: marks of the first part with all digits, then the equations of the second part.
python3 refine.py candidates_file line out.json [dps]"""
import json
from first import *

def third_mark(w, q0, near):
    """K = 8: the third mark is a zero of J u, u the last element of U(8)"""
    K = 8; x1, x2, s, h1, h2 = w; n = K + 1
    L = seed_functionals(QSEED[K], K) + [I_(x2, n), I_(x1, n), E_(x1, n), E_(x2, n)]      # T and I_x1, E_x1 give I_x2
    U = null(L, n); assert len(U) == 1; g = J(U[0]); f = lambda x: app(E_(x, n + 1), g); return mp.findroot(f, mpf(near), tol=mpf(10) ** (-mp.mp.dps + 20))

def marks_hp(K, mk, verbose=False):
    """mk: approximate marks x1, x2, (x3) divided by a"""
    q = seedU(QSEED[K], K - 2)[0]; x1 = mpf(mk[0]); s = app(E_(x1, 20), J(J([mpf(0)] + q))) / app(E_(x1, 20), J(J(q))); w, _ = refine_first(K, mk[0], mk[1], s, verbose)
    assert abs(w[0] - x1) < 1e-8 and abs(w[1] - mpf(mk[1])) < 1e-8
    return w, [w[0], w[1]] + ([third_mark(w, q, mk[2])] if K == 8 else [])

def report(P, s6):
    print("a,d", mp.nstr(P.a, 12), mp.nstr(P.d, 12)); print("chain", [mp.nstr(x, 12) for x in P.x]); print("s1..s6", [mp.nstr(x, 12) for x in P.s + [s6]])
    print("h,zeta,c0,c1", [mp.nstr(x, 12) for x in (P.h, P.zeta, P.c0, P.c1)]); print("marks", [mp.nstr(x, 12) for x in P.marks])
    N = [('0', mpf(0)), ('1', mpf(1))] + [('x%d' % (i + 1), x) for i, x in enumerate(P.x)] + [('s%d' % (i + 1), x) for i, x in enumerate(P.s + [s6])]
    D = sorted((abs(a[1] - b[1]), a[0], b[0]) for i, a in enumerate(N) for b in N[:i]); print("smallest distances", [(mp.nstr(x, 4), a, b) for x, a, b in D[:5]])
    D = sorted((abs(1 - P.d * a[1] - m), a[0], mp.nstr(m, 6)) for a in N for m in P.marks); print("distance of 1-d*node to marks", [(mp.nstr(x, 4), a, b) for x, a, b in D[:5]])

if __name__ == '__main__':
    f, ln, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]; mp.mp.dps = int(sys.argv[4]) if len(sys.argv) > 4 else 140
    c = json.loads(open(f).read().splitlines()[ln - 1]); e, K, I, br = c['e'], c['K'], c['I'], c['br']; assert K in (7, 8)
    w, mk = marks_hp(K, c['mk']); print("first part x1,x2,s,h1,h2", [mp.nstr(x, 20) for x in w], "marks", [mp.nstr(x, 20) for x in mk])
    q = seedU(SEED[e], e - 3)[0]; U0 = seedU(SEED[e], e); assert len(U0) == 7
    v, _ = start(c, e, I, br, q, marks=mk); fun = lambda u: residual(u, e, I, mk, br, q, U0); v = newton(fun, v); r, P, T1, T2, T3, s6 = residual(v, e, I, mk, br, q, U0, True); report(P, s6)
    json.dump(dict(e=e, K=K, I=I, br=br, source=f.split('/')[-1], line=ln, dps=mp.mp.dps, first=[mp.nstr(x, 120) for x in w], mk=[mp.nstr(x, 120) for x in mk], v=[mp.nstr(x, 120) for x in v]), open(out, 'x'), indent=0)
