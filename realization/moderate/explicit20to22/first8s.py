"""First part with K = 8 from a seed of order 9 (13 stages, stage errors O(h^4) with one profile t at the live stages): 22 stages, marks 0, 1, x1, x2, x3 (times a).  NOTES.md, Section 6.
Stages after the endpoint: S6 (order 6, node y6), S7 (order 7, node s), T (order 8, node s), H1, H2 (order 8), then the marks (order 9).
stages8(D): the functionals from p = (s, phi, x1, x2, x3, h1, h2, h3); build_first8(seed, ST, y6): the system; quad(S): r t^2 for the three rows of order 8."""
import sys; sys.dont_write_bytecode = True
from parts import *
from info import load
def U_(j, k):
    """polynomials of degree <= j killed by E_0, E_1 and the moments 0..k-1 (seed of order 9: k = 9-j)"""
    return null([E_(0, j+1), E_(1, j+1)]+[[mpf(1)/(d+i+1) for d in range(j+1)] for i in range(k)], j+1)
def co(B, f): return solve([[b[i] if i < len(b) else mpf(0) for b in B] for i in range(len(B[0]))], [f[i] if i < len(f) else mpf(0) for i in range(len(B[0]))])[0]
def cmb(c, B): return [mp.fsum(x*b[i] for x, b in zip(c, B)) for i in range(len(B[0]))]
def stages8(q, s, x):
    """q in U(6); s; x = marks. Determines T (from (t-s)U(7), J^2 q), the space M of the three functionals of order 8 by its kernel, H1, H2 and their nodes. Returns the list (order, node, functional on P_j) and the defects"""
    x1, x2, x3, h1, h2, h3 = x; U7, U8 = U_(7, 2), U_(8, 1); n = 12; df = []
    def fun(conds, j): return functional([(E_i, 0) for E_i in []]+conds, j)
    cs = [co(U8, tx(f, s)) for f in U7]+[co(U8, J(J(q)))]; N = null(cs, 6, mpf(10)**-40); assert len(N) == 1, len(N); Tv = N[0]; T = functional([(U8[i], Tv[i]) for i in range(6)], 8)
    M = [I_(x1, 9), lin((1, I_(x2, 9)), (h1, E_(x1, 9))), lin((1, I_(x3, 9)), (h2, E_(x1, 9)), (h3, E_(x2, 9)))]; Mv = [[app(m, u) for u in U8] for m in M]; R = [list(r) for r in Mv]; m0 = max(map(abs, Tv))
    G = mp.matrix(3, 3); rr = mp.matrix(3, 1)
    for i in range(3):
        rr[i] = dot(Mv[i], Tv)
        for k in range(3): G[i, k] = dot(Mv[i], Mv[k])
    ta = mp.lu_solve(G, rr); df.append(max(abs(Tv[k]-mp.fsum(ta[i]*Mv[i][k] for i in range(3)) ) for k in range(6))/m0)
    TJ = [app(T, J(f)) for f in U7]; T0 = [app(T, f+[mpf(0)]) for f in U7]; F = [cmb(c, U7) for c in null([TJ, T0], 4)]; r7 = null([TJ], 4); U7p = [cmb(c, U7) for c in r7]; assert len(F) == 2
    # S6: kills q; S7: kernel U7' in U(7)
    U6 = U_(6, 3); c = co(U6, q); w = cmb([-c[1], c[0]], U6); g6 = functional([(q, 0), (w, 1)], 6); b7 = functional([(f, 0) for f in U7p], 7) if 0 else None
    k = max(range(4), key=lambda i: abs(TJ[i])); g7 = functional([(f, 0) for f in U7p]+[(U7[k], 1)], 7); df.append(max(abs(app(g7, J(q))), abs(app(g7, tx(q, s)))))
    # H1, H2: nilpotent part of J on F modulo the kernel of M
    V = lambda f: [app(m, f+[mpf(0)]*(9-len(f))) for m in M]; a0 = [V(f) for f in F]; aj = [V(J(f)) for f in F]
    L = null([[dot(a, b) for b in ([1, 0, 0], [0, 1, 0], [0, 0, 1])] for a in [list(ta)]], 3)      # values v with ta.v = 0
    def c2(v): y = solve([[a0[0][i], a0[1][i]] for i in range(3)], v, mpf(10)**-60 if 0 else None); return y[0]
    j = [c2(v) for v in aj]; f = cmb([j[0][0], j[0][1]], F) if max(map(abs, j[0])) > max(map(abs, j[1])) else cmb([j[1][0], j[1][1]], F)          # image of J: the last element
    vf = V(f); vt = V(tx(f, mpf(0))); i = max(range(3), key=lambda i: abs(vf[i])); y2 = vt[i]/vf[i]; df += [max(abs(vt[k]-y2*vf[k]) for k in range(3))/max(map(abs, vt)), max(map(abs, V(J(f))))/max(map(abs, vf))]
    g = max(F, key=lambda g: abs(vf[0]*V(g)[1]-vf[1]*V(g)[0])); g_ = V(g)
    # H1 = functional in M that kills f (not a multiple of T), H2 = functional in M with H2(f) = 1
    Z = null([vf], 3); H1c = max(Z, key=lambda z: abs(dot(z, g_))); H1 = lin(*[(z, m) for z, m in zip(H1c, M)]); H2 = M[i]; y1 = app(H1, tx(g, mpf(0))+[mpf(0)]*(9-len(tx(g, mpf(0)))))/app(H1, g+[mpf(0)])
    df.append(abs(app(H1, J(g)))/max(map(abs, H1))); return [(6, None, g6), (7, s, g7), (8, s, T), (8, y1, H1), (8, y2, H2)], df
def build_first8(seed, ST, y6, marks=(), verbose=False):
    S = Sys(seed[0], seed[1], 9, True); js = range(5, 10)
    if verbose: print(" first part, dimensions of U(j):", dims(S, js))
    for o, y, f in ST:
        S.stage(y6 if y is None else y, o, f)
        if verbose: print("   order", o, "node", mp.nstr(S.c[-1], 10), dims(S, js), "z %s" % mp.nstr(S.rows[-1][2][-1], 4))
    mk = [(mpf(1), 13)]
    for x in marks: S.stage(x, 9, E_(x, 12)); mk.append((x, S.n-1))
    if marks: assert not S.U(8) and S.n == 22
    return S, mk
def profile(S):
    """h^4 stage errors for the tree t^3 (all other trees of order 4 are multiples at the live stages): A c^3 - c^4/4"""
    return [mp.fsum(r[j]*S.c[j]**3 for j in range(len(r)) if r[j])-c**4/4 for r, c in zip(S.A, S.c)]
def quad(S):
    t = profile(S); return [mp.fsum(v*t[k]**2 for k, v in enumerate(r))/mp.fsum(abs(v)*t[k]**2 for k, v in enumerate(r)) for o, f, r in S.rows if o == 8 and len(r) > 14]          # relative
if __name__ == '__main__':
    """python3 first8s.py first.json seed.txt: builds the 22 stages and tests all 719 rooted trees through order 9 and the marks"""
    import json; mp.mp.dps = 110; D = json.load(open(sys.argv[1])); ST, df = stages8([mpf(x) for x in D['q']], mpf(D['s']), [mpf(x) for x in D['x']]); y6 = mpf(next(l for l in open(sys.argv[2]) if l.startswith('# y6')).split()[2]); S, marks = build_first8(load(sys.argv[2], 13), ST, y6, [mpf(x) for x in D['x'][:3]], True); print("quadratic conditions", [mp.nstr(x, 3) for x in quad(S)], "max|a| %s" % mp.nstr(max(abs(v) for r in S.A for v in r), 4)); test_first(S, 8, marks)
