"""Builds a method from a second part (genhp.jl), a first part (fphp.jl) and seeds; joins them by Theorem E of ../../nonlinear/build/NOTES.md.
python3 build4.py SECOND.json FIRST.json METHOD1 METHOD2 out.txt [which last mark]
METHOD1: seed of the first part. METHOD2: seed of the second part, used in reflected form (idea from cgpt/order27/README.md): A* = P A^T P, C* = 1 - P C P, z* = P b,
output row = all ones. So zero weights do no harm, and (H3) needs no special seed."""
import sys; sys.dont_write_bytecode = True
import json, random, time
from types import SimpleNamespace
from fbuild import *
def reflected(A, b, q, n):
    """Sys object of the reflected seed and its endpoint"""
    m = len(b); R = [[A[m-1-j][m-1-i] if j < i and m-1-i < len(A[m-1-j]) else mpf(0) for j in range(m)] for i in range(m)]; c0 = [mp.fsum(r) for r in A]; z = [b[m-1-i] for i in range(m)]
    S = Sys.__new__(Sys); S.n = m+1; S.A = [r+[mpf(0)] for r in R]+[[mpf(1)]*m+[mpf(0)]]; S.c = [1-c0[m-1-i] for i in range(m)]+[mpf(1)]; S.z = z+[mpf(1)]; S.nl = False; S.rows = []
    for i in range(m+1): d = mp.fsum(x*y for x, y in zip(S.A[i], S.z))-S.c[i]*S.z[i]; assert abs(d) < mpf(10)**(-60), ("A z = C z fails", i, mp.nstr(d, 3))
    assert abs(S.c[0]) < TOL() and abs(z[0]) > mpf(10)**-12; u = lambda i, v=1: [mpf(v) if k == i else mpf(0) for k in range(m+1)]
    S.c[0] = mpf(0); S.rows.append((99, E_(0, n), u(0, 1/z[0]))); S.rows.append((q, E_(1, q+1), u(m)))
    for i in range(q): S.rows.append((q-1-i, [mpf(1)/(d+i+1) for d in range(q-i)], [S.c[k]**i for k in range(m)]+[mpf(0)]))
    return S
def second4(D, S):
    e, I = D['e'], D['I']; d = mpf(D['d']); marks = [mpf(0)]+[mpf(x) for x in D['marks']]; x = [mpf(t) for t in D['x']]; n = I+e+4; w = [mpf(1)]
    for m in marks: w = pmul(w, [1-m, -d])
    R = 1/d; psi = [None]*(I+1)
    for i in range(I, -1, -1):
        psi[i] = [mp.fsum(c*R**(k+j+1)/(k+j+1) for j, c in enumerate(w)) for k in range(n)]
        if i: w = pmul(w, [-x[i-1], mpf(1)])
    P = SimpleNamespace(I=I, psi=psi, d=d, marks=marks, x=x); js = range(e-5, e+2); print(" second part, dimensions of U(j):", dims(S, js))
    for o, y, f in D['stages']: S.stage(mpf(y), o, [mpf(t) for t in f]); print("   order", o, "node", mp.nstr(S.c[-1], 8), "z", mp.nstr(S.z[-1], 3), dims(S, js))
    r = S.row(e, psi[0])
    for i in range(1, I+1): r = S.stage(x[i-1], e+1, psi[i], mp_row=[-c for c in r])
    print("  front complete:", dims(S, js), "stages", S.n, "max|a| %s" % mp.nstr(max(abs(v) for r_ in S.A for v in r_), 4)); assert not S.U(e); return r, P
def words(S, P, rho, e, N=400, sd=1):
    """(H1), (H2) and the coefficient rows for N random words"""
    rnd = random.Random(sd); B = coefrows(S, e); n = S.n; w1 = w2 = mpf(0)
    for _ in range(N):
        k = rnd.randint(0, e+1) if rnd.random() < .5 else e+1; x = list(S.z); g = mpf(1); pa = rnd.random()
        for j in range(1, k+1):
            if rnd.random() < pa: x = [mp.fdot(r[:n], x) for r in S.A]; g /= j
            else: x = [a*b for a, b in zip(S.c, x)]
        for i in range(P.I+(k <= e)): w1 = max(w1, abs(mp.fsum(rho[s]*S.c[s]**i*x[s] for s in range(n))-g*P.psi[P.I][k+i]))
        if k <= e:
            for d in range(e+1): w2 = max(w2, abs(dot(B[d], x)-(g if d == k else 0)))
    print(" second part, %d random words: defect of (H1), (H2) %s, coefficient rows %s" % (N, mp.nstr(w1, 3), mp.nstr(w2, 3))); return B
if __name__ == '__main__':
    mp.mp.dps = 115; t0 = time.time(); D = json.load(open(sys.argv[1])); F = json.load(open(sys.argv[2])); K, e = D['K'], D['e']; wh = int(sys.argv[6]) if len(sys.argv) > 6 else 0; assert F['K'] == K
    S1, marks = build_first(F, sys.argv[3], True, wh); B1 = coefrows(S1, K); m2 = nst(sys.argv[4]); A2, b2 = load(sys.argv[4], m2); S2 = reflected(A2, b2, D['q'], 40)
    nodes = [mpf(t) for t in D['x']]+[mpf(s[1]) for s in D['stages']]+[(1-mpf(m))/mpf(D['d']) for m in D['marks']]+[1/mpf(D['d'])]; print(" seed of the second part: least distance to the other nodes", mp.nstr(min(abs(x-y) for x in S2.c for y in nodes), 3))
    rho, P = second4(D, S2); B2 = words(S2, P, rho, e); print(" rho: least and largest entry", mp.nstr(min(map(abs, rho)), 3), mp.nstr(max(map(abs, rho)), 3)); A, b = join(S1, mpf(D['marks'][0]), marks, B1, K, S2, rho, B2, P, e)
    write(sys.argv[5], A, b, ["explicit Runge-Kutta method, %d stages, constructed for classical order %d; numerical, 80 digits" % (len(b), K+e+3), "layout: a i j value, b i value (1-based)",
          "first part: dense order %d with %d stages (%s), seed %s" % (K+1, S1.n, sys.argv[2].split('/')[-1], sys.argv[3].split('/')[-1]), "second part: linearized correction after M. Moenius, doi:10.5281/zenodo.24887326; %s, reflected seed %s" % (sys.argv[1].split('/')[-1], sys.argv[4].split('/')[-1])])
    print(" %.0f s" % (time.time()-t0))
