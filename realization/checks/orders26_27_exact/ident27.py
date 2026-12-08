"""Identities of the F2 right half, checked with exact fractions at rational values of m, written from the text of the note (second implementation; the note's program proves them over Q(m)).
At a fixed m: v''(1) = 0; n7, n9, f''(1) kill v, h; s h = g h + (v, s v, om); n9, n10, n11 kill v, s v, om; n11((s-g) .) is a multiple of n9 and n11(J .) a combination of n9, n10 on s P_5. Controls: the same with g, and with one coefficient of v, changed."""
from fractions import Fraction as F
from math import factorial
def nullspace(M, n):
    M = [list(r) for r in M]; piv = []; r = 0
    for c in range(n):
        k = next((i for i in range(r, len(M)) if M[i][c]), None)
        if k is None: continue
        M[r], M[k] = M[k], M[r]; M[r] = [x/M[r][c] for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]: q = M[i][c]; M[i] = [x-q*y for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == len(M): break
    out = []
    for f in (c for c in range(n) if c not in piv):
        v = [F(0)]*n; v[f] = F(1)
        for i, c in enumerate(piv): v[c] = -M[i][f]
        out.append(v)
    return out
def rank(M): return len(M[0])-len(nullspace(M, len(M[0])))
P = lambda f: (list(f)+[F(0)]*9)[:9]
S = lambda f: P([F(0)]+list(f)[:8]); J = lambda f: P([F(0)]+[a/(i+1) for i, a in enumerate(f[:8])]); ap = lambda n, f: sum(a*b for a, b in zip(n, f))
D1 = lambda d: [F(factorial(i)//factorial(i-d)) if i >= d else F(0) for i in range(9)]; D0 = lambda d: [F(factorial(d)) if i == d else F(0) for i in range(9)]
def test(m, dg=0, dv=0):
    b = (12*m**3-6*m*m-54*m+36)/(11*m*m-25*m+12); a = m*b; v = P([F(0), F(1), -b, 2*a/3+b+dv, -5*a/6-b/3, 3*a/10]); h = J(P([F(0), F(0), F(1), F(-2), F(1)])); om = J(v); D = -ap(D1(1), v); Z = -ap(D1(2), v)-D*ap(D0(2), v); lc = lambda *t: [sum(c*f[i] for c, f in t) for i in range(9)]
    n7 = lc((F(1), D1(1)), (D, D0(1))); n9 = lc((F(1), D1(2)), (D, D0(2)), (Z, D0(1))); r = [ap(D1(2), v) == 0, all(ap(n, f) == 0 for n in (n7, n9, D1(2)) for f in (v, h))]
    k = nullspace(list(zip(*[S(h), h, v, S(v), om])), 5); r.append(len(k) == 1 and k[0][0] != 0 and rank([v[1:], h[1:]]) == 2)
    if not r[-1]: return r
    g = -k[0][1]/k[0][0]+dg; sh = lambda f: lc((F(1), S(f)), (-g, f)); N = nullspace([f[1:7] for f in (om, J(h), sh(v), sh(h))], 6); n11 = nullspace([f[1:8] for f in (v, S(v), S(S(v)), om, S(om), J(om))], 7); r.append(len(N) == 2 and len(n11) == 1)
    if not r[-1]: return r
    N = [[F(0)]+n+[F(0)]*2 for n in N]; n11 = [F(0)]+n11[0]+[F(0)]; r.append(rank([n[1:7] for n in N]+[n9[1:7]]) == 2)           # the solutions for n10 form <n9, n10>
    r.append(all(ap(n, f) == 0 for n in N+[n9, n11] for f in (v, S(v), om)) and rank([n[1:7] for n in N+[n11]]) == 3 and rank([f[1:7] for f in (v, S(v), om)]) == 3)
    q = [n11[i+1]-g*n11[i] for i in range(1, 7)]; j = [n11[i+1]/(i+1) for i in range(1, 7)]; r.append(n9[1] != 0 and rank([q, n9[1:7]]) == 1); r.append(rank([j]+[n[1:7] for n in N]) == 2); return r
ms = [F(i, 37)+F(1, 1000) for i in range(-150, 150)]; ok = [all(test(m)) and len(test(m)) == 8 for m in ms]; print('   %d values of m; all eight statements hold for %d' % (len(ms), sum(ok)), '; exceptions:', [(str(m), test(m)) for m, o in zip(ms, ok) if not o][:5])
m = F(6656526977, 10**10); print('   near the seed (m = 0.6656526977):', test(m)); print('   control, g + 1/1000:', test(m, dg=F(1, 1000))); print('   control, one coefficient of v + 1/1000:', test(m, dv=F(1, 1000)))
