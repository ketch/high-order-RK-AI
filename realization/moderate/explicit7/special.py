"""python3 special.py: for each opening and m = 0, 1: the nodes x for which J G + (s-x) G has dimension < 8, G = F + JF + sF, F = J^m <u, b> (dimension 5). m = 0 is the state after the opening (control: the nodes are known to be p, w), m = 1 the state U(8), U(9) = F, G after orders 8, 9, 9, 10 (NOTES.md, Section 6)"""
import json, random
import openings as OP
from openings import *
mp.mp.dps = 120; tol = mpf(10)**-45
def mdet(M):
    M = [list(r) for r in M]; d = mpf(1)
    for j in range(len(M)):
        k = max(range(j, len(M)), key=lambda i: abs(M[i][j]))
        if M[k][j] == 0: return mpf(0)
        if k != j: M[j], M[k] = M[k], M[j]; d = -d
        d *= M[j][j]
        for i in range(j+1, len(M)): a = M[i][j]/M[j][j]; M[i] = [x-a*y for x, y in zip(M[i], M[j])]
    return d
def bas(L, n): R, pv = rref([pad(f, n) for f in L], None, tol); return R[:len(pv)]
def coords(B, f, n): return solve([[b[i] for b in B] for i in range(n+1)], pad(f, n), tol)[0]
for k, O in enumerate(json.load(open('data/openings.json'))):
    par = OP.root(O['fam'], float(O['par'])); hid = [mpf(t) for t in ('0.31', '0.72', '0.23', '0.41', '0.57')]; S, W = OP.build15(O['fam'], par, hid, ('w', 'p', 'p', 'w'), False, False); u, b, p, w = W[2], W[4], W[5], W[6]; print("opening", k+1, "p, w", mp.nstr(p, 12), mp.nstr(w, 12))
    for m in (0, 1):
        F = [u, b]
        for _ in range(m): F = [J(f) for f in F]
        n = 9+m; G = bas([g for f in F for g in (f, J(f), s_(f))], n-1); Z = bas([g for f in G for g in (J(f), s_(f), f)], n); JG = [coords(Z, J(f), n) for f in G]; sG = [coords(Z, s_(f), n) for f in G]; G0 = [coords(Z, f, n) for f in G]; N = len(Z); pol = []
        for sd in (1, 2):
            R = random.Random(sd); C = [[mpf(R.randint(-99, 99))/37 for _ in range(2*len(G))] for _ in range(N)]
            def det(x): V = JG+[[a-x*c for a, c in zip(f, g)] for f, g in zip(sG, G0)]; return mdet([[mp.fsum(c*v[j] for c, v in zip(r, V)) for j in range(N)] for r in C])
            xs = [mpf(i)/3-1 for i in range(len(G)+1)]; c = mp.lu_solve(mp.matrix([[x**i for i in range(len(G)+1)] for x in xs]), mp.matrix([det(x) for x in xs])); pol.append([c[i] for i in range(len(G), -1, -1)])
        a, q = pol; M = max(map(abs, a))
        if M < mpf(10)**-60: print("   m", m, "dims", len(G), N, ": determinant is 0 for every node"); continue
        while abs(a[0]) < mpf(10)**-50*M: a = a[1:]
        Q = max(map(abs, q)); r = [t for t in mp.polyroots(a, maxsteps=2000, extraprec=800) if abs(mp.polyval(q, t)) < mpf(10)**-25*Q]; print("   m", m, "dims", len(G), N, "special nodes", [mp.nstr(t, 12) for t in r])
