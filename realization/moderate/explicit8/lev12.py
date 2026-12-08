"""A level that begins with two elements left in U(H-2): after an opening, stages of orders 8, 9 (3), 10 (4), 11 (4) with random parameters, then stages of order 12 with the nodes for which a functional exists (NOTES.md).
Every stage is built with its rows (real.py: the multiplication row has to vanish at earlier stages with the same node); at the end rows of all orders are tested on random words. python3 lev12.py OPENING SEED [orders]"""
import json, random, sys
import openings as OP
from openings import *
def rk(L): return len(rref([list(f) for f in L], None, mpf(10)**-30)[1]) if L else 0
def newf(S, H, y):
    """functionals on sP_(H-1) that kill J U(H-1), (s-y) U(H-1), modulo the rows of order >= H"""
    N = null([pad(g, H)[1:] for f in S.U(H-1) for g in (J(f), tx(f, y))], H); B = [f[1:H+1] for o, f, r in S.rows if o >= H]; new = []; n = rk(B)
    for v in N:
        if rk(B+new+[v]) > n+len(new): new.append(v)
    return new
def special(S, H):
    """nodes y for which newf is larger than for a general y: eigenvalues of the pencil n((s-y) .) on S/JF, n in A (n kills J U(H-1), modulo the rows of order >= H)"""
    U, F = S.U(H-1), S.U(H-2); JF = [pad(J(f), H-1) for f in F]; R = []
    for f in U:
        if rk(JF+R+[pad(f, H-1)]) == len(JF)+len(R)+1: R.append(pad(f, H-1))
    N = null([pad(J(f), H)[1:] for f in U], H); B = [f[1:H+1] for o, f, r in S.rows if o >= H]; A = []; n = rk(B)
    for v in N:
        if rk(B+A+[v]) > n+len(A): A.append(v)
    M0 = mp.matrix([[mp.fdot(a, pad(f, H)[1:]) for f in R] for a in A]); M1 = mp.matrix([[mp.fdot(a, pad(s_(f), H)[1:]) for f in R] for a in A]); print("   pencil %d x %d" % (M0.rows, M0.cols)); return mp.eig(M1*M0**-1)[0] if M0.rows == M0.cols else []
def add_stage(S, H, y, R):
    new = newf(S, H, y); 
    if not new: raise ValueError("no functional")
    g = [mp.fsum(c*v[i] for c, v in zip(cs, new)) for cs in [[mpf(R.randint(-99, 99))/50 for _ in new]] for i in range(H)]; m = max(map(abs, g)); S.stage(y, H, [mpf(0)]+[t/m for t in g])
    print("order", H, "node", mp.nstr(y, 8), "new functionals", len(new), dims(S, range(7, H+3)), "z", mp.nstr(S.z[-1], 3), "max|row|", mp.nstr(max(map(abs, S.A[-1])), 3)); sys.stdout.flush()
def words(S, H, R, n=60):
    """largest relative defect of the rows of order H on random words of length <= H"""
    worst = mpf(0); rows = [(f, r) for o, f, r in S.rows if o == H and len(r) == S.n or o == H]
    for _ in range(n):
        q = R.choice((.2, .5, .8)); w = list(S.z); p = [mpf(1)]
        for k in range(H):
            if R.random() < q: w = [mp.fsum(a*b for a, b in zip(S.A[i], w) if a) for i in range(S.n)]; p = J(p)
            else: w = [a*b for a, b in zip(S.c, w)]; p = s_(p)
        for f, r in rows:
            if p[0] == 0: e = app(f, pad(p, H)); d = mp.fsum(a*b for a, b in zip(r, w)); worst = max(worst, abs(d-e)/(mp.fsum(abs(a*b) for a, b in zip(r, w))+abs(e)))
    return worst
if __name__ == '__main__':
    mp.mp.dps = 110; O = json.load(open('data/openings.json'))[int(sys.argv[1])-1]; R = random.Random(int(sys.argv[2])); od = [int(t) for t in sys.argv[3].split(',')] if len(sys.argv) > 3 else [8]+[9]*3+[10]*4+[11]*4; par = OP.root(O['fam'], float(O['par'])); hid = [mpf(t) for t in ('0.31', '0.72', '0.23', '0.41', '0.57')]
    S, W = OP.build15(O['fam'], par, hid, ('w', 'p', 'p', 'w'), False, False); OP.row9(S, W); print("after 15 stages", dims(S, range(7, 14)))
    for H in od:
        y = mpf(R.randint(-200, 1300))/1000+mpf(R.randint(1, 99))/10**5
        if newf(S, H, y): add_stage(S, H, y, R); continue
        ev = special(S, H); old = lambda t: min(abs(t-c) for c in S.c); print("   no functional for a general node; special nodes", [(mp.nstr(t, 8), mp.nstr(old(t), 2)) for t in ev]); g = [mp.re(t) for t in ev if abs(mp.im(t)) < mpf(10)**-40 and old(t) > mpf(10)**-20]; add_stage(S, H, g[R.randrange(len(g))], R)
    H = od[-1]+1
    for k in range(5):
        y = mpf(R.randint(-200, 1300))/1000; n = len(newf(S, H, y)); print("level", H, "general node:", n, "functionals")
        if n: add_stage(S, H, y, R); continue
        ev = special(S, H); old = lambda t: min(abs(t-c) for c in S.c); print("   special nodes (distance from the earlier nodes)", [(mp.nstr(t, 8), mp.nstr(old(t), 2)) for t in ev]); g = [mp.re(t) for t in ev if abs(mp.im(t)) < mpf(10)**-40 and old(t) > mpf(10)**-20]
        if not g: print("no real new node"); break
        add_stage(S, H, g[0], R)
    for j in range(8, H+1): print("rows of order", j, "random words: largest relative defect", mp.nstr(words(S, j, R), 3))
