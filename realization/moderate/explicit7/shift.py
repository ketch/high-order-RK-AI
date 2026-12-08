"""After an opening (15 stages, free row of order 9) stages of orders 8, 9, 9 and then the stage of order 10 that exists for every node: is the state J applied to the state after the opening, with a free row of order 10?
python3 shift.py OPENING y16 y17 y18 y19"""
import json, sys, random
import openings as OP
from openings import *
def rk(L): return len(rref([list(f) for f in L], None, mpf(10)**-30)[1]) if L else 0
def step(S, H, y, verbose=True, pick=0):
    """stage of order H with node y: the functionals that kill J U(H-1), (s-y)U(H-1), modulo the rows of order >= H"""
    N = null([pad(g, H)[1:] for f in S.U(H-1) for g in (J(f), tx(f, y))], H); B = [f[1:H+1] for o, f, r in S.rows if o >= H]; n = rk(B); new = []
    for v in N:
        if rk(B+new+[v]) > n+len(new): new.append(v)
    if verbose: print("order", H, "node", mp.nstr(y, 8), "functionals modulo the rows:", len(new))
    g = new[pick]; m = max(map(abs, g)); S.stage(y, H, [mpf(0)]+[t/m for t in g])
    if verbose: print("   dimensions", dims(S, range(5, 13)), "z", mp.nstr(S.z[-1], 4), "max|row|", mp.nstr(max(map(abs, S.A[-1])), 4))
    return len(new)
def freerow(S, H, words=200, verbose=True):
    """rows of order H that are combinations of rows of order H-1: functionals that vanish on U(H-1), J U(H-1), s U(H-1), modulo the rows of order >= H; tested on random words of length H, then added"""
    U = S.U(H-1); L = [pad(g, H)[1:] for f in U for g in (f, J(f), s_(f))]; N = null(L, H); B = [f[1:H+1] for o, f, r in S.rows if o >= H]; new = []; n = rk(B)
    for v in N:
        if rk(B+new+[v]) > n+len(new): new.append(v)
    if verbose: print(" dim U(%d) %d, U+JU+sU %d; free functionals of order %d: %d" % (H-1, len(U), rk(L), H, len(new)))
    for v in new:
        m = max(map(abs, v)); n0 = [mpf(0)]+[t/m for t in v]; T = [(f, r) for o, f, r in S.rows if o >= H-1]; y, fr = solve([[t[0][d] for t in T] for d in range(H)], n0[:H]); r = [mp.fsum(y[i]*(T[i][1][k] if k < len(T[i][1]) else 0) for i in range(len(T))) for k in range(S.n)]; R = random.Random(1); worst = mpf(0)
        for t in range(words):
            q = R.choice((.2, .5, .8)); w = list(S.z); p = [mpf(1)]
            for k in range(H):
                if R.random() < q: w = [mp.fsum(a*b for a, b in zip(S.A[i], w) if a) for i in range(S.n)]; p = J(p)
                else: w = [a*b for a, b in zip(S.c, w)]; p = s_(p)
            e = ap(n0, p); worst = max(worst, abs(mp.fdot(r, w)-e)/(mp.fsum(abs(a*b) for a, b in zip(r, w))+abs(e)))
        print("   free choices", len(fr), "max|r|", mp.nstr(max(map(abs, r)), 3), "; %d random words of length %d: largest relative defect" % (words, H), mp.nstr(worst, 3))
        if worst < mpf(10)**-35: S.rows.append((H, n0, r)); print("   row added:", dims(S, range(5, 13)))
if __name__ == '__main__':
    mp.mp.dps = 100; O = json.load(open('data/openings.json'))[int(sys.argv[1])-1]; par = OP.root(O['fam'], float(O['par'])); hid = [mpf(t) for t in ('0.31', '0.72', '0.23', '0.41', '0.57')]; S, W = OP.build15(O['fam'], par, hid, ('w', 'p', 'p', 'w'), False, False); OP.row9(S, W); print("after 15 stages", dims(S, range(5, 13)))
    for H, y in zip((8, 9, 9, 10), sys.argv[2:6]): step(S, H, mpf(y))
    u, b = W[2], W[4]; print("U(8) = <Ju, Jb>:", rk([pad(f, 8) for f in S.U(8)]+[pad(J(u), 8), pad(J(b), 8)]) == len(S.U(8)) == 2); freerow(S, 10)
