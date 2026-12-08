"""Order 24 with 64 stages: after the opening and stages of orders 8, 9, 9, 10 with nodes y16..y19, a second stage of order 10 that cuts U(9) exists only for the nodes p, w of 12'..15' (special.py).
Its multiplication row must vanish at the earlier stages with the same node. For every new functional: the part of the row at these stages that cannot be removed, and its largest value on U(9) (0: it does not cut U(9)).
Then the combination for which the part vanishes. python3 rep64.py OPENING [number of random choices]"""
import contextlib, io, sys
from shift import *
def newf(S, H, y):
    N = null([pad(g, H)[1:] for f in S.U(H-1) for g in (J(f), tx(f, y))], H); B = [f[1:H+1] for o, f, r in S.rows if o >= H]; n = rk(B); new = []
    for v in N:
        if rk(B+new+[v]) > n+len(new): new.append(v)
    return [[mpf(0)]+[t/max(map(abs, v)) for t in v] for v in new]
def rest(S, H, y, nu):
    same = [k for k in range(S.n) if abs(S.c[k]-y) < mpf(10)**-40]; f = [-v for v in ft(nu, y)]; T = S.avail(H-1); M = [[t[0][d] for t in T] for d in range(H)]; x, fr = solve(M, f[:H]); K = null(M, len(T)); E = [[t[1][k] if k < len(t[1]) else mpf(0) for t in T] for k in same]
    e = [mp.fdot(r, x) for r in E]; EN = [[mp.fdot(r, k) for k in K] for r in E]; L = null([list(c) for c in zip(*EN)], len(same)) if K else [[mpf(int(i == j)) for j in range(len(same))] for i in range(len(same))]
    return [mp.fdot(l, e) for l in L]
def cuts(S, H, nu): return max(abs(app(nu, pad(f, H)))/max(map(abs, f)) for f in S.U(H-1))
if __name__ == '__main__':
    mp.mp.dps = 100; O = json.load(open('data/openings.json'))[int(sys.argv[1])-1]; par = OP.root(O['fam'], float(O['par'])); R = random.Random(4)
    for t in range(int(sys.argv[2]) if len(sys.argv) > 2 else 4):
        od = R.choice((('w', 'p', 'p', 'w'), ('w', 'p', 'w', 'p'))); hid = [mpf(x) for x in ('0.31', '0.72', '0.23', '0.41', '0.57')]
        with contextlib.redirect_stdout(io.StringIO()):
            S, W = OP.build15(O['fam'], par, hid, od, False, False); OP.row9(S, W); ys = [mpf(R.randint(-300, 1400))/1000 for _ in range(4)]
            for H, y in zip((8, 9, 9, 10), ys): step(S, H, y)
        print("nodes of 12'..15'", ''.join(od), "y16..y19", [mp.nstr(y, 4) for y in ys])
        for nm, y in (('p', W[5]), ('w', W[6])):
            F = newf(S, 10, y); Z = [rest(S, 10, y, f) for f in F]; print("   node", nm, "new functionals", len(F), "parts", [[mp.nstr(v, 6) for v in z] for z in Z], "cut", [mp.nstr(cuts(S, 10, f), 3) for f in F])
            a = null([list(c) for c in zip(*Z)], len(F)); 
            for c in a: f = add(*zip(c, F)); print("      combination", [mp.nstr(v, 6) for v in c], "part", mp.nstr(max(map(abs, rest(S, 10, y, f))), 3), "cut", mp.nstr(cuts(S, 10, f), 3))
