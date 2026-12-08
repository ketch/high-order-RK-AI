"""The seed of order 14: every rooted tree separately, in ball arithmetic, with my enclosures (seedown.py) and the authors' (AUTHORS_SEED.json), and the structure used in the proofs.
usage: seedtrees.py MYSEED.json AUTHORS_SEED.json BITS NUMBER_OF_TREES_OF_ORDER_15"""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'orders20_23_exact'))
from ballc import *
from seedown import forests
import time; T0 = time.time(); setprec(int(sys.argv[3])); n = 25; ld = lambda t: blow(R(t[0]), R(t[1])*R('1.0001')+R('1e-690')*abs(R(t[0])))
MA, Mb = json.load(open(sys.argv[1])); mine = [[R(0) if t[0] == '0' and R(t[1]).is0() else ld(t) for t in r] for r in MA], [R(0) if i in range(1, 7) else ld(t) for i, t in enumerate(Mb)]; assert all(R(Mb[i][0]).is0() and R(Mb[i][1]).is0() for i in range(1, 7))
am, bm, tm = json.load(open(sys.argv[2])); g = lambda e: R(0) if e == [0, 0] else dyadic(*e, 1600); theirs = [[g(e) for e in r[:i]] for i, r in enumerate(am)], [g(e) for e in bm[0]]; prof = [[g(e) for e in r] for r in tm]
live = [0]+list(range(7, 25)); F = forests(13); print('   forests with 0..13 vertices (trees of order 1..14):', [len(f) for f in F], 'sum', sum(map(len, F)))
def run(A, b, label, extra):
    c = [sum(r, R(0)) for r in A]; T = {}; worst = []; bad = []; D6 = []; d2 = []; low = R(0); lowok = True; P_ = {}; nonz = [i for i in range(n) if not b[i].is0()]
    for k, fs in enumerate(F):
        w = R(0); nb = 0
        for j, fo in enumerate(fs):
            # vector of a forest: product of its largest tree and the rest (a forest again)
            if not fo: phi, ka = [R(1)]*n, R(1)
            else:
                p, q = T[fo[0]]; rest = fo[1:]
                if rest: s, t = P_[rest]; phi, ka = [x*y for x, y in zip(p, s)], q*t
                else: phi, ka = p, q
            e = dot([b[i] for i in nonz], [phi[i] for i in nonz])*(k+1)/ka-1; nb += not e.has0(); w = biggest([w, e])
            if k < 13:
                P_[fo] = (phi, ka); T[(k+1, j)] = ([dot(r, phi[:len(r)]) if r else R(0) for r in A], ka/(k+1))
            if 1 <= k <= 6:
                d = [x-ka*y**k for x, y in zip(phi, c)]
                if k == 2: d2.append(d)
                if k <= 5: lowok &= all(d[i].has0() for i in live); low = biggest([low]+[d[i] for i in live])
                else: D6.append(d)
        worst.append(w); bad.append(nb)
    print('   %s: residuals (order) b phi/kappa - 1 that exclude 0, orders 1..14: %s; largest bound %s (time %.0f s)' % (label, bad, small(biggest(worst)), time.time()-T0), flush=True)
    print('     defects of the forests with 1..5 vertices on the 19 live stages contain 0: %s, <= %s; with 2 vertices on the dead stages 3..7: %s' % (lowok, small(low), all(d[i].has0() for d in d2 for i in range(2, 7))))
    r6 = [[x*1 for x in d] for d in D6]; ok = True; w = R(0)
    for d in r6: v = [d[i]-d[7]*prof[0][i]-d[8]*prof[1][i] for i in live]; ok &= all(x.has0() for x in v); w = biggest([w]+v)
    print("     defects of all %d forests with 6 vertices on the live stages are combinations of the authors' two profiles: %s, <= %s" % (len(r6), ok, small(w)))
    h = R(0); 
    for q in (0, 1):
        for i, j in ((0, 0), (0, 1), (1, 1)): h = biggest([h, dot([b[l]*c[l]**q for l in live], [prof[i][l]*prof[j][l] for l in live])])
    print('     b t_i t_j, b c t_i t_j: <=', small(h))
    # order 15
    cnt = bad15 = 0; mn = None
    for i in range(13, 6, -1):                                                                     # forests with 14 vertices: a tree with i vertices and a forest with 14-i
        for j in range(0, len(F[i-1]), max(1, len(F[i-1])//extra)):
            for rest in F[14-i][:: max(1, len(F[14-i])//3)]:
                if rest and rest[0] > (i, j): continue
                p, q = T[(i, j)]; s, t = P_[rest]; e = dot([b[l]*p[l] for l in nonz], [s[l] for l in nonz])*15/(q*t)-1; cnt += 1; bad15 += not e.has0(); m = abs(mid(e)); mn = m if mn is None or m < mn else mn
    print('     order 15: %d trees tested, %d exclude 0; smallest |residual| %s (time %.0f s)' % (cnt, bad15, small(mn), time.time()-T0), flush=True)
run(*mine, 'my enclosure', int(sys.argv[4])); run(*theirs, "authors' enclosure", int(sys.argv[4]))
