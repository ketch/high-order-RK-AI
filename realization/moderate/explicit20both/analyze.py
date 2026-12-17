"""analyze.py ZEROS.jsonl: for each zero of the join (solve.py): rank of the join Jacobian, rank of the map to all visible data
(L, R, the spaces U^L_9, U^L_10 after each middle stage, the middle nodes), their difference (dimension of the family of zeros
in visible coordinates) [N]; nodes."""
import sys, json
from hybrid import *
from solve import svals, rank
def P(vs, n):
    if not vs: return []
    Q, _ = onb(vs, n); return [mp.fsum(q[a]*q[b] for q in Q) for a in range(n) for b in range(a, n)]
def vis(p, IY):
    pl, pm, pr = split(p); U, nodes, L, X = leftU10(pl, pm, IY); Rb, rc = rightR(pr); out = P(L, N) + P(Rb, 10) + nodes
    for U9, U10 in HIST: out += P(U9, N) + P(U10, N)
    return out
for line in open(sys.argv[1]):
    z = json.loads(line); p = [mpf(t) for t in z['p']]; IY = z['IY']; f = lambda q: resid(q, IY)
    print("seed", z['seed'], "IY", IY, "|M|", mp.nstr(nrm2(f(p)), 3))
    sJ = svals(jac(f, p)); sV = svals(jac(lambda q: vis(q, IY), p)); rJ, rV = rank(sJ), rank(sV)
    print("  join singular values", [mp.nstr(s, 2) for s in sJ[:24]]); print("  visible singular values", [mp.nstr(s, 2) for s in sV[:28]])
    print("  rank join %d, rank visible %d, difference %d" % (rJ, rV, rV-rJ))
    pl, pm, pr = split(p); U, nodes, L, X = leftU10(pl, pm, IY); Rb, rc = rightR(pr)
    di, x8 = LF.left_checks(pl[0], 2, 1, pl[1], pl[2], pl[3]); allc = [mpf(0)]+X+nodes+[1-t for t in rc]
    sep = min(abs(a-b) for i_, a in enumerate(allc) for b in allc[:i_] if abs(a-b) > mpf(10)**-30)
    print("  left reality: di %s (> 0 needed), real x8: %d; smallest distance of distinct nodes (live left, middle, right as 1-s) %s" % (mp.nstr(di, 4), len(x8), mp.nstr(sep, 3)))
    print("  left k x3 x4 x5 d", [mp.nstr(t, 8) for t in pl], "\n  live nodes", [mp.nstr(t, 6) for t in X], "\n  middle nodes", [mp.nstr(t, 6) for t in nodes], "\n  right nodes (s)", [mp.nstr(t, 6) for t in rc])
