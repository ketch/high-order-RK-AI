"""solve_tr.py SEED IY (trust-region version of solve.py) [MAXIT] [OUT]: Levenberg-Marquardt (least-norm Gauss-Newton with damping) for the 20 join equations of hybrid.py,
from a random start; at a zero: rank of the Jacobian of the equations and of the map to the visible data (count = difference) [N]."""
import sys, os, time, random, json
from hybrid import *
def proj(vs, n):
    Q = gs(vs); return [mp.fsum(q[a]*q[b] for q in Q) for a in range(n) for b in range(a, n)]
def visible(p, IY):
    pl, pm, pr = split(p); U, nodes, L, X = leftU10(pl, pm, IY); Rb, rc = rightR(pr)
    return proj(L, N) + proj(Rb, 10) + proj(U, N) + nodes + X
def svals(M): return mp.svd_r(M, compute_uv=False)
def rank(sv, gap=mpf(10)**-12):
    for i in range(len(sv)-1):
        if sv[i+1] < gap*sv[i]: return i+1
    return len(sv)
if __name__ == '__main__':
    sd, IY = int(sys.argv[1]), int(sys.argv[2]); MX = int(sys.argv[3]) if len(sys.argv) > 3 else 40; out = sys.argv[4] if len(sys.argv) > 4 else None
    rng = random.Random(sd); p = start(rng, sd)
    if os.environ.get('START'): p = [mpf(l) for l in open(os.environ['START']) if l.strip()]
    f = lambda q: resid(q, IY); t0 = time.time(); lam = mpf(10)**-3
    try: p, r, nr = tr(f, p, MX, mpf(10)**-(mp.mp.dps*3//4), lambda q: jac_resid(q, IY), say=lambda it, nr, lam: (open("out/ckpt_%d_%d_%s.txt" % (sd, IY, os.environ.get("JOIN", "2")), "w").write("\n".join(str(t) for t in LAST[0])+"\n"), print("it %d |M| %s lam %s  %.0f s" % (it, mp.nstr(nr, 3), mp.nstr(lam, 2), time.time()-t0)), sys.stdout.flush()))
    except (AssertionError, ValueError, IndexError, ZeroDivisionError) as e: print("failed", repr(e)[:120]); sys.exit(0)
    if nr > mpf(10)**-30: print("no zero"); sys.exit(0)
    sJ = svals(jac(f, p)); sV = svals(jac(lambda q: visible(q, IY), p)); rJ, rV = rank(sJ), rank(sV)
    print("ZERO |M| %s" % mp.nstr(nr, 3)); print("singular values of the join Jacobian", [mp.nstr(s, 3) for s in sJ]); print("singular values of the visible map", [mp.nstr(s, 3) for s in sV][:30])
    print("rank join %d, rank visible %d, count (visible dimension of the family of zeros) %d" % (rJ, rV, rV-rJ))
    pl, pm, pr = split(p); U, nodes, L, X = leftU10(pl, pm, IY); Rb, rc = rightR(pr)
    print("left k x3 x4 x5 d", [mp.nstr(t, 8) for t in pl]); print("left live nodes", [mp.nstr(t, 6) for t in X]); print("middle nodes", [mp.nstr(t, 6) for t in nodes]); print("right nodes (s)", [mp.nstr(t, 6) for t in rc])
    if out: open(out, 'a').write(json.dumps({"seed": sd, "IY": IY, "p": [str(t) for t in p], "res": str(nr), "rank_join": rJ, "rank_visible": rV}) + "\n")
