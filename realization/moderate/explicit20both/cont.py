"""cont.py SEED IY [OUT]: homotopy r(p) = (1-tau) r(p0) from a random start p0 to tau = 1 (Newton corrector, least-norm steps with
column scaling and truncated SVD), then Newton to |M| < 1e-(3 dps/4); at a zero the ranks of solve.py are printed [N]."""
import sys, os, time, random, json
from hybrid import *
from solve import svals, rank, visible
def newton_step(p, r, target, IY, cut=mpf(10)**-14):
    Jm = jac_resid(p, IY); cn = [mp.sqrt(mp.fsum(Jm[i, j]**2 for i in range(Jm.rows))) for j in range(Jm.cols)]; cm = max(cn); cn = [max(t, cm*mpf(10)**-12) for t in cn]
    Js = mp.matrix([[Jm[i, j]/cn[j] for j in range(Jm.cols)] for i in range(Jm.rows)]); U, S, V = mp.svd_r(Js); g = mp.matrix([a-b for a, b in zip(r, target)]); Ug = U.T*g
    c = [Ug[i]/S[i] if S[i] > cut*S[0] else mpf(0) for i in range(len(S))]; return [-mp.fsum(V[i, j]*c[i] for i in range(len(S)))/cn[j] for j in range(len(p))]
def F(p, IY):
    try: return resid(p, IY)
    except (AssertionError, ValueError, IndexError, ZeroDivisionError): return None
if __name__ == '__main__':
    sd, IY = int(sys.argv[1]), int(sys.argv[2]); out = sys.argv[3] if len(sys.argv) > 3 else None; t0 = time.time()
    p = start(random.Random(sd), sd)
    if os.environ.get('START'): p = [mpf(l) for l in open(os.environ['START']) if l.strip()]
    H0 = mpf(os.environ.get('H0', '0.05')); r0 = F(p, IY)
    if r0 is None: print("bad start"); sys.exit(0)
    tau, h = mpf(0), H0; r = r0
    while tau < 1:
        tn = min(mpf(1), tau+h); target = [(1-tn)*x for x in r0]; q, rq, ok = p, r, False
        for it in range(6):
            try: d = newton_step(q, rq, target, IY)
            except (AssertionError, ValueError, IndexError, ZeroDivisionError): break
            dist0 = nrm2([a-b for a, b in zip(rq, target)]); lamb = mpf(1)
            while lamb > mpf(1)/64:
                q2 = [a+lamb*b for a, b in zip(q, d)]; r2 = F(q2, IY)
                if r2 is not None and nrm2([a-b for a, b in zip(r2, target)]) < dist0: break
                lamb /= 2
            else: break
            q, rq = q2, r2; dist = nrm2([a-b for a, b in zip(rq, target)])
            if dist < mpf(10)**-3*nrm2(r0)*h: ok = True; break
        if ok: p, r, tau = q, rq, tn; open("out/cont_%d_%d.txt" % (sd, IY), "w").write("\n".join(str(t) for t in p)+"\n"); h = min(h*1.5, mpf(1)/4); print("tau %s |r| %s  %.0f s" % (mp.nstr(tau, 4), mp.nstr(nrm2(r), 3), time.time()-t0)); sys.stdout.flush()
        else:
            h /= 2; print("  step halved to %s" % mp.nstr(h, 3)); sys.stdout.flush()
            if h < mpf(10)**-4: print("path stalls"); sys.exit(0)
    for it in range(10):
        d = newton_step(p, r, [mpf(0)]*len(r), IY, cut=mpf(10)**-20); q = [a+b for a, b in zip(p, d)]; rq = F(q, IY)
        if rq is None or nrm2(rq) > nrm2(r): break
        p, r = q, rq; print("polish |M| %s" % mp.nstr(nrm2(r), 3)); sys.stdout.flush()
        if nrm2(r) < mpf(10)**-(3*mp.mp.dps//4): break
    nr = nrm2(r); print("ZERO" if nr < mpf(10)**-30 else "not converged", mp.nstr(nr, 3))
    if nr < mpf(10)**-30:
        sJ = svals(jac_resid(p, IY)); print("singular values of the join Jacobian", [mp.nstr(s, 3) for s in sJ[:26]]); rJ = rank(sJ)
        print("rank join %d" % rJ)
        if out: open(out, 'a').write(json.dumps({"seed": sd, "IY": IY, "p": [str(t) for t in p], "res": str(nr), "rank_join": rJ}) + "\n")
