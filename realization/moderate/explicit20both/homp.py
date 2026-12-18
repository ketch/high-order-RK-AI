"""homp.py SEED IY: homotopy from a planted zero to the real join [N].  At tau = 0 the right kernel is R* = a fixed
4-dimensional subspace of Ann(U^L_10(26)) at a random start p0 (so p0 is a zero); the residual joinres(R_tau, U) uses
R_tau = span((1-tau) R* + tau R(right parameters)) (fixed bases).  Newton corrector with truncated SVD, step control."""
import sys, os, time, random, json
from hybrid import *
from cont import newton_step
sd, IY = int(sys.argv[1]), int(sys.argv[2]); t0 = time.time(); p = start(random.Random(sd), sd); pl, pm, pr = split(p)
U0, _, _, _ = leftU10(pl, pm, IY); Ann = null([[mp.fsum(GR[i][j]*u[j] for j in range(N)) for i in range(1, 10)] for u in U0], 9); Rs = [[mpf(0)]+a for a in Ann]
R1, _ = rightR(pr); Q1, _ = onb(R1, 10); Qs, _ = onb(Rs, 10)
# align the bases: express R* basis close to R1 by the orthogonal Procrustes rotation, so that the blend stays 4-dimensional
M = mp.matrix([[mp.fsum(a*b for a, b in zip(u, v)) for v in Q1] for u in Qs]); U_, S_, V_ = mp.svd_r(M); O = U_*V_
Qs = [[mp.fsum(O[k, l]*Qs[k][i] for k in range(4)) for i in range(10)] for l in range(4)]
def F(q, tau):
    try:
        a, b, c = split(q); U, _, _, _ = leftU10(a, b, IY); R, _ = rightR(c); Q, _ = onb(R, 10)
        M = mp.matrix([[mp.fsum(x*y for x, y in zip(u, v)) for v in Q] for u in Q1]); Uq, Sq, Vq = mp.svd_r(M); Oq = Uq*Vq     # align Q to Q1
        Qa = [[mp.fsum(Oq[k, l]*Q[l][i] for l in range(4)) for i in range(10)] for k in range(4)]
        Rt = [[(1-tau)*Qs[l][i]+tau*Qa[l][i] for i in range(10)] for l in range(4)]; return joinres(Rt, U)
    except (AssertionError, ValueError, IndexError, ZeroDivisionError, RuntimeError): return None
import hybrid
def nstep(q, tau):
    """Newton step for F(., tau) = 0 by truncated SVD of the full finite-difference Jacobian"""
    r = F(q, tau); e = mpf(10)**-(mp.mp.dps*2//5); cols = []
    for i in range(len(q)):
        qq = list(q); qq[i] += e; r1 = F(qq, tau)
        if r1 is None: qq[i] -= 2*e; r1 = F(qq, tau); cols.append([(y-x)/e for x, y in zip(r1, r)] if r1 else [mpf(0)]*len(r))
        else: cols.append([(x-y)/e for x, y in zip(r1, r)])
    Jm = mp.matrix(cols).T; U, S, V = mp.svd_r(Jm); g = U.T*mp.matrix(r); c = [g[i]/S[i] if S[i] > mpf(10)**-10*S[0] else 0 for i in range(len(S))]
    return [-mp.fsum(V[i, j]*c[i] for i in range(len(S))) for j in range(len(q))], nrm2(r)
print("residual at tau = 0:", mp.nstr(nrm2(F(p, mpf(0))), 3)); tau, h = mpf(0), mpf('0.05')
while tau < 1:
    tn = min(mpf(1), tau+h); q = p; ok = False
    for it in range(5):
        d, nr = nstep(q, tn); lam = mpf(1)
        while lam > mpf(1)/32:
            q2 = [a+lam*b for a, b in zip(q, d)]; r2 = F(q2, tn)
            if r2 is not None and nrm2(r2) < nr: break
            lam /= 2
        else: break
        q = q2
        if nrm2(r2) < mpf(10)**-12: ok = True; break
    if ok: p, tau = q, tn; h = min(h*mpf(1.5), mpf('0.2')); open("out/homp_%d_%d.txt" % (sd, IY), "w").write("\n".join(str(t) for t in p)+"\n"); print("tau %s ok  %.0f s" % (mp.nstr(tau, 4), time.time()-t0)); sys.stdout.flush()
    else:
        h /= 2; print("  step %s" % mp.nstr(h, 3)); sys.stdout.flush()
        if h < mpf(10)**-4: print("path stalls at tau", mp.nstr(tau, 4)); sys.exit(0)
print("REACHED tau = 1"); r = F(p, mpf(1)); print("real join residual", mp.nstr(nrm2(r), 3))
