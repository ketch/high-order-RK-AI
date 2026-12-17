"""hybrid.py: join conditions of the order-20 hybrid (S'' + 5 middle stages + special right end) and their rank [N].
Join (tested on the 43-stage record, NOTES.md Section 3): after the left end and the five middle stages (moves of order 10
from the left), U^L_9 = 0 and U^L_10 (dimension 5) is B-orthogonal to R = U^R_9 after the 20 right stages:
20 equations M = Q_R G Q_U^T = 0 (orthonormal bases, G the B-Gram matrix).  Smooth bases (rref with fixed pivots).
Parameters p: left k, x3, x4, x5, d (zeros i1, i2 of G fixed); middle y2..y5 and the hyperplane coordinates (0, 0, 1, 2, 3);
right: node and functional coordinates of 16'..20' (one coordinate fixed per stage) and the unit dR.  y1: zero number IY of det."""
import sys, os, random, json
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, '..', 'explicit20to22'))
import mpmath as mp
from mpmath import mpf
import left as LF
import right20 as R20
from real import rref, null, solve
mp.mp.dps = int(os.environ.get("DPS", "90"))
N = 11
def gs(vs):
    Q = []
    for v in vs:
        w = list(v)
        for _ in range(2):
            for q in Q: a = mp.fsum(x*y for x, y in zip(w, q)); w = [x-a*y for x, y in zip(w, q)]
        nr = mp.sqrt(mp.fsum(x*x for x in w)); Q.append([x/nr for x in w])
    return Q
def onb(vecs, n):
    """orthonormal basis of the span (SVD; the span, not the basis, is smooth)"""
    A = mp.matrix([list(v)[:n]+[mpf(0)]*(n-len(v)) for v in vecs]); U, S, V = mp.svd_r(A, full_matrices=True); k = sum(1 for t in S if t > mpf(10)**-(mp.mp.dps//2)*S[0])
    return [[V[i, j] for j in range(n)] for i in range(k)], [[V[i, j] for j in range(n)] for i in range(k, n)]
def meet(Q, nu):
    """basis of {u in span Q : nu . u = 0}"""
    v = [mp.fsum(nu[i]*q[i] for i in range(N)) for q in Q]; _, Z = onb([v], len(Q)); return [[mp.fsum(z[r]*Q[r][i] for r in range(len(Q))) for i in range(N)] for z in Z]
def move(U9, U10, y, a):
    """order-10 move: nu = a minus its projection onto W = J U9 + (t-y) U9 (ambient a in R^11, index 0 unused); K = U10 cap ker nu"""
    QW, _ = onb(LF.W(U9, y), N); nu = list(a)
    for q in QW: c = mp.fsum(x*z for x, z in zip(nu, q)); nu = [x-c*z for x, z in zip(nu, q)]
    U10n = meet(U10, nu); U9n = meet(U9, nu) if U9 else []
    return U9n, U10n
NA = [0, 0, 11, 11, 11]
HIST = []
def leftU10(pl, pm, IY, i12=(2, 1)):
    k, x3, x4, x5, d = pl; x, s = LF.leftS(k, i12[0], i12[1], x3, x4, x5); L = LF.Lspace(x, s, d)
    HIST.clear(); ys = [y for y in LF.first_nodes(L) if abs(y) > mpf(10)**-20]; y1 = ys[IY]; U9 = [list(f) for f in L]; U10 = LF.V10(); i = 0; nodes = [y1]
    for st in range(5):
        if st == 0: y = y1
        else: y = pm[i]; i += 1; nodes.append(y)
        if NA[st]: a = pm[i:i+NA[st]]; i += NA[st]
        else: a = None
        if a is None:          # the hyperplane is W itself (dim W = dim U10 - 1)
            QW, _ = onb(LF.W(U9, y), N); assert len(QW) == len(U10)-1, ("dim W", len(QW), len(U10)); _, C = onb(QW, N)
            QU, _ = onb(U10, N); nu = None
            for cvec in C:     # a functional vanishing on W but not on U10
                if max(abs(mp.fsum(cvec[i_]*u[i_] for i_ in range(N))) for u in QU) > mpf(10)**-10: nu = cvec; break
            U9, U10 = meet(U9, nu), meet(QU, nu)
        else: U9, U10 = move(U9, U10, y, a)
        HIST.append((U9, U10))
    assert len(U9) == 0 and len(U10) == 5, (len(U9), len(U10)); return U10, nodes, L, [d*t for t in x]
# right end
D = R20.load(); HID = [mpf(t) for t in ('0.31','0.72','0.23','0.41','0.57')]; ORD = [o for o, _, _ in D['stages']]; DIM = [5, 3, 4, 6, 8]
def rightR(pr):
    i = 0; S, W, _ = R20.build(D, HID, stages=[])
    for s_, o in enumerate(ORD):
        y = pr[i]; i += 1; a = pr[i:i+o+1]; i += o+1; Bs, same = R20.admissible(S, o, y); assert len(Bs) == DIM[s_], ("admissible", s_, len(Bs))
        Q, _ = onb(Bs, o+1); nu = [mp.fsum(mp.fsum(a[j]*q[j] for j in range(o+1))*q[dd] for q in Q) for dd in range(o+1)]
        S.stage(y, o, nu)
    dR = pr[i]; U = S.U(9); assert len(U) == 4 and len(S.U(8)) == 0
    return [[u[j]/dR**j for j in range(10)] for u in U], [dR*c for c in S.c]
GR = [[mp.factorial(a)*mp.factorial(b)/mp.factorial(a+b+1) for b in range(N)] for a in range(10)]
NM = 1+3*12
def split(p): return p[:5], p[5:5+NM], p[5+NM:]
def resid(p, IY):
    pl, pm, pr = split(p); U, nodes, L, X = leftU10(pl, pm, IY); Rb, rc = rightR(pr); return joinres(Rb, U)
def joinres(Rb, U):
    """P_R G P_U (projectors: independent of the bases), 110 entries; zero iff B(R, U) = 0"""
    QU, _ = onb(U, N); QR, _ = onb(Rb, 10); PU = [[mp.fsum(u[a]*u[b] for u in QU) for b in range(N)] for a in range(N)]; PR = [[mp.fsum(u[a]*u[b] for u in QR) for b in range(10)] for a in range(10)]
    GP = [[mp.fsum(GR[i][j]*PU[j][b] for j in range(N)) for b in range(N)] for i in range(10)]
    return [mp.fsum(PR[a][i]*GP[i][b] for i in range(10)) for a in range(10) for b in range(N)]
def jac(f, p, e=None):
    e = e or mpf(10)**-(mp.mp.dps*3//10)
    cols = []
    for i in range(len(p)):
        q = list(p); q[i] += e; fp = f(q); q[i] -= 2*e; fm = f(q); cols.append([(a-b)/(2*e) for a, b in zip(fp, fm)])
    return mp.matrix(cols).T
def start(rng, sd):
    """left near the 43-stage record (its k, d, x3..x5 perturbed), right near the 47-stage record, middle random"""
    pl = [mpf(-0.5631)+mpf(rng.uniform(-.05, .05)), mpf(1.0137)*(1+mpf(rng.uniform(-.3, .3))), mpf(2.2369)*(1+mpf(rng.uniform(-.3, .3))), mpf(0.3081)*(1+mpf(rng.uniform(-.3, .3))), mpf(0.2498)*(1+mpf(rng.uniform(-.3, .3)))]
    pm = [mpf(rng.uniform(-.3, 1.3))]
    for st in range(2, 5): pm += [mpf(rng.uniform(-.3, 1.3))]+[mpf(rng.uniform(-1, 1)) for _ in range(11)]
    pr = []
    for s_, (o, y, f) in enumerate(D['stages']): pr += [mpf(y)+mpf(rng.uniform(-.1, .1))]+[mpf(rng.uniform(-1, 1)) for _ in range(o+1)]
    return pl+pm+pr+[mpf(rng.uniform(.3, 1.2))]
LAST = [None]
def nrm2(r): return mp.sqrt(mp.fsum(x*x for x in r))
def lm(f, p, maxit, tol, say=None, t0=None, jf=None):
    """Levenberg-Marquardt by SVD (any shape), acceptance on the 2-norm; returns p, r, |r|"""
    import time
    r = f(p); nr = nrm2(r); lam = mpf(10)**-16
    for it in range(maxit):
        Jm = jf(p) if jf else jac(f, p); cn = [mp.sqrt(mp.fsum(Jm[i, j]**2 for i in range(Jm.rows))) for j in range(Jm.cols)]; cm = max(cn); cn = [max(t, cm*mpf(10)**-12) for t in cn]
        Js = mp.matrix([[Jm[i, j]/cn[j] for j in range(Jm.cols)] for i in range(Jm.rows)]); U, S, V = mp.svd_r(Js); s0 = S[0]; Ur = U.T*mp.matrix(r)
        while True:
            c = [S[i]/(S[i]**2+lam*s0**2)*Ur[i] for i in range(len(S))]; d = [-mp.fsum(V[i, j]*c[i] for i in range(len(S)))/cn[j] for j in range(len(p))]
            q = [p[j]+d[j] for j in range(len(p))]
            try: rq = f(q); nq = nrm2(rq)
            except (AssertionError, ValueError, IndexError, ZeroDivisionError): nq = mpf('inf')
            if nq < nr: p, r, nr = q, rq, nq; lam = max(lam/1000, mpf(10)**-60); break
            lam *= 10
            if lam > 1e10: return p, r, nr
        LAST[0] = p
        if say: say(it, nr, lam)
        if nr < tol: break
    return p, r, nr
def jac_resid(p, IY, e=None):
    """one-sided Jacobian of resid, reusing the right (left) part when a left (right) parameter moves"""
    e = e or mpf(10)**-(mp.mp.dps*2//5); pl, pm, pr = split(p); nl = len(pl)+len(pm)
    U0, _, _, _ = leftU10(pl, pm, IY); R0, _ = rightR(pr); r0 = joinres(R0, U0); cols = []
    for i in range(len(p)):
        q = list(p); q[i] += e; a, b, c = split(q)
        col = None
        for sg in (1, -1):
            q = list(p); q[i] += sg*e; a, b, c = split(q)
            try: r1 = joinres(R0, leftU10(a, b, IY)[0]) if i < nl else joinres(rightR(c)[0], U0); col = [(x-y)/(sg*e) for x, y in zip(r1, r0)]; break
            except (AssertionError, ValueError, IndexError, ZeroDivisionError): pass
        cols.append(col if col is not None else [mpf(0)]*len(r0))
    return mp.matrix(cols).T
def tr(f, p, maxit, tol, jf, say=None, D0=mpf('0.05')):
    """trust-region Gauss-Newton (Levenberg-Marquardt with the step length |d| <= Delta in scaled coordinates: each parameter
    divided by max(|p_j|, 0.1)); acceptance on the 2-norm"""
    r = f(p); nr = nrm2(r); Dl = D0
    for it in range(maxit):
        Jm = jf(p); sc = [max(abs(t), mpf('0.1')) for t in p]; Js = mp.matrix([[Jm[i, j]*sc[j] for j in range(Jm.cols)] for i in range(Jm.rows)])
        U, S, V = mp.svd_r(Js); Ur = U.T*mp.matrix(r)
        def step(lam): c = [S[i]/(S[i]**2+lam)*Ur[i] for i in range(len(S))]; return [-mp.fsum(V[i, j]*c[i] for i in range(len(S))) for j in range(len(p))]
        while True:
            d = step(S[0]**2*mpf(10)**-30)
            if nrm2(d) > Dl:
                lo, hi = mpf(10)**-30*S[0]**2, S[0]**2*mpf(10)**6
                for _ in range(80):
                    mid = mp.sqrt(lo*hi); (lo, hi) = (mid, hi) if nrm2(step(mid)) > Dl else (lo, mid)
                d = step(hi)
            q = [p[j]+d[j]*sc[j] for j in range(len(p))]
            try: rq = f(q); nq = nrm2(rq)
            except (AssertionError, ValueError, IndexError, ZeroDivisionError): nq = mpf('inf')
            # predicted reduction
            Jd = Js*mp.matrix(d); pred = nr-nrm2([r[i]+Jd[i] for i in range(len(r))]); act = nr-nq
            if act > 0 and pred > 0 and act > mpf('0.1')*pred:
                p, r, nr = q, rq, nq; Dl = min(Dl*2, mpf(1)) if act > mpf('0.75')*pred else Dl; break
            Dl /= 4
            if Dl < mpf(10)**-12: return p, r, nr
        LAST[0] = p
        if say: say(it, nr, Dl)
        if nr < tol: break
    return p, r, nr
# ---- better conditioned residual: shifted Legendre coordinates on [0, 1] ----
def _legT(n):
    """T[k][d]: coefficient of t^d in the orthonormal shifted Legendre polynomial of degree k on [0, 1]; returns T and its inverse"""
    rows = []
    for k in range(n):
        c = [mpf(0)]*n
        for j in range(k+1): c[j] = (-1)**(k+j)*mp.binomial(k, j)*mp.binomial(k+j, j)
        rows.append([x*mp.sqrt(2*k+1) for x in c])
    Tm = mp.matrix(rows); return Tm, mp.inverse(Tm)
LEG = {}
def leg(n):
    if (n, mp.mp.dps) not in LEG: LEG[(n, mp.mp.dps)] = _legT(n)
    return LEG[(n, mp.mp.dps)]
def joinres2(Rb, U):
    """projector onto the functionals B(r, .) (r in R) times projector onto U, both in orthonormal Legendre coordinates of V_10"""
    Tm, Ti = leg(N)        # monomial coefficients m = Tm^T l  (l: Legendre coordinates)
    Ul = [list(Ti.T*mp.matrix(u)) for u in U]                         # l = Tm^-T m
    Ph = [list(Tm*mp.matrix([mp.fsum(r[i]*GR[i][j] for i in range(10)) for j in range(N)])) for r in Rb]   # phi(m) = g.m = g.(Tm^T l) = (Tm g).l
    QU, _ = onb(Ul, N); QP, _ = onb(Ph, N)
    PU = [[mp.fsum(u[a]*u[b] for u in QU) for b in range(N)] for a in range(N)]; PP = [[mp.fsum(u[a]*u[b] for u in QP) for b in range(N)] for a in range(N)]
    return [mp.fsum(PP[a][i]*PU[i][b] for i in range(N)) for a in range(N) for b in range(N)]
if os.environ.get("JOIN", "2") == "2": joinres = joinres2
