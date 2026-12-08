"""28 stages: three equations in (c, D, X) (see NOTES.md).  Left part type P' with y = RHO x; right part I alpha (om = J v0), stage 14' with node X.
Branches: real zeros x of the resultant, order of the other three nodes."""
import sys, time, numpy as np, numba as nb
from math import factorial
from itertools import permutations
BE = np.array([[factorial(i)*factorial(j)/factorial(i+j+1) for j in range(20)] for i in range(20)])
BI = np.linalg.inv(BE[1:8, 1:8]); PERM = np.array(list(permutations(range(3))))
RHOS = (0.25480252651457023483/1.31007100004995, -0.037364327510333455738/1.02538122293959)
@nb.njit(cache=True)
def ev(p, x):
    r = 0.
    for a in p[::-1]: r = r*x+a
    return r
@nb.njit(cache=True)
def mul(a, b):
    r = np.zeros(len(a)+len(b)-1)
    for i in range(len(a)):
        for j in range(len(b)): r[i+j] += a[i]*b[j]
    return r
@nb.njit(cache=True)
def J(p):
    r = np.zeros(len(p)+1)
    for i in range(len(p)): r[i+1] = p[i]/(i+1)
    return r
@nb.njit(cache=True)
def pencil(c, D, X):
    """monic quintics Pa + mu Pb orthogonal (with t, t^2) to J om(1-t), (s-X)om(1-t); moments m1, m2"""
    e = -12*(D+1); v0 = np.array([0., 1., 0., e/(6*c*c), -e/(6*c**3), e/(20*c**4)]); om = J(v0); u1 = J(om); u2 = mul(np.array([-X, 1.]), om); m1 = BE[:, :9].T@np.append(u1, np.zeros(20-len(u1))); m2 = BE[:, :9].T@np.append(u2, np.zeros(20-len(u2)))
    M = np.empty((4, 6)); M[0] = m1[1:7]; M[1] = m1[2:8]; M[2] = m2[1:7]; M[3] = m2[2:8]
    for i in range(4): M[i] /= np.abs(M[i]).max()
    U = np.linalg.solve(np.ascontiguousarray(M[:, :4]), np.ascontiguousarray(M[:, 4:])); Pa = np.zeros(6); Pb = np.zeros(6); Pa[:4] = -U[:, 1]; Pa[5] = 1; Pb[:4] = -U[:, 0]; Pb[4] = 1
    g = 12*D*(D+1)/c**2; nu = np.array([g*(k == 1)+6*D*(k == 3)+k*(k-1)*(k-2)*(c**(k-3) if k > 2 else 0.) for k in range(1, 8)]); gam = np.zeros(8); gam[1:] = BI@nu; gam /= np.abs(gam).max()
    return Pa, Pb, m1, m2, gam, BE[:, :9].T@np.append(om, np.zeros(20-len(om)))
def xroots(Pa, Pb, rho):
    p = rho**np.arange(6); R = np.polynomial.polynomial.polysub(np.convolve(Pa, Pb*p), np.convolve(Pa*p, Pb)); R = R/np.abs(R).max(); lo = 0
    while abs(R[lo]) < 1e-13: lo += 1
    r = np.roots(R[lo:][::-1]); return r[np.abs(r.imag) < 1e-9*np.maximum(1, np.abs(r))].real
@nb.njit(cache=True)
def resid(nodes, m1, m2, gam, mom, X):
    """three residuals; nodes = x, y, w, w3, w4"""
    V = np.empty((5, 5)); B = np.empty((5, 2))
    for k in range(5): V[k] = nodes**(k+1); B[k, 0] = m1[k+1]; B[k, 1] = m2[k+1]
    mo = np.empty(6)
    for k in range(6): mo[k] = mom[k+1]
    P5 = np.array([1.])
    for a_ in nodes: P5 = mul(P5, np.array([-a_, 1.]))
    a0 = (P5*mo).sum()/np.abs(P5*mo).sum()                                    # 0 if and only if eta_14' = 0 (useless solutions); a0, a1 are not used: dividing E3 by them gave no zeros in a test of 50 s
    a1 = 1.
    for a_ in nodes: a1 *= (1-X-a_)/(1+abs(1-X-a_))                       # 0 if a node of the left half is the node of 14'
    r = np.linalg.solve(V, B); r1 = np.ascontiguousarray(r[:, 0]); r2 = np.ascontiguousarray(r[:, 1]); rp = r1*r2[4]-r2*r1[4]; x, y, w, w3, w4 = nodes
    a = mul(np.array([-x, 1.]), np.array([-y, 1.])); F5 = J(mul(mul(a, a), np.array([0., 0., 1.]))); jx, jy, jw = ev(F5, x), ev(F5, y), ev(F5, w); b0 = jw/jy; b1 = -jx/jy        # be = b0 + al b1
    base = mul(mul(np.array([0., 1.]), a), np.array([-w, 1.])); R = np.empty(3); z0 = np.empty(3); z1 = np.empty(3); p = base
    for i in range(3):
        f = J(p); fx, fy, fw = ev(f, x), ev(f, y), ev(f, w); R[i] = rp[0]*fx+rp[1]*fy+rp[2]*fw+rp[3]*ev(f, w3); z0[i] = fw-b0*fy; z1[i] = -fx-b1*fy; p = mul(p, np.array([0., 1.]))
    c = np.cross(z0, z1); nR, n0, n1 = np.sqrt((R*R).sum()), np.sqrt((z0*z0).sum()), np.sqrt((z1*z1).sum()); E1 = (R*c).sum()/(nR*np.sqrt((c*c).sum()))
    # R = beta (z0 + al z1)
    g00, g01, g11 = (z0*z0).sum(), (z0*z1).sum(), (z1*z1).sum(); q0, q1 = (R*z0).sum(), (R*z1).sum(); d = g00*g11-g01*g01; be_ = (q0*g11-q1*g01)/d; ba = (g00*q1-g01*q0)/d; al = ba/be_; be = b0+al*b1
    base = mul(base, np.array([-w3, 1.])); S = np.empty(2); Z = np.empty(2); p = base
    for i in range(2):
        f = J(p); S[i] = r1[0]*ev(f, x)+r1[1]*ev(f, y)+r1[2]*ev(f, w)+r1[3]*ev(f, w3)+r1[4]*ev(f, w4); Z[i] = ev(f, w)-al*ev(f, x)-be*ev(f, y); p = mul(p, np.array([0., 1.]))
    E2 = (S[0]*Z[1]-S[1]*Z[0])/np.sqrt((S*S).sum()*(Z*Z).sum()); g = np.array([ev(gam, w), -al*ev(gam, x), -be*ev(gam, y)]); E3 = g.sum()/np.abs(g).sum()*np.abs(rp).max()/rp[3]        # division by rp[3]: removes the useless branch rp = nu_12
    return np.array([E1, E2, E3]), al, be
def branches(v, rho):
    """all real branches: list of (nodes, residual)"""
    Pa, Pb, m1, m2, gam, mom = pencil(*v); out = []
    for x in xroots(Pa, Pb, rho):
        if abs(x) < 1e-3 or abs(x) > 50 or abs(ev(Pb, x)) < 1e-14: continue
        mu = -ev(Pa, x)/ev(Pb, x); P = Pa+mu*Pb; r = np.roots(P[::-1]); o = np.argsort(np.minimum(abs(r-x), abs(r-rho*x))); r = r[o[2:]]
        if np.abs(r.imag).max() > 1e-9: continue
        r = np.sort(r.real)
        for p in PERM:
            n = np.array([x, rho*x, *r[p]])
            try: f, al, be = resid(n, m1, m2, gam, mom, v[2])
            except (np.linalg.LinAlgError, ZeroDivisionError): continue
            if np.isfinite(f).all(): out.append((n, f, al, be))
    return out
def follow(v, nodes, rho):
    """branch nearest to `nodes` at the new point v"""
    Pa, Pb, m1, m2, gam, mom = pencil(*v); xr = xroots(Pa, Pb, rho)
    if len(xr) == 0: return None
    x = xr[np.argmin(abs(xr-nodes[0]))]; mu = -ev(Pa, x)/ev(Pb, x); P = Pa+mu*Pb; r = np.roots(P[::-1]); o = np.argsort(np.minimum(abs(r-x), abs(r-rho*x))); r = r[o[2:]]
    if np.abs(r.imag).max() > 1e-9: return None
    r = np.sort(r.real); s = np.argsort(np.argsort(nodes[2:])); n = np.array([x, rho*x, *r[s]]); f, al, be = resid(n, m1, m2, gam, mom, v[2]); return (n, f, al, be) if np.isfinite(f).all() else None
def newton(v, n, rho, it=40):
    q = follow(v, n, rho)
    if q is None: return None
    for k in range(it):
        n, f, al, be = q; M = np.empty((3, 3)); h = 1e-6
        for i in range(3):
            a = v.copy(); a[i] += h; qa = follow(a, n, rho); a[i] -= 2*h; qb = follow(a, n, rho)
            if qa is None or qb is None: return v, q
            M[:, i] = (qa[1]-qb[1])/(2*h)
        try: d = -np.linalg.solve(M, f)
        except np.linalg.LinAlgError: return v, q
        s = min(1, .1/np.abs(d).max()); nf = np.linalg.norm(f)
        while s > 1e-3:
            t = follow(v+s*d, n, rho)
            if t is not None and np.linalg.norm(t[1]) < nf*(1-.1*s): break
            s /= 2
        else: return v, q
        v = v+s*d; q = t
        if np.linalg.norm(q[1]) < 1e-12: break
    return v, q
def gapx(v, n): return min(abs(1-v[2]-a) for a in n)
if __name__ == '__main__':
    np.seterr(all='ignore'); seed = int(sys.argv[1]); T = float(sys.argv[2]); r = np.random.default_rng(seed); t0 = time.time(); ns = nb_ = nn = 0; nz = 0; SEEN = []
    while time.time()-t0 < T:
        ns += 1; v = np.array([r.uniform(.1, 1.3), r.standard_cauchy()*1.5-.5, r.uniform(-.3, 1.3)]); rho = RHOS[r.integers(2)]
        try: B = branches(v, rho)
        except np.linalg.LinAlgError: continue
        nb_ += len(B); B.sort(key=lambda b: np.linalg.norm(b[1]))
        for n, f, al, be in B[:2]:
            nn += 1
            try: q = newton(v, n, rho)
            except (np.linalg.LinAlgError, ZeroDivisionError): continue
            if q is None: continue
            w, (n2, f2, al, be) = q
            if np.linalg.norm(f2) < 1e-7 and gapx(w, n2) > 1e-5 and not any(abs(w-a).max() < 1e-4 and abs(n2-b).max() < 1e-3 for a, b in SEEN):
                SEEN.append((w, n2))
                nz += 1; Pa, Pb, m1, m2, gam, mom = pencil(*w); al2 = np.concatenate([[0], n2]); gap = min([abs(al2[i]-al2[j]) for i in range(6) for j in range(i)]+[abs(1-w[2]-a) for a in al2]); print('Z', '%.4f' % rho, 'res %.1e gap %.1e' % (np.linalg.norm(f2), gap), 'cDX', w.tolist(), 'nodes', np.round(n2, 5).tolist(), 'al be %.4g %.4g' % (al, be), flush=True)
    print('END samples', ns, 'branches', nb_, 'newton', nn, 'zeros', nz)
