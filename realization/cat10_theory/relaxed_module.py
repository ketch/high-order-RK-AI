"""Build a 14-dimensional 'relaxed' solution at order 10 from a solution of the middle-cut equations in which the
semisimplicity of C is NOT imposed (NOTES.md, Section 8).  Numerical, 60 digits.
All 512 caterpillar conditions hold, A is strictly triangular, C is triangular but has Jordan blocks.
Run: python3 relaxed_module.py        (about 20 s)
"""
import mpmath as mp, itertools
mp.mp.dps = 60
m = mp.mpf
# symmetric branch: d=c, e=a, om = reflection of g, g = y Phi + Psi.  Unknowns (c,a,y): J-pairing kills g (2 eqs), <om,g>=0.
def pmul(p, q):
    r = [mp.mpc(0)]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q): r[i+j] += x*y
    return r
def padd(p, q, k=1):
    n = max(len(p), len(q)); p = list(p)+[0]*(n-len(p)); q = list(q)+[0]*(n-len(q))
    return [x+k*y for x, y in zip(p, q)]
def refl(p):
    r = [mp.mpc(0)]
    for co in reversed(p): r = padd(pmul(r, [1, -1]), [co])
    return r
J = lambda p: [mp.mpf(0)]+[mp.mpf(1)*x/(i+1) for i, x in enumerate(p)]
I = lambda p: sum(mp.mpf(1)*x/(i+1) for i, x in enumerate(p))
def Js(p):                       # integral from t to 1
    q = J(p); return padd([sum(q)], q, -1)
def spaces(c, a):
    phi = pmul(pmul([0, 1], [-c, 1]), [-c, 2])
    return pmul(pmul([0, 0, 1], [-c, 1]), [-c, 1]), pmul(phi, [-a, 1])
def eqs(c, a, y):
    Ph, Ps = spaces(c, a); g = padd([y*x for x in Ph], Ps); om = refl(g)
    return [I(pmul(refl(Ph), J(g)))*1e4, I(pmul(refl(Ps), J(g)))*1e4, I(pmul(om, g))*1e4]
def build(c, a, y):
    Ph, Ps = spaces(c, a); g = padd([y*x for x in Ph], Ps); om = refl(g); cp = 1-c
    c7 = None
    s = [1, -1]
    mono = lambda p: (lambda n: [I(pmul(p, [0]*i+[1])) for i in range(n)])
    # weights for levels <= 4 as polynomials
    s2 = pmul(s, s); s3 = pmul(s2, s)
    def kernel2(f1, f2, L):      # combination x f1 + y f2 killed by the functional L
        return padd([L(f2)*x for x in f1], [L(f1)*x for x in f2], -1)
    ev = lambda p, x: mp.polyval(list(reversed(p)), x)
    sig = kernel2(s, s2, lambda p: ev(Js(Js(p)), cp))
    L10 = lambda p: ev(Js(p), cp)
    tau = refl(pmul(pmul([0, 1], [-c, 1]), [-c, 2]))
    n10 = kernel2(s2, s3, L10)
    nodes = {14: m(1), 13: m('0.77'), 12: m('0.61'), 11: cp, 10: cp, 9: 1-a, 5: c, 4: c, 6: a, 3: m('0.23'), 2: m('0.31'), 1: m(0)}
    lev = {14: 0, 13: 1, 12: 2, 11: 2, 10: 3, 9: 3, 8: 4, 7: 4, 6: 5, 5: 5, 1: 5, 4: 6, 3: 7, 2: 8}
    pol = {14: [1], 13: s, 12: s2, 11: sig, 10: n10, 9: tau, 8: refl(Ph), 7: om}
    F = {r: mono(p)(10-lev[r]) for r, p in pol.items()}
    F[1] = [1, 0, 0, 0, 0]; F[5] = [c**i for i in range(5)]
    # n6: kills Ph, Ps, value 0 on 1 and on t^1-> normalized by n6(t)=1, independent of delta_c
    M = mp.matrix(4, 4); rhs = mp.matrix(4, 1)
    for i in range(5):
        if i: M[0, i-1] = (Ph+[0]*5)[i]; M[1, i-1] = (Ps+[0]*5)[i]
    M[2, 0] = 1; rhs[2] = 1; M[3, 1] = 1; rhs[3] = 0
    sol = mp.lu_solve(M, rhs); F[6] = [0]+[sol[i] for i in range(4)]
    F[4] = [c**(i+1)/(i+1) for i in range(4)]
    F[3] = [1, c**3/6, c**4/12]; F[2] = [1, nodes[2]]
    # nodes c7 and c8=1-c7: (t-c7) om in span(n6,delta_c) -> read off from the linear solve below (free unknown)
    A = mp.matrix(14, 14); C = mp.matrix(14, 14); worst = m(0)
    for r in range(14, 0, -1):
        k = lev[r]; n = 9-k       # functionals on P_{8-k}: n = 9-k values
        fA = [F[r][i+1]/(i+1) for i in range(n)]; fC = [F[r][i+1] for i in range(n)]
        low = [j for j in range(1, r) if lev[j] <= k+1]
        for f, Mx, cols in ((fA, A, low), (fC, C, low+[r])):
            if Mx is C and r in nodes: f = [f[i]-nodes[r]*F[r][i] for i in range(n)]; cols = low; C[r-1, r-1] = nodes[r]
            if r == 1: worst = max([worst]+[abs(x) for x in f]); continue
            # the spaces are nested, so the solution may be non-unique only if functionals are dependent: use minimal-norm LSQ by QR
            B = mp.matrix(n, len(cols))
            for q, j in enumerate(cols):
                for i in range(n): B[i, q] = F[j][i]
            x, res = lsq(B, f); worst = max(worst, res)
            for q, j in enumerate(cols): Mx[r-1, j-1] += x[q]
    one = mp.matrix([F[r][0] for r in range(1, 15)]); b = mp.matrix(1, 14); b[13] = 1
    return A, C, one, b, worst
def lsq(B, f):
    """Basic solution of B x = f by Gaussian elimination with full pivoting; returns x and the residual."""
    n, k = B.rows, B.cols; M = B.copy(); g = [mp.mpc(v) for v in f]; piv = []; rows = list(range(n)); scale = max([abs(v) for v in B]+[1])
    cols = list(range(k))
    while rows and cols:
        i, j = max(((i, j) for i in rows for j in cols), key=lambda ij: abs(M[ij[0], ij[1]]))
        if abs(M[i, j]) < mp.mpf(10)**(-35)*scale: break
        for r in range(n):
            if r != i and M[r, j] != 0:
                q = M[r, j]/M[i, j]; g[r] -= q*g[i]
                for l in range(k): M[r, l] -= q*M[i, l]
        piv.append((i, j)); rows.remove(i); cols.remove(j)
    x = [mp.mpc(0)]*k
    for i, j in piv: x[j] = g[i]/M[i, j]
    return x, max([abs(g[r]) for r in rows]+[mp.mpf(0)])
def check(A, C, one, b):
    worst = m(0); n = 0
    rows = [(b, [mp.mpf(1)], 0)]           # (row, weight polynomial, length)
    while rows:
        v, w, l = rows.pop(); n += 1
        worst = max(worst, abs((v*one)[0]-I(w)))
        if l < 9: rows += [(v*C, [0]+list(w), l+1)] + ([(v*A, Js(w), l+1)])
    return n, worst
if __name__ == '__main__':
    for c0, a0 in (('0.868610764154697', '0.525299819984192'), ('0.282286948518092', '3.56894479243441')):
        c0, a0 = m(c0), m(a0)
        Ph, Ps = spaces(c0, a0); y0 = -I(pmul(refl(Ph), J(Ps)))/I(pmul(refl(Ph), J(Ph)))
        c, a, y = mp.findroot(eqs, (c0, a0, y0), tol=1e-90, maxsteps=50)
        A, C, one, b, w = build(c, a, y)
        n, res = check(A, C, one, b)
        print('c =', mp.nstr(c, 20), ' a =', mp.nstr(a, 20), '\n  largest residual of the row relations', mp.nstr(w, 3))
        print('  words checked', n, ' largest residual', mp.nstr(res, 3), ' |A1-C1| =', mp.nstr(mp.norm(A*one-C*one), 3))
        print('  diag C =', [mp.nstr(mp.re(C[i, i]), 8) for i in range(14)])
        for i, j in ((5, 4), (7, 6), (9, 8), (11, 10)):
            print(f'  stages {j},{i}: node difference {mp.nstr(abs(C[i-1,i-1]-C[j-1,j-1]),3)}, entry C[{i},{j}] = {mp.nstr(mp.re(C[i-1,j-1]), 8)}')
        assert w < 1e-30 and res < 1e-30 and n == 1023
