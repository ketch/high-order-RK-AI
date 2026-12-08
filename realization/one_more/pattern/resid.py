"""Residual polynomial spaces of a left opening as functions of few parameters (mpmath).
Opening: orders 1,2,3,4 with the functionals of the Simpson opening (c), then a list of moves.
Polynomials f with f(0)=0, deg f <= j: coefficient vectors of t^1..t^j.  Functionals on them: vectors of the same length.
A move (order j, node x, s) uses the functional nu = N[0] + s N[1] + ... where N is a basis of the functionals that kill JU_{j-1}+(t-x)U_{j-1},
taken modulo the functionals that vanish on U_j; x = None: the node is the root of the determinant that is neither 0 nor an old node."""
import mpmath as mp
def dot(a, b): return mp.fsum(x*y for x, y in zip(a, b))
def rref(M, n, tol=None):
    """complete pivoting in columns; returns rows, pivots"""
    tol = tol or mp.mpf(10)**(-mp.mp.dps*0.6); M = [r[:] for r in M]; R = []; piv = []
    while M:
        i, j = max(((i, j) for i in range(len(M)) for j in range(n) if j not in piv), key=lambda t: abs(M[t[0]][t[1]]), default=(None, None))
        if i is None or abs(M[i][j]) < tol: break
        r = M.pop(i); p = r[j]; r = [x/p for x in r]
        M = [[x-m[j]*y for x, y in zip(m, r)] for m in M]; R = [[x-m[j]*y for x, y in zip(m, r)] for m in R]; R.append(r); piv.append(j)
    return R, piv
def null(M, n):
    R, piv = rref(M, n); out = []
    for j in range(n):
        if j in piv: continue
        v = [mp.mpf(0)]*n; v[j] = mp.mpf(1)
        for r, q in zip(R, piv): v[q] = -r[j]
        out.append(v)
    return out
def orth(M):
    out = []
    for v in M:
        for _ in range(2):
            for b in out: d = dot(v, b); v = [x-d*y for x, y in zip(v, b)]
        s = mp.sqrt(dot(v, v)); out.append([x/s for x in v])
    return out
def J(v): return [mp.mpf(0)]+[v[i]/(i+2) for i in range(len(v))]
def tx(v, x): return [(v[i-1] if i else 0)-(x*v[i] if i < len(v) else 0) for i in range(len(v)+1)]
def det(M): return mp.det(mp.matrix(M))
class Opening:
    def __init__(s, K, c):
        s.K = K; s.U = {j: [[mp.mpf(int(i == k)) for i in range(j)] for k in range(j)] for j in range(1, K+1)}; s.U[0] = []
        s.log = []          # (order, node, functional)
        c = mp.mpf(c); s.c = c
        s.cut(2, None, [c/2, c*c/4])      # only the functional matters: f(c/2); U_2 = span t(t-c/2)
        s.cut(3, c, [c**(i+1)/(i+1) for i in range(1, 4)]); s.cut(4, c, [c**i for i in range(1, 5)])
    def cut(s, j, x, nu):
        for i in range(1, j+1):
            u = s.U[i]
            if not u: continue
            vals = [dot(nu[:i], v) for v in u]; k = max(range(len(u)), key=lambda q: abs(vals[q]))
            if abs(vals[k]) < mp.mpf(10)**(-mp.mp.dps*0.6): continue
            s.U[i] = orth([[a-vals[q]/vals[k]*b for a, b in zip(u[q], u[k])] for q in range(len(u)) if q != k])
        s.log.append((j, x, nu))
    def mat(s, j, x): return [J(v) for v in s.U[j-1]]+[tx(v, x) for v in s.U[j-1]]
    def newroot(s, j, olds):
        """determinant of the conditions, restricted to U_j, as a polynomial in x; divide out the known roots; must leave degree one"""
        U = s.U[j]; m = len(U); u = len(s.U[j-1])
        def rows(x): return [[dot(r, v) for v in U] for r in s.mat(j, x)]    # U orthonormal, rows lie in span U
        # choose m rows: all (t-x) rows and as many J-rows as needed (if more rows than m, the syzygies are used: drop J-rows)
        n = 2*u
        def D(x):
            M = rows(x); M = M[n-m:]; return det(M)
        deg = u; xs = [mp.mpf(i)/3+mp.mpf(1)/7 for i in range(deg+1)]; V = mp.matrix(deg+1, deg+1)
        for a in range(deg+1):
            for b in range(deg+1): V[a, b] = xs[a]**b
        co = list(mp.lu_solve(V, mp.matrix([D(x) for x in xs]))); scale = max(map(abs, co))
        for r in olds:
            val = sum(co[k]*r**k for k in range(len(co))); assert abs(val) < mp.mpf(10)**(-mp.mp.dps*0.4)*scale, ('not a root', j, r, val, scale)
            q = [mp.mpf(0)]*(len(co)-1); acc = mp.mpf(0)
            for i in range(len(co)-1, 0, -1): acc = co[i]+acc*r; q[i-1] = acc
            co = q
        assert len(co) == 2, (j, co); return -co[0]/co[1]
    def move(s, j, x, par=()):
        """par: coefficients of the 2nd, 3rd ... admissible functional on U_j"""
        U = s.U[j]
        M = [[dot(r, v) for v in U] for r in s.mat(j, x)] if s.U[j-1] else []
        N = null(M, len(U)) if M else [[mp.mpf(int(a == b)) for a in range(len(U))] for b in range(len(U))]
        assert len(N) == len(par)+1, (j, x, len(N), len(par))
        co = [N[0][i]+mp.fsum(p*n[i] for p, n in zip(par, N[1:])) for i in range(len(U))]
        nu = [mp.fsum(c*v[i] for c, v in zip(co, U)) for i in range(j)]; s.cut(j, x, nu)
def left6(th):
    """orders 1,2,3,4,4,5,5,6,6,6 (11 stages with stage 1). th = (c, x6, x7, x8, s8, x10, x11, s11)"""
    c, x6, x7, x8, s8, x10, x11, s11 = th; o = Opening(6, c)
    o.move(4, x6); o.move(5, x7); o.move(5, x8, (s8,))
    x9 = o.newroot(6, [mp.mpf(0), x8]); o.move(6, x9); o.move(6, x10); o.move(6, x11, (s11,))
    return o
if __name__ == '__main__':
    mp.mp.dps = 40
    o = left6([mp.mpf(x) for x in ('0.7', '0.3', '0.45', '0.2', '0.6', '0.83', '0.11', '-0.4')])
    print([len(o.U[j]) for j in range(1, 7)], [(j, mp.nstr(x, 6) if x else None) for j, x, _ in o.log])
