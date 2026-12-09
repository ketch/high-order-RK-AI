"""stored17.py FILE...   [N], 110 digits.  Tests of statements about one end (NOTES.md, Section 7).
For each file: d_5..d_9 at the right end and, for order 17 (file name contains p17), at the left end too.
Ends with d_5..d_9 = 5, 7, 9, 11, 14: Piv F_9, dim T_7(15..18), and the identity (U)
   C nu = 2 A nu + f (C-z) u + om A u,   nu = B-mu u, mu = B_16/u_16, z = c_16, f = ka-mu, om = 2 mu-rh,
for the columns and for the polynomials (nu0 = G v0-mu J^2 v0, v0 read off from the column v).  Reader, echelon form and least squares: ../order18_35/stored35.py."""
import sys
from mpmath import mp, mpf, matrix
mp.dps = 110
src = open(__file__.replace('order17_32/stored17.py', 'order18_35/stored35.py')).read().split('for fn in sys.argv')[0]
exec(src)                                                  # read, ech, lsq, N
def end(name, A, c, eta, tol):
    n = len(c); mA = lambda v: [mp.fsum(A[i][j]*v[j] for j in range(i) if A[i][j]) for i in range(n)]; mC = lambda v, s=0: [(t-s)*u for t, u in zip(c, v)]
    pw = [eta]; [pw.append(mC(pw[-1])) for _ in range(9)]; F = []; E = {}
    for k in range(2, 10): F = F+[mA(v) for v in F]+[mC(v) for v in F]+[[s-t/k for s, t in zip(mA(pw[k-1]), pw[k])]]; E[k] = ech(F, tol); F = [v for _, v in E[k]]
    d = [len(E[k]) for k in range(5, 10)]; print(name, 'd_5..d_9 =', d)
    if d != [5, 7, 9, 11, 14]: return
    tail = lambda k, s: [v for i, v in ech([v for _, v in E[k]]+pw[1:k+1], tol) if i >= s]
    print('  Piv F_9 = {2..14,16}:', [i+1 for i, _ in E[9]] == list(range(2, 15))+[16], '  dim T_7(15..18) =', [len(tail(7, s)) for s in range(15, 19)])
    v, = tail(5, 11); x, w = c[14], c[11]; y = c[12] if abs(c[12]-c[13]) < mpf(10)**-25 else w
    u = mA(mA(v)); B = mC(mC(v, x), y); Au, AB = mA(u), mA(B); r, co = lsq(mC(B), [AB, mC(u), u, Au]); ka, rh = co[1], -co[3]
    z = c[15]; mu = B[15]/u[15]; f = ka-mu; om = 2*mu-rh; nu = [a-mu*b for a, b in zip(B, u)]; An = mA(nu)
    e = [a-2*b-f*g-om*h for a, b, g, h in zip(mC(nu), An, mC(u, z), Au)]; print('  (U) columns: relative residual', N(max(map(abs, e))/max(map(abs, mC(nu))), 2), '  f, om =', N(f), N(om), '  nu_17 =', N(nu[16]/max(map(abs, nu)), 3))
    r, co = lsq(v, pw[1:6]+[q for _, q in E[5]]); p = [mpf(0)]+co[:5]
    J = lambda q: [mpf(0)]+[t/(k+1) for k, t in enumerate(q)]
    def L(*t): return [mp.fsum(a*q[k] for a, q in t if k < len(q)) for k in range(max(len(q) for _, q in t))]
    T = lambda q, s=0: L((1, [mpf(0)]+q), (-s, q))
    u0 = J(J(p)); n0 = L((1, T(T(p, x), y)), (-mu, u0)); e = L((1, T(n0)), (-2, J(n0)), (-f, T(u0, z)), (-om, J(u0)))
    print('  (U) polynomials: relative residual', N(max(map(abs, e))/max(map(abs, n0)), 2), ' (v0 from v:', N(r, 2)+')  order 1 at 0:', abs(n0[1]/max(map(abs, n0))) > mpf(10)**-20)
    M = matrix(14, 14); rhs = matrix(14, 1)                  # f1: the row on the stages 2..15, orthogonal to F_9, with entry 1 at 15
    for i, (_, q) in enumerate(E[9][:13]):
        for j in range(13): M[i, j] = q[j+1]
        rhs[i] = -q[14]
    M[13, 13] = rhs[13] = 1; fr = mp.lu_solve(M, rhs); fr = list(fr)[:13]+[mpf(1)]; m = [mp.fsum(a*g for a, g in zip(fr, q[1:15])) for q in pw]
    q = lambda k: k*(k-1)*(m[k]-(x+y)*m[k-1]+x*y*m[k-2]); et = q(5)/m[5]
    print('  (REC) for m_k = f1(t^k), e1 = x+y, e2 = xy, k = 3..9: eta =', N(et, 10), ' largest relative residual', N(max(abs(q(k)/m[k]/et-1) for k in range(3, 10)), 2))
for fn in sys.argv[1:]:
    n, A, b = read(fn); c = [mp.fsum(r) for r in A]; h = max(abs(mp.fsum(b[i]*A[i][j] for i in range(j+1, n))-b[j]*(1-c[j])) for j in range(n)); tol = mp.sqrt(h); s = fn.split('/')[-1]
    end(s+' right end:', [[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)], [1-t for t in reversed(c)], list(reversed(b)), tol)
    if 'p17' in s: end(s+' left end:', A, c, [mpf(1)]*n, tol)
