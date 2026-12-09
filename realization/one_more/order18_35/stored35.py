"""stored35.py FILE...  [N], 110 digits.  Right ends with d_5..d_9 = 5, 7, 9, 11, 14: test of the local statements of NOTES.md, Sections 3 to 5.
Reader and elimination copied from ../../checks/growth12a/stored12.py.  v: the column of E_5 that vanishes on the stages 1..11."""
import sys
from mpmath import mp, mpf, matrix
mp.dps = 110
def read(fn):
    a, b = [], []
    for l in open(fn):
        w = l.split()
        if w and w[0] == 'a': a.append((int(w[1]), int(w[2]), mpf(w[3])))
        elif w and w[0] == 'b': b.append((int(w[1]), mpf(w[2])))
    n = max(i for i, _ in b); A = [[mpf(0)]*n for _ in range(n)]; B = [mpf(0)]*n
    for i, j, v in a: A[i-1][j-1] = v
    for i, v in b: B[i-1] = v
    return n, A, B
def ech(V, tol):
    V = [[t/max(map(abs, v)) for t in v] for v in V if max(map(abs, v)) > tol]; out = []; n = len(V[0])
    for i in range(n):
        if not V: break
        j = max(range(len(V)), key=lambda r: abs(V[r][i]))
        if abs(V[j][i]) <= tol: continue
        p = V.pop(j); p = [t/p[i] for t in p]; V = [[t-v[i]*s for t, s in zip(v, p)] for v in V]; V = [[mpf(0)]*(i+1)+v[i+1:] for v in V if max(map(abs, v[i+1:]), default=0) > tol]; out.append((i, p))
    return out
def lsq(target, cols):
    M = matrix(len(target), len(cols))
    for j, r in enumerate(cols):
        for i, t in enumerate(r): M[i, j] = t
    x = mp.lu_solve(M, matrix(target)); e = M*x-matrix(target); return max(abs(t) for t in e)/max(abs(t) for t in target), list(x)
N = lambda v, k=6: mp.nstr(v, k)
for fn in sys.argv[1:]:
    n, A0, b = read(fn); c0 = [mp.fsum(r) for r in A0]; A = [[A0[n-1-j][n-1-i] for j in range(n)] for i in range(n)]; c = [1-t for t in reversed(c0)]; eta = list(reversed(b))
    h = max(abs(mp.fsum(b[i]*A0[i][j] for i in range(j+1, n))-b[j]*(1-c0[j])) for j in range(n)); tol = mp.sqrt(h)
    mA = lambda v: [mp.fsum(A[i][j]*v[j] for j in range(i) if A[i][j]) for i in range(n)]; mC = lambda v, s=0: [(t-s)*u for t, u in zip(c, v)]
    pw = [eta]; [pw.append(mC(pw[-1])) for _ in range(9)]; F = []; E = {}
    for k in range(2, 10): F = F+[mA(v) for v in F]+[mC(v) for v in F]+[[s-t/k for s, t in zip(mA(pw[k-1]), pw[k])]]; E[k] = ech(F, tol); F = [v for _, v in E[k]]
    print(fn.split('/')[-1], [len(E[k]) for k in range(5, 10)], 'pivots of F_9:', [i+1 for i, _ in E[9]])
    if [len(E[k]) for k in range(5, 10)] != [5, 7, 9, 11, 14]: continue
    def tail(k, s):                                       # columns of E_k that vanish on the stages 1..s
        B = ech([v for _, v in E[k]]+pw[1:k+1], tol); return [v for i, v in B if i >= s]
    v, = tail(5, 11); x = c[14]; w = c[11]; y = c[12] if abs(c[12]-c[13]) < mpf(10)**-25 else w
    o = mA(v); u = mA(o); B = mC(mC(v, x), y); Au = mA(u); AB = mA(B); z0 = max(map(abs, B[:15]+u[:15]))/max(map(abs, B))
    print('  x, y =', N(x), N(y), ' B, u on 1..15:', N(z0, 2), ' dims T_7(15), T_7(16):', len(tail(7, 15)), len(tail(7, 16)), ' T_8(15..21):', [len(tail(8, s)) for s in range(15, 22)])
    r, co = lsq(mC(B), [AB, mC(u), u, Au]); ka, mb, m4 = co[1:]; bb = -mb; ze = -m4-4
    print('  (R3): residual', N(r, 2), ' coefficient of AB:', N(co[0], 12), ' kappa, b, zeta =', N(ka), N(bb), N(ze))
    A2u, A2B = mA(Au), mA(AB); rhs = [s-ka*t+bb*p+(4+ka+ze)*q for s, t, p, q in zip(mC(AB), mC(Au), Au, A2u)]
    print('  (R4): residual', N(max(abs(3*s-t) for s, t in zip(A2B, rhs))/max(map(abs, A2B)), 2))
    for q, nm in ((u, 'u'), (B, 'B')): print('  Z'+nm+' = 0: residual', N(max(abs(r1-r2+r3) for r1, r2, r3 in zip(mA(mA(q)), mC(mA(q)), mA(mC(q))))/max(map(abs, mA(mC(q)))), 2), end='')
    z = c[15]; print('\n  stage 16: u', N(u[15]), ' c B-(kappa c-b)u:', N((z*B[15]-(ka*z-bb)*u[15])/B[15], 2), ' G(c_16) =', N((z-x)*(z-y)))
    print('  nodes 16..21:', [N(c[i], 8) for i in range(15, 21)], ' couplings |a_ij| among 16..20:', {(i+1, j+1): N(abs(A[i][j]), 2) for i in range(16, 20) for j in range(15, i) if abs(A[i][j]) > mpf(10)**-25})
