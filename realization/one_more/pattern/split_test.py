"""Necessary condition of the splitting criterion on the known minimal methods: for every s let U_j(s) = polynomials of the columns in E_j that vanish on stages <= s
and Uh_l(s) = weights of the rows in hat-E_l that vanish on stages > s.  Then <Uh_l,U_j> = 0 for j+l = p-1.  Prints the dimensions.   python3 split_test.py"""
import mpmath as mp
from methods_io import ALL
from spaces import Space, mv, vm, ew
def graded(v0, opA, opC, n, kmax, tol):
    """pairs (vector, polynomial) spanning the words of length <= k, as concatenated vectors; col: J,t ; row: J*,t"""
    L = Space(n+kmax+1, tol); L.add(v0); out = [L.copy()]
    for k in range(1, kmax+1):
        S = out[-1].copy()
        for v in out[-1].B: S.add(opA(v)); S.add(opC(v))
        out.append(S)
    return out
for name, (p, f, dig) in ALL.items():
    A, b = f(); n = len(b); c = [mp.fsum(r) for r in A]; tol = mp.mpf(10)**(-dig*.42); K = p-1; z = mp.mpf(0)
    Jp = lambda q: [z]+[x/(i+1) for i, x in enumerate(q[:-1])]
    def Js(q): r = Jp(q); t = mp.fsum(x/(i+1) for i, x in enumerate(q)); r = [-x for x in r]; r[0] = t; return r
    sh = lambda q: [z]+q[:-1]
    cols = graded([mp.mpf(1)]*n+[mp.mpf(1)]+[z]*K, lambda v: mv(A, v[:n])+Jp(v[n:]), lambda v: ew(c, v[:n])+sh(v[n:]), n, K, tol)
    rws = graded(b+[mp.mpf(1)]+[z]*K, lambda v: vm(v[:n], A)+Js(v[n:]), lambda v: ew(c, v[:n])+sh(v[n:]), n, K, tol)
    def vanish(S, idx):
        M = [v[:] for v in S.B]
        for j in idx:
            if not M: break
            i = max(range(len(M)), key=lambda i: abs(M[i][j]))
            if abs(M[i][j]) < tol: continue
            r = M.pop(i); M = [[x-m[j]/r[j]*y for x, y in zip(m, r)] for m in M]
        T = Space(K+1, tol)
        for m in M: T.add(m[n:])
        return T.B
    print('==', name, 'p-1 =', K); mx = mp.mpf(0)
    for s in range(1, n):
        dims = []
        for j in range(0, K+1):
            U, V = vanish(cols[j], range(s)), vanish(rws[K-j], range(n-1, s-1, -1))
            if U and V: dims.append((j, len(U), len(V))); mx = max([mx]+[abs(mp.fsum(x*y/(i+k+1) for i, x in enumerate(u) for k, y in enumerate(v))) for u in U for v in V])
        print('  split after', s, '(j, dim U_j, dim Uh_{p-1-j}):', dims)
    print('  largest |<Uh,U>|', mp.nstr(mx, 3))
