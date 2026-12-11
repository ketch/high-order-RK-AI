"""addstage.py: which (a, c) allow a new last stage of order >= k (row orthogonal to F_k), optionally killing K9?
Dual (row) form as in ../lower2/open.cpp: new row r = e_new + x, r(C-c) = sum be_i rho_i, r(A-a) = sum al_i rho_i (rho: basis
of R_(k-1) on the old stages), moment equations r(c^(l+1)) - (l+1) a r(c^l) = (l+1) sum al_i rho_i(c^l), l = 1..k-1,
and r(K9) = 0 if KO.  Linear for fixed (a, c).  Exact modulo P.
python3 addstage.py DUMPFILE k [K] [truncate]   K = 1: require r(K9) = 0;  truncate = number of stages to keep (control)"""
import sys
import modtools as M
K9 = [0, 1, -44, 616, -4004, 14014, -28028, 32032, -19448, 4862]
def pairs(T, k, useK, Fs=None):
    P, n = T.P, T.n; Fs = Fs or T.F(k)
    rho = T.rows(Fs[k-1], n)                      # rows on stages 2..n (all old stages) orthogonal to F_(k-1)
    u = len(rho); ok = []
    pw = lambda x, m: pow(x, m, P)
    for a in range(P):
        for c in range(P):
            same = [j for j in range(1, n) if T.c[j] == c]; e = len(same); N = 2*u + e   # unknowns be(u), al(u), free r_j
            # r_j = sum be_i rho_i[j]/(c_j-c) for c_j != c, free for c_j == c; r_new = 1
            coef = {}   # r_j as linear form in unknowns: list of length N+1 (last = constant)
            for j in range(1, n):
                v = [0]*(N+1)
                if T.c[j] == c: v[2*u+same.index(j)] = 1
                else:
                    d = M.inv(T.c[j]-c, P)
                    for i in range(u): v[i] = rho[i][j]*d % P
                coef[j] = v
            S = []
            for j in same:
                v = [0]*(N+1)
                for i in range(u): v[i] = rho[i][j] % P
                S.append(v)
            def rmom(m):     # r(c^m) as a linear form
                v = [0]*(N+1); v[N] = pw(c, m)
                for j in range(1, n):
                    f = pw(T.c[j], m)
                    if f: v = [(x + f*y) % P for x, y in zip(v, coef[j])]
                return v
            for l in range(1, k):
                v1, v2 = rmom(l+1), rmom(l); v = [(x - (l+1)*a*y) % P for x, y in zip(v1, v2)]
                for i in range(u): v[u+i] = (v[u+i] - (l+1)*sum(rho[i][j]*pw(T.c[j], l) for j in range(n))) % P
                S.append(v)
            if useK:
                v = [0]*(N+1)
                for m in range(1, 10):
                    w = rmom(m); v = [(x + K9[m]*y) % P for x, y in zip(v, w)]
                S.append(v)
            # consistency: rank of [S without last col] == rank of S (constant on the right: equations are lin + const = 0)
            Ah = [row[:N] for row in S]; R1 = len(M.rref(Ah, P, N)[0]) if N else 0
            R2 = len(M.rref(S, P, N+1)[0])
            if R1 == R2: ok.append((a, c, N-R1))
    return ok
if __name__ == '__main__':
    fn, k = sys.argv[1], int(sys.argv[2]); useK = len(sys.argv) > 3 and sys.argv[3] == '1'; tr = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    for P, A, c in M.read_dumps(fn):
        if tr: A = [row[:tr] for row in A[:tr]]; c = c[:tr]
        T = M.Tab(P, A, c); ok = pairs(T, k, useK)
        info = ''
        if tr and len(c) < len(M.read_dumps(fn)[0][2]): pass
        print('n=%d pairs (a,c,freedim) allowing a stage of order >= %d%s: %d %s' % (T.n, k, ' killing K9' if useK else '', len(ok), ok[:12]), flush=True)

def build(T, k, a, c, useK, rnd=1):
    """one solution (random free parameters) for (a, c): returns the new Tab with n+1 stages, and the row r"""
    import random; random.seed(rnd)
    P, n = T.P, T.n; Fs = T.F(k); rho = T.rows(Fs[k-1], n); u = len(rho)
    same = [j for j in range(1, n) if T.c[j] == c]; e = len(same); N = 2*u + e
    coef = {}
    for j in range(1, n):
        v = [0]*(N+1)
        if T.c[j] == c: v[2*u+same.index(j)] = 1
        else:
            d = M.inv(T.c[j]-c, P)
            for i in range(u): v[i] = rho[i][j]*d % P
        coef[j] = v
    S = []
    for j in same:
        v = [0]*(N+1)
        for i in range(u): v[i] = rho[i][j] % P
        S.append(v)
    def rmom(m):
        v = [0]*(N+1); v[N] = pow(c, m, P)
        for j in range(1, n):
            f = pow(T.c[j], m, P)
            if f: v = [(x + f*y) % P for x, y in zip(v, coef[j])]
        return v
    for l in range(1, k):
        v1, v2 = rmom(l+1), rmom(l); v = [(x - (l+1)*a*y) % P for x, y in zip(v1, v2)]
        for i in range(u): v[u+i] = (v[u+i] - (l+1)*sum(rho[i][j]*pow(T.c[j], l, P) for j in range(n))) % P
        S.append(v)
    if useK:
        v = [0]*(N+1)
        for m in range(1, 10):
            w = rmom(m); v = [(x + K9[m]*y) % P for x, y in zip(v, w)]
        S.append(v)
    # solve S[:, :N] z = -S[:, N]
    R, piv = M.rref(S, P, N+1)
    if N in piv: return None
    z = [random.randrange(P) for _ in range(N)]
    for i, pc in reversed(list(enumerate(piv))):
        z[pc] = (-R[i][N] - sum(R[i][j]*z[j] for j in range(N) if j != pc)) % P
    be, al = z[:u], z[u:2*u]
    r = [0]*(n+1); r[n] = 1
    for j in range(1, n): r[j] = (sum(coef[j][t]*z[t] for t in range(N)) + coef[j][N]) % P
    # new row of A: (rA)_j = a r_j + sum al_i rho_i[j]  =>  a_new_j = that - sum_(1<=i<n) r_i a_ij
    An = [0]*(n+1); An[n] = a
    for j in range(1, n):
        An[j] = (a*r[j] + sum(al[i]*rho[i][j] for i in range(u)) - sum(r[i]*T.A[i][j] for i in range(j, n))) % P
    An[0] = (c - sum(An[1:])) % P
    A2 = [row + [0] for row in T.A] + [An]; c2 = T.c + [c]
    return M.Tab(P, A2, c2), r
def wordrank(T):
    P, n = T.P, T.n; B = []; todo = [[1]*n]; basis = []
    while todo:
        v = todo.pop(); R = M.rref(basis + [v], P, n)[0]
        if len(R) > len(basis): basis = R; todo += [T.mA(v), T.mC(v)]
    return len(basis)
