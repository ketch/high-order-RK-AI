"""stored12.py FILE...  [N], 110 digits, own code.  Right ends (transposed, reversed; needs bA = b(1-C)) of stored methods with d_5..d_9 = 5, 7, 9, 11, 14.
The statements of growth12, 4.2 to 4.6 (stages up to 16) and the normal form (5.1) need d_9 = 14 only, not d_10 = 16, so they must hold here.  They could fail.
Checked: orders of the stages 11..16 = 7 7 8 8 9 8;  f1 spans R_9(15) (null space of the columns of F_9 on the stages 2..15);  x = c_15, w = c_12, y = the other node of 12, 13, 14:
 (S1) {c_13,c_14} = {x,w}, y = w, or (S2) c_13 = c_14 = y, x = w;  rows f1(C-x)(C-y) = eta f1 A^2;  f1, f1A, f1(C-x), f1A^2, f1(C-x)A independent.  Control: the same with another y."""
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
    """column echelon by stages; returns [(pivot stage index, vector)]; gap = (smallest accepted, largest rejected)"""
    V = [[t/max(map(abs, v)) for t in v] for v in V if max(map(abs, v)) > tol]; out = []; n = len(V[0])
    for i in range(n):
        if not V: break
        j = max(range(len(V)), key=lambda r: abs(V[r][i]))
        if abs(V[j][i]) <= tol: continue
        p = V.pop(j); p = [t/p[i] for t in p]; V = [[t-v[i]*s for t, s in zip(v, p)] for v in V]; V = [[mpf(0)]*(i+1)+v[i+1:] for v in V if max(map(abs, v[i+1:]), default=0) > tol]; out.append((i, p))
    return out
def rownull(F, m, tol):
    """rows on the stages 2..m (index 1..m-1) orthogonal to the columns F (echelon form)"""
    W = [([c for c in v[1:m]], i-1) for i, v in F if i < m]; piv = [i for _, i in W]
    for a in range(len(W)-1, -1, -1):                                    # reduce: each vector 0 at the other pivots
        v, i = W[a]
        for b in range(a):
            u, j = W[b]; f = u[i]
            if f: W[b] = ([s-f*t for s, t in zip(u, v)], j)
    out = []
    for c in range(m-1):
        if c in piv: continue
        r = [mpf(0)]*(m-1); r[c] = mpf(1)
        for v, i in W: r[i] = -v[c]
        out.append(r)
    return out
def lsq(target, rows):
    """residual and coefficients of target in <rows>"""
    M = matrix(len(target), len(rows))
    for j, r in enumerate(rows):
        for i, t in enumerate(r): M[i, j] = t
    x = mp.lu_solve(M, matrix(target)); e = M*x-matrix(target); return max(abs(t) for t in e)/max(abs(t) for t in target), list(x)
for fn in sys.argv[1:]:
    n, A0, b = read(fn); c0 = [mp.fsum(r) for r in A0]; A = [[A0[n-1-j][n-1-i] for j in range(n)] for i in range(n)]; c = [1-t for t in reversed(c0)]; eta = list(reversed(b))
    h = max(abs(mp.fsum(b[i]*A0[i][j] for i in range(j+1, n))-b[j]*(1-c0[j])) for j in range(n)); tol = mp.sqrt(h)
    mA = lambda v: [mp.fsum(A[i][j]*v[j] for j in range(i) if A[i][j]) for i in range(n)]; mC = lambda v: [s*t for s, t in zip(c, v)]
    pw = [eta]; [pw.append(mC(pw[-1])) for _ in range(10)]; F = []; E = {}
    for k in range(2, 11): F = F+[mA(v) for v in F]+[mC(v) for v in F]+[[s-t/k for s, t in zip(mA(pw[k-1]), pw[k])]]; E[k] = ech(F, tol); F = [v for _, v in E[k]]
    d = [len(E[k]) for k in range(5, 11)]; piv = {k: {i+1 for i, _ in E[k]} for k in E}; order = {s: max([1]+[k for k in E if s not in piv[k]]) for s in range(2, 25)}
    print(fn.split('/')[-1], 'right end: d_5..d_10 =', d, ' defect of bA = b(1-C): 1e%d' % int(mp.log10(h)), ' orders of the stages 9..18 (10 means >= 10):', [order[s] for s in range(9, 19)])
    if d[:5] != [5, 7, 9, 11, 14]: continue
    R = rownull(E[9], 15, tol); assert len(R) == 1; f1 = R[0]; m = 14
    rA = lambda r: [mp.fsum(r[i]*A[i+1][j+1] for i in range(j+1, m)) for j in range(m)]; rC = lambda r, s: [t*(c[i+1]-s) for i, t in enumerate(r)]
    n_ = {s: c[s-1] for s in range(11, 18)}; eq = lambda s, t: abs(s-t) < mpf(10)**-25; x, w = n_[15], n_[12]
    if eq(n_[13], n_[14]): kind = 'S2'; y = n_[13]; good = eq(x, w) and not eq(y, w)
    else: kind = 'S1'; y = w; good = (eq(n_[13], x) and eq(n_[14], w)) or (eq(n_[13], w) and eq(n_[14], x)); good = good and not eq(x, w)
    s2 = rA(rA(f1)); lhs = rC(rC(f1, x), y); res, (eta_,) = lsq(lhs, [s2]); ctl, _ = lsq(rC(rC(f1, x), y+mpf(1)/7), [s2])
    g2 = rC(f1, x); B = ech([f1, rA(f1), g2, s2, rA(g2)], mpf(10)**-30)
    print('   type', kind, ' nodes 12..15:', [mp.nstr(n_[s], 8) for s in range(12, 16)], ' pattern of 4.5:', good, '  f1(C-x)(C-y) = eta f1A^2: relative residual', mp.nstr(res, 2), ' eta =', mp.nstr(eta_, 10), ' control (other y):', mp.nstr(ctl, 2), '  independent rows:', len(B))
