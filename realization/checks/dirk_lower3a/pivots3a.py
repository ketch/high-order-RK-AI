"""pivots3a.py: the last pivot of F_(j+1) comes after the last pivot of F_j (j+1 <= p-1, F_j != 0), so the last stage of order exactly k+1 comes after the last one of order exactly k.
Test modulo 2^31-1: tableaux sum_m w_m (m steps of the midpoint, trapezoidal or implicit Euler rule), order p, columns and rows (transposed and reversed).
Only tableaux whose words span all columns and rows are used (this is what the proof needs)."""
P = 2**31-1
def inv(x): return pow(x % P, P-2, P)
def reduce_(B, v):
    for q, w in B:
        if v[q]: f = v[q]; v = [(x-f*y) % P for x, y in zip(v, w)]
    return v
def add(B, v):
    v = reduce_(B, v); q = next((i for i, x in enumerate(v) if x), None)
    if q is None: return False
    f = inv(v[q]); B.append((q, [x*f % P for x in v])); return True
def method(rule, M):
    A = []; c = []; z = []; b = []; n = 0
    pts = [m*m if rule != 'euler' else m for m in M]                          # extrapolation in h^2 or h
    for m, x in zip(M, pts):
        w = 1
        for y in pts:
            if y != x: w = w*x % P*inv(x-y) % P
        h = inv(m)
        if rule == 'midpoint': s = m; nodes = [(2*i+1)*h*inv(2) % P for i in range(m)]; wt = [h]*m; a = [[h]*i+[h*inv(2) % P]+[0]*(m-i-1) for i in range(m)]
        elif rule == 'euler': s = m; nodes = [(i+1)*h % P for i in range(m)]; wt = [h]*m; a = [[h]*(i+1)+[0]*(m-i-1) for i in range(m)]
        else: s = m+1; nodes = [i*h % P for i in range(s)]; e = h*inv(2) % P; wt = [e]+[h]*(m-1)+[e]; a = [[0]*s]+[[e]+[h]*(i-1)+[e]+[0]*(s-i-1) for i in range(1, s)]
        for r in A: r.extend([0]*s)
        A += [[0]*n+r for r in a]; c += nodes; b += [w*x % P for x in wt]; n += s
    return A, c, [1]*n, b
def merge0(A, c, z, b):
    """trapezoidal: the stages with node 0 and zero row are one stage"""
    n = len(c); Z = [i for i in range(n) if c[i] == 0]; keep = [0]+[i for i in range(n) if i not in Z]
    return [[sum(A[i][j] for j in Z) % P]+[A[i][j] for j in keep[1:]] for i in keep], [c[i] for i in keep], [1]*len(keep), [sum(b[i] for i in Z) % P]+[b[i] for i in keep[1:]]
def flip(A, c, z, b): n = len(c); return [[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)], [(1-c[n-1-i]) % P for i in range(n)], b[::-1], z[::-1]
def order(A, c, z, b, pmax):
    n = len(c); lev = [(z, [1]+[0]*(pmax+1))]; p = 0
    while p < pmax:
        for v, f in lev:
            if sum(x*y for x, y in zip(b, v)) % P != sum(f[i]*inv(i+1) for i in range(len(f))) % P: return p
        p += 1; lev = [g for v, f in lev for g in (Aa(A, v, f), Dd(c, v, f))]
    return p
def Aa(A, v, f): return [sum(x*y for x, y in zip(r, v)) % P for r in A], [0]+[f[i]*inv(i+1) % P for i in range(len(f)-1)]
def Dd(c, v, f): return [x*y % P for x, y in zip(c, v)], [0]+f[:-1]
def lastpivots(A, c, z, p):
    n = len(c); L = p+2; E = []; add(E, [1]+[0]*(L-1)+z); cur = [([1]+[0]*(L-1), z)]; out = []; dims = []
    for k in range(1, p):
        new = []
        for f, v in cur:
            for g in (Aa(A, v, f), Dd(c, v, f)):
                if add(E, g[1]+g[0]): new.append((g[1], g[0]))
        cur = new                                                             # words of length k modulo shorter ones
        # F_k: combinations with polynomial 0: echelon form by polynomial part first
        B = [];  [add(B, w) for q, w in E]
        F = [w[L:] for q, w in B if q >= L]; R = []; [add(R, v) for v in F]
        out.append(max((q for q, w in R), default=-1)+1); dims.append(len(R))
    col = []; [add(col, w[L:]) for q, w in E]; return out, dims, len(col) == n
tested = bad = 0
for rule in ('midpoint', 'euler', 'trapezoid'):
    for M in ([1, 2, 3], [1, 2, 3, 4], [1, 2, 3, 5], [2, 3, 4], [1, 3, 4, 5], [1, 2, 3, 4, 5], [3, 1, 4, 2], [4, 3, 2, 1]):
        m = method(rule, M)
        if rule == 'trapezoid': m = merge0(*m)
        p = order(*m, 10)
        a = lastpivots(m[0], m[1], m[2], p); r = flip(*m); d = lastpivots(r[0], r[1], r[2], p)
        for name, x in (('columns', a), ('rows', d)):
            ok = all(u < v for u, v in zip(x[0], x[0][1:]) if u); full = a[2] and d[2]
            if full: tested += 1; bad += not ok
            print('%-9s %-16s order %2d, %2d stages, %-7s spans %s  last pivots of F_1.. %s  dims %s%s' % (rule, M, p, len(m[1]), name, full, x[0], x[1], '' if ok else '   NOT INCREASING'))
print('ends with both spans full: %d, violations: %d' % (tested, bad))
