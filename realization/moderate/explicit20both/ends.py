"""ends.py FILE N [m_left] [m_right]: kernels U_j at the two ends of a tableau, from the tableau alone [N].
Start end: joint vectors (x, P), x = w(A,C)1, P = w(J,t)1 (degree <= j); U^L_j(m) = {P : (x, P) in E_j with x = 0 on stages 1..m}.
Finish end: joint vectors (y, w), y = b w(A,C), w = row polynomial in s = 1-t (b <-> 1, yA <-> J_s w, yC <-> (1-s) w);
U^R_j(m) = {w : (y, w) in hat-E_j with y = 0 on the last m stages}.   Spans by closure (span of A, C images), mpmath."""
import sys
import mpmath as mp
from mpmath import mpf
mp.mp.dps = 120
def read(f, n):
    A = [[mpf(0)]*n for _ in range(n)]; b = [mpf(0)]*n
    for l in open(f):
        w = l.split()
        if w and w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = mpf(w[3])
        if w and w[0] == 'b': b[int(w[1])-1] = mpf(w[2])
    return A, b, [mp.fsum(r) for r in A]
class Span:
    """incremental basis with full reduction (normalized vectors); tol relative"""
    def __init__(s, tol): s.B = []; s.tol = tol
    def add(s, v):
        sc = max(abs(t) for t in v)
        if sc == 0: return None
        v = [t/sc for t in v]
        for p, u in s.B:
            if v[p]: q = v[p]; v = [a-q*b for a, b in zip(v, u)]
        p = max(range(len(v)), key=lambda i: abs(v[i]))
        if abs(v[p]) < s.tol: return None
        u = [t/v[p] for t in v]; s.B.append((p, u)); return u
def closure(start, ops, jmax, tol):
    """joint vectors of words up to length jmax; returns list per j of the basis vectors (all, accumulated)"""
    S = Span(tol); out = []; front = [start]; S.add(start); allv = [start]
    for j in range(1, jmax+1):
        new = []
        for v in front:
            for op in ops:
                w = op(v)
                if S.add(w) is not None: new.append(w); allv.append(w)
        front = new; out.append(list(allv))
    return out
def nullcomb(M, tol):
    """basis of {c : M c = 0}, M list of rows"""
    if not M: return None
    A = mp.matrix(M); U, Sg, V = mp.svd_r(A); k = sum(1 for s in Sg if s > tol*Sg[0]) if len(Sg) else 0
    return [[V[i, j] for j in range(V.cols)] for i in range(k, V.rows)]
def kernels(vecs, n, deg, cut):
    """vecs: joint vectors of length n + deg + 1; U = polys of combinations vanishing on the stage indices cut"""
    X = [[v[i] for v in vecs] for i in cut]; P = [[v[n+d] for v in vecs] for d in range(deg+1)]
    if X:
        A = mp.matrix(X); U, Sg, V = mp.svd_r(A, full_matrices=True); k = sum(1 for s in Sg if s > mpf(10)**-60*max(Sg)); C = [V[i, :] for i in range(k, V.rows)]
    else: C = [mp.matrix([[1 if i == j else 0 for j in range(len(vecs))]]) for i in range(len(vecs))]
    W = [[mp.fsum(P[d][j]*c[j] for j in range(len(vecs))) for d in range(deg+1)] for c in C]
    if not W: return []
    M = mp.matrix(W); U, Sg, V = mp.svd_r(M); k = sum(1 for s in Sg if s > mpf(10)**-50*max(Sg)); return [[V[i, d] for d in range(deg+1)] for i in range(k)]
def left_kernels(A, b, c, n, jmax, m):
    D = jmax+1
    def opA(v): x = [mp.fsum(A[i][k]*v[k] for k in range(i)) for i in range(n)]; P = [mpf(0)]+[v[n+d]/(d+1) for d in range(D-1)]; return x+P
    def opC(v): x = [c[i]*v[i] for i in range(n)]; P = [mpf(0)]+[v[n+d] for d in range(D-1)]; return x+P
    start = [mpf(1)]*n + [mpf(1)] + [mpf(0)]*(D-1); cl = closure(start, (opA, opC), jmax, mpf(10)**-70)
    return {j: len(kernels([v[:n]+v[n:n+j+1] for v in cl[j-1]], n, j, list(range(m)))) for j in range(1, jmax+1)}, cl
def right_kernels(A, b, c, n, jmax, m):
    D = jmax+1
    def opA(v): y = [mp.fsum(v[i]*A[i][k] for i in range(k+1, n)) for k in range(n)]; w = [mpf(0)]+[v[n+d]/(d+1) for d in range(D-1)]; return y+w
    def opC(v): y = [v[i]*c[i] for i in range(n)]; w = [v[n+d]-(v[n+d-1] if d else 0) for d in range(D)]; return y+w
    start = list(b) + [mpf(1)] + [mpf(0)]*(D-1); cl = closure(start, (opA, opC), jmax, mpf(10)**-70)
    return {j: len(kernels([v[:n]+v[n:n+j+1] for v in cl[j-1]], n, j, list(range(n-m, n)))) for j in range(1, jmax+1)}, cl
if __name__ == '__main__':
    f, n = sys.argv[1], int(sys.argv[2]); A, b, c = read(f, n); ml = int(sys.argv[3]); mr = int(sys.argv[4]); jm = int(sys.argv[5]) if len(sys.argv) > 5 else 10
    L, _ = left_kernels(A, b, c, n, jm, ml); print("u^L_j after stage", ml, ":", L)
    R, _ = right_kernels(A, b, c, n, jm, mr); print("u^R_j after the last", mr, "stages:", R)
