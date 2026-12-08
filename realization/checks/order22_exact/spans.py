"""Numerical tests at high precision [N] for a tableau with many digits: dimensions of F_k, and all rooted trees through a given order by spans.
S_k = span of the pairs (product of the stage vectors of a forest with k vertices, product of 1/gamma). S_k = T_k + sum S_i*S_j (entrywise),
T_k = {(Au, kappa/k): (u,kappa) in S_(k-1)}. All order conditions of order k+1 hold iff b u = kappa/(k+1) on S_k. Products are bilinear, so spanning sets suffice."""
from flint import arb, arb_mat, ctx
def mg(x): return abs(x)
class Span:
    """echelon basis; rank decisions: after scaling every vector to maximum 1, entries below tol count as 0; the gap is recorded"""
    def __init__(s, tol): s.B, s.p, s.tol, s.lo, s.hi = [], [], tol, arb(0), arb(1)
    def add(s, V):
        V = [[x/m for x in v] for v in V for m in [max(abs(x) for x in v).mid()] if m > s.tol]
        if not V: return
        if s.B:
            M = arb_mat(V); C = arb_mat([[v[p] for p in s.p] for v in V]); V = [list(map(lambda x: x.mid(), r)) for r in (M-C*arb_mat(s.B)).tolist()]
        while V:
            sz = [max(abs(x) for x in v) for v in V]; i = max(range(len(V)), key=lambda i: sz[i])
            if not sz[i] > s.tol: s.lo = max(s.lo, sz[i]); return
            s.hi = min(s.hi, sz[i]); v = V.pop(i); p = max(range(len(v)), key=lambda k: abs(v[k])); e = 1/v[p]; v = [(x*e).mid() for x in v]
            s.B = [[(x-b[p]*y).mid() for x, y in zip(b, v)] for b in s.B]+[v]; s.p.append(p)
            V2 = []
            for u, z in zip(V, sz[:i]+sz[i+1:]):
                if not z > s.tol: s.lo = max(s.lo, z); continue
                q = u[p]; V2.append([(x-q*y).mid() for x, y in zip(u, v)])
            V = V2
def small(x): return x.str(2, radius=False)
def apply(A, V): return (arb_mat([v[:-1] for v in V])*A.transpose()).tolist()
def defects(A, c, kmax, tol):
    """list of Span objects for F_2..F_kmax (columns of words with polynomial 0)"""
    n = len(c); At = arb_mat(A); W = [[arb(1)]*n+[arb(1)]]; F = Span(tol); out = {}
    for h in range(1, kmax+1):
        AV = apply(At, W); N = [[x.mid() for x in r]+[v[-1]/h] for r, v in zip(AV, W)]+[[(x*y).mid() for x, y in zip(c, v)]+[v[-1]] for v in W]
        S = Span(tol); S.add(N); W = S.B
        q = max(range(len(W)), key=lambda i: abs(W[i][-1])); w = W[q]; F.add([[(x-v[-1]/w[-1]*y).mid() for x, y in zip(v[:-1], w[:-1])] for i, v in enumerate(W) if i != q])
        out[h] = ([list(v) for v in F.B], small(min(S.hi, F.hi)), small(max(S.lo, F.lo)))
    return out
def trees(A, b, p, tol, log=print):
    n = len(b); c = [sum(r, arb(0)) for r in A]; At = arb_mat(A); S = {1: [c+[arb(1)]]}; worst = abs(sum(b, arb(0))-1); log('   order 1: defect', small(worst)); res = {1: worst}
    for k in range(1, p+1):
        if k > 1:
            X = Span(tol); X.add([[x.mid() for x in r]+[(v[-1]/k).mid()] for r, v in zip(apply(At, S[k-1]), S[k-1])])
            for j in range(1, k//2+1): X.add([[(x*y).mid() for x, y in zip(u, v)] for u in S[k-j] for v in S[j]])
            S[k] = X.B; gap = (small(X.hi), small(X.lo))
        else: gap = ('-', '-')
        res[k+1] = max(abs(sum((x*y for x, y in zip(b, v)), arb(0))-v[-1]/(k+1)) for v in S[k]); log('   order %d: dim S_%d = %d, max defect on the basis %s, rank gap %s / %s' % (k+1, k, len(S[k]), small(res[k+1]), *gap), flush=True)
    return res
