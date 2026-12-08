# Contains material from D. K. Zhang's RKResearch (Apache License 2.0), modified here; see THIRD_PARTY.md.
"""Joins a first block (front k1, marks of order k1+1) and an end block (front k2) into one tableau.
Cross block (E J - T E) Pi_f and the replacement of the copies of the marks by the marks themselves: D. K. Zhang,
rk_first_overlap_primal_dual_gluing_20261123.md (formulas re-implemented)."""
import numpy as np, mpmath as mp
from mpla import solve, zeros
from endblock import E, I, qw
from prefix import Prefix
M = mp.mpf
def first_block(As, bs, P, a, steers, k, targets, x):
    """tableau of the first block on [0,a] (scaled), Pi_f (rows: coefficients of t^j, j <= k), indices of the marks, error of (S2)"""
    s0 = len(bs); pf = Prefix(P, steers, k, np.array([t/a for t in targets], dtype=object)); sysm, Mr, X, R = pf.system(x); na = len(X); n = s0+1+na
    A = zeros(n, n); A[:s0, :s0] = As; A[s0, :s0] = bs; cs = As.sum(1); ee = lambda i: np.array([M(int(i == j)) for j in range(n)], dtype=object); worst = M(0)
    def seedrow(q): return ee(0) if q == 0 else ee(s0) if q == 1 else np.concatenate([bs*cs**(q-2), zeros(n-s0)])
    addrow = lambda i: np.concatenate([zeros(s0+1), R[i]]) if i < pf.ns else ee(s0+1+i)
    def rowof(t): return seedrow(t[1]) if t[0] == 'seed' else addrow(t[1])
    from mpla import lstsq
    for s, (L, d, ka) in enumerate(sysm):
        co, err = lstsq(np.array([f for _, f in L]).T, d); worst = max(worst, err); m = np.concatenate([zeros(s0+1), Mr[s]]); i = s0+1+s
        A[i] = sum((c*rowof(t) for c, (t, _) in zip(co, L)), zeros(n))+m@A-ka*m; A[i, i] += ka
        worst = max(worst, abs(A[i].sum()-X[s]))
    L = pf.avail(x, na, k, X, Mr); F = np.array([f for _, f in L]); Ro = np.array([rowof(t) for t, _ in L]); assert len(L) == k+1, len(L)
    Pi = solve(F, Ro); Pi = np.array([Pi[j]/a**j for j in range(k+1)]); marks = {0: s0}
    return A*a, Pi, [s0]+[s0+1+pf.ns+t for t in range(pf.nt)], worst
def add_single(Af, Pf, nodes):
    """front complete: evaluation stages at arbitrary nodes (physical variable), explicit"""
    n, m = len(Af), len(nodes); A = zeros(n+m, n+m); A[:n, :n] = Af
    for q, t in enumerate(nodes): A[n+q, :n] = I(t, len(Pf))@Pf; assert abs(A[n+q].sum()-t) < M(10)**(-mp.mp.dps//3)
    return A, np.concatenate([Pf, zeros(len(Pf), m)], 1), [n+q for q in range(m)]
def join(Af, Pf, markidx, marknodes, core, tol):
    """marknodes: physical nodes of the marks"""
    L0, Pr, lab, nodes = core['A'], core['Pi'], list(core['lab']), core['nodes']; K = len(nodes)-2; n0 = len(lab); kr = len(Pr); W = qw(nodes)
    need = [l for l in range(1, K+1) if l not in core['means']]; mk = []
    for l in need:
        i = min(range(len(marknodes)), key=lambda i: abs(marknodes[i]-(1-nodes[l]))); assert abs(marknodes[i]-(1-nodes[l])) < tol; mk.append(markidx[i])
    assert sorted(mk) == sorted(markidx)
    n2 = n0+len(need); L = zeros(n2, n2); L[:n0, :n0] = L0
    for q, l in enumerate(need):                       # copies of the marks, last in reflected order, zero columns
        old = [s for s in range(n0) if lab[s] == l]; L[n0+q, :n0] = (len(old)+1)*(I(nodes[l], kr)@Pr)-sum([L0[s] for s in old], zeros(n0)); lab.append(l)
    w = np.array([W[l]/lab.count(l) for l in lab], dtype=object); assert min(abs(v) for v in w) > 0
    T = zeros(n2, n2)
    for i in range(n2):
        for j in range(i+1): T[i, j] = w[n2-1-j]*L[n2-1-j, n2-1-i]/w[n2-1-i]
    x = np.array([1-nodes[l] for l in lab[::-1]], dtype=object); n1 = len(Af); k1 = len(Pf); Ev = np.array([E(v, k1) for v in x]); Jv = np.array([I(v, k1) for v in x])
    A = zeros(n1+n2, n1+n2); A[:n1, :n1] = Af; A[n1:, n1:] = T; A[n1:, :n1] = (Jv-T@Ev)@Pf; b = np.concatenate([zeros(n1), w[::-1]])
    if not any(l == K+1 for l in lab): b[0] = W[K+1]
    # merge: copy q is stage n1 + (n2-1-(n0+q))
    rem = []; err = M(0)
    for q, m in enumerate(mk):
        i = n1+n2-1-(n0+q); err = max(err, max(abs(v) for v in A[i]-A[m])); rem.append((i, m))
    for i, m in rem: A[:, m] += A[:, i]; b[m] += b[i]
    keep = [i for i in range(n1+n2) if i not in [r[0] for r in rem]]
    A, b = A[np.ix_(keep, keep)], b[keep]; up = max((abs(A[i, j]) for i in range(len(b)) for j in range(i+1, len(b))), default=M(0)); assert up == 0 or up < tol, mp.nstr(up, 5)
    return A, b, err
