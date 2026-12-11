"""Checker A, end profiles: per-stage orders at both ends of a stored explicit RK method (numerical, mpmath).

Start end:  F_k  = span{ w(A,C) mu_j 1 : j + |w| <= k },   mu_j 1 = A c^(j-1) - c^j / j        (columns)
Finish end: hF_k = span{ b muh_j w(A,C) : j + |w| <= k },  b muh_j = b C^(j-1) A - b (I - C^j) / j (rows)
(writeup/proof/short_proofs.tex, Section 3: the defect spaces; d_k = dim F_k, resp. dim hF_k.)

Order of a stage (Lemma A of realization/growth_measure/NOTES.md, applied to the end as a system):
 h_m < k  iff  m is a pivot of the defect space at level k. Pivots are first nonzero positions at the start end and
 last nonzero positions at the finish end (the finish end, reflected, numbers the stages from the last one).
 Pivot test by ranks of coordinate restrictions (singular values, cut at the largest gap below 1e-20).
Printed per stage: index, node c, weight b, start order, finish order (">=K" if never a pivot up to K), and the
smallest kept / largest dropped singular value over all rank decisions.
Usage: python3 stageorders.py FILE K [dps=150]
"""
import sys
import mpmath as mp
sys.path.insert(0, __file__.rsplit('/', 1)[0] if '/' in __file__ else '.')
from endsvd import setup, norm, dot, cut_position

def svals(rows, cols):
    if not rows or not cols:
        return []
    M = mp.matrix(len(rows), len(cols))
    for i, r in enumerate(rows):
        for j, cc in enumerate(cols):
            M[i, j] = r[cc]
    S = mp.svd_r(M, compute_uv=False)
    return sorted([S[i] for i in range(len(S))], reverse=True)

GAP = {'kept': mp.mpf(1), 'drop': mp.mpf(0)}

def rank_of(rows, cols):
    """rows are orthonormal vectors of norm 1, so the singular values of the restriction are absolute."""
    s = svals(rows, cols)
    if not s:
        return 0
    r = cut_position(s)
    if r > 0: GAP['kept'] = min(GAP['kept'], s[r - 1])
    if r < len(s): GAP['drop'] = max(GAP['drop'], s[r])
    return r

def orthobasis(vecs, Q, m):
    """add vecs to the orthonormal list Q (SVD of the projected, normalized vectors); return the new directions."""
    proj = []
    for y in vecs:
        ny = norm(y)
        if ny == 0: continue
        y = [t / ny for t in y]
        for _ in range(2):
            for q in Q:
                d = dot(y, q); y = [y[t] - d * q[t] for t in range(m)]
        proj.append(y)
    if not proj:
        return []
    M = mp.matrix(m, len(proj))
    for j, y in enumerate(proj):
        for t in range(m):
            M[t, j] = y[t]
    U, S, V = mp.svd_r(M, full_matrices=False, compute_uv=True)
    order = sorted(range(len(S)), key=lambda i: -S[i])
    s = [S[i] for i in order]
    r = cut_position(s)
    if r > 0: GAP['kept'] = min(GAP['kept'], s[r - 1])
    if r < len(s): GAP['drop'] = max(GAP['drop'], s[r])
    new = [[U[t, order[i]] for t in range(m)] for i in range(r)]
    Q.extend(new)
    return new

def defect_spaces(A, b, c, K, side):
    m = len(c)
    if side == 'start':
        opA = lambda v: [mp.fsum(A[i][j] * v[j] for j in range(i)) for i in range(m)]
        def mu(j):  # A c^(j-1) - c^j/j
            cj1 = [c[i] ** (j - 1) for i in range(m)]
            Ac = opA(cj1)
            v = [Ac[i] - c[i] ** j / j for i in range(m)]
            return v, norm(Ac) + norm([c[i] ** j / j for i in range(m)])
    else:
        opA = lambda v: [mp.fsum(A[i][j] * v[i] for i in range(j + 1, m)) for j in range(m)]
        def mu(j):  # b C^(j-1) A - b (I - C^j)/j
            bc = [b[i] * c[i] ** (j - 1) for i in range(m)]
            bcA = opA(bc)
            v = [bcA[i] - b[i] * (1 - c[i] ** j) / j for i in range(m)]
            return v, norm(bcA) + norm([b[i] * (1 - c[i] ** j) / j for i in range(m)])
    opC = lambda v: [c[i] * v[i] for i in range(m)]
    Q = []; N = []; spaces = []; munorm = []
    for k in range(1, K + 1):
        cand = [op(x) for x in N for op in (opA, opC)]
        mk, scale = mu(k); rel = norm(mk) / scale; munorm.append(rel)
        if rel > mp.mpf('1e-40'):
            cand.append(mk)
        N = orthobasis(cand, Q, m)
        spaces.append([list(q) for q in Q])
    return spaces, munorm

def pivots(basis, m, side):
    piv = []
    if not basis:
        return piv
    if side == 'start':   # first nonzero: rank(coords <= i) - rank(coords < i)
        prev = 0
        for i in range(m):
            r = rank_of(basis, list(range(i + 1)))
            if r > prev: piv.append(i)
            prev = r
    else:                 # last nonzero: rank(coords >= i) - rank(coords > i)
        prev = 0
        for i in reversed(range(m)):
            r = rank_of(basis, list(range(i, m)))
            if r > prev: piv.append(i)
            prev = r
    return sorted(piv)

def main():
    fn, K = sys.argv[1], int(sys.argv[2])
    dps = 150
    for a in sys.argv[3:]:
        if a.startswith('dps='): dps = int(a[4:])
    mp.mp.dps = dps
    n, A, b, c, info = setup(fn)
    print('file %s  stages=%d  K=%d  dps=%d' % (fn.split('/')[-1], n, K, dps))
    orders = {}
    for side in ('start', 'finish'):
        spaces, munorm = defect_spaces(A, b, c, K, side)
        print('%-6s d_k = dim of defect space, k=1..%d: %s' % (side, K, ' '.join(str(len(s)) for s in spaces)))
        print('%-6s |mu_k| (relative norm of the k-th simplifying-assumption defect; < 1e-40 counts as 0): %s' % (side, ' '.join(mp.nstr(x, 2) for x in munorm)))
        h = [None] * n
        for k in range(1, K + 1):
            pv = pivots(spaces[k - 1], n, side)
            assert len(pv) == len(spaces[k - 1]), (side, k, len(pv), len(spaces[k - 1]))
            for i in pv:
                if h[i] is None: h[i] = k - 1
        orders[side] = h
        cnt = {}
        for x in h: cnt[x] = cnt.get(x, 0) + 1
        print('%-6s number of stages of order j: %s' % (side, ', '.join('%s:%d' % ('>=%d' % K if j is None else j, cnt[j]) for j in sorted(cnt, key=lambda x: 99 if x is None else x))))
    print('stage  c_i                b_i         start-order  finish-order   equal nodes (|c_i - c_j| < 1e-40)')
    for i in range(n):
        eq = [j + 1 for j in range(n) if j != i and abs(c[i] - c[j]) < mp.mpf('1e-40')]
        f = lambda x: '>=%d' % K if x is None else str(x)
        print('%4d  %-18s %-11s %6s %12s     %s' % (i + 1, mp.nstr(c[i], 12), mp.nstr(b[i], 3), f(orders['start'][i]), f(orders['finish'][i]), eq if eq else ''))
    print('rank decisions: smallest kept singular value %s, largest dropped %s' % (mp.nstr(GAP['kept'], 3), mp.nstr(GAP['drop'], 3)))

if __name__ == '__main__':
    main()
