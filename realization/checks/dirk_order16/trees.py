"""Residuals gamma(tau) b Phi(tau) - 1 for all rooted trees, with rigorous error bounds.  Consistency test and negative controls; not part of the proof.
A vector is (list of integers in units 2^-Q, one radius for all entries)."""
from interval import P


def residuals(A, b, top, beyond=0, Q=560):
    """A (lower triangular), b: lists of Num.  Returns {order: [number of trees, number whose residual excludes 0, largest bound of |residual|]}; with beyond > 0
    the key top+1 holds the first `beyond` trees of order top+1 that have at least two subtrees at the root"""
    n = len(b); one = 1 << Q; sh = P-Q; cut = lambda x: (x.m >> sh, (x.r >> sh)+2)
    Ai = [[cut(A[i][j]) for j in range(i+1)] for i in range(n)]; ra = max(r for row in Ai for _, r in row); Am = [[m for m, _ in row] for row in Ai]
    nA = max(sum(map(abs, row)) for row in Am)+n*ra; bb = [cut(x) for x in b]; rb = max(r for _, r in bb); bm = [m for m, _ in bb]; nb = sum(map(abs, bm))+n*rb
    bA = [sum(bm[i]*Am[i][j] for i in range(j, n)) >> Q for j in range(n)]; rbA = ((rb*max(sum(abs(Am[i][j]) for i in range(j, n)) for j in range(n))+ra*nb+n*ra*rb) >> Q)+2; nbA = sum(map(abs, bA))+n*rbA
    def times(u, v): (x, p), (y, q) = u, v; return [s*t >> Q for s, t in zip(x, y)], ((max(map(abs, x))*q+max(map(abs, y))*p+p*q) >> Q)+2
    def image(u): x, p = u; return [sum(map(int.__mul__, row, x)) >> Q for row in Am], ((nA*p+ra*sum(map(abs, x))) >> Q)+2
    def dot(w, rw, nw, u): x, p = u; return sum(map(int.__mul__, w, x)) >> Q, ((nw*p+rw*sum(map(abs, x))) >> Q)+2
    T = [[] for _ in range(top+2)]; unit = ([one]*n, 0); out = {}                # T[o]: (gamma, A * product of the subtrees)
    def forests(m, o, i, cur, g):
        """multisets of trees with m vertices in all; the next tree is at most (o, i) in the order by (order, index)"""
        if m == 0: yield cur, g; return
        for p in range(min(o, m), 0, -1):
            L = T[p]
            for j in range(i if p == o else len(L)-1, -1, -1):
                h, v = L[j]; yield from forests(m-p, p, j, v if cur is None else times(cur, v), g*h)
    for o in range(1, top+2):
        if o == top+1 and not beyond: break
        cnt = out[o] = [0, 0, 0]
        def note(w, rw, nw, u, g):
            s, r = dot(w, rw, nw, u); s = s*g-one; r = r*g; cnt[0] += 1; cnt[1] += abs(s) > r; cnt[2] = max(cnt[2], abs(s)+r)
        if o <= top and o > 2:                                                # one subtree, of order o-1: b A (product), products kept from the last round
            for g, u in last: note(bA, rbA, nbA, u, g*o)
        keep = []; big = o-1 if o <= 2 else o-2                                # all other trees: subtrees of order <= o-2
        for cur, g in forests(o-1, big, len(T[big])-1 if big else 0, None, 1):
            u = cur or unit; note(bm, rb, nb, u, g*o); keep.append((g*o, u)) if o < top else None
            if o > top and cnt[0] >= beyond: break
        if o < top:                                                           # products of all trees of order o (needed for order o+1), and their images under A
            if o > 2: keep += [(g*o, v) for g, v in T[o-1]]
            last = keep
            if o < top-1 or beyond: T[o] = [(g, image(u)) for g, u in keep]
    return out
