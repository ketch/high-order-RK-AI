"""All rooted trees on an enclosure of a tableau (consistency test, not part of the proof).  Own arithmetic: a vector is a list of integers (units 2^-p)
with one radius that bounds the error of every entry.  A tree is caterpillar-like ("cat") if every vertex has at most one child that is not a leaf."""
import itertools
def evaluate(A, b, p_in, top, p=640, extra=0):
    """A, b: balls (m, r) in units 2^-p_in.  Residuals gamma b Phi - 1 for orders 1..top; then `extra` trees of order top+1 with >= 2 subtrees at the root.
    Returns {order: [trees cat, excluding 0, other trees, excluding 0, largest bound]}"""
    n = len(b); one = 1 << p; sh = p_in-p; assert sh >= 0
    low = lambda x: (x.m >> sh, (x.r >> sh)+2)
    Am = [[low(A[i][j]) for j in range(i+1)] for i in range(n)]; rA = max(r for row in Am for m, r in row); Am = [[m for m, r in row] for row in Am]
    norm = max(sum(abs(m) for m in row) for row in Am)+n*rA
    bm = [low(x) for x in b]; rb = max(r for m, r in bm); bm = [m for m, r in bm]; nb = sum(map(abs, bm))+n*rb
    def prod(u, v):
        (x, rx), (y, ry) = u, v; return [a*c >> p for a, c in zip(x, y)], ((max(map(abs, x))*ry+max(map(abs, y))*rx+rx*ry) >> p)+2
    def mat(u): x, rx = u; return [sum(map(int.__mul__, row, x)) >> p for row in Am], ((norm*rx+rA*sum(map(abs, x))) >> p)+2     # |sum a x - sum a' x'| <= norm rx + rA sum|x|
    T = []; res = {}; e = ([one]*n, 0)
    def forests(m, hi):
        if m == 0: yield 1, None, 0, True; return
        for i in range(hi, -1, -1):
            o, g, v, leaf, cat = T[i]
            if o <= m:
                for gg, w, nl, ct in forests(m-o, i): yield gg*g, (v if w is None else prod(v, w)), nl+(not leaf), ct and cat
    last = [0]
    for o in range(1, top+1+(extra > 0)):
        new = []; c = res[o] = [0, 0, 0, 0, 0]; F = forests(o-1, len(T)-1)
        if o > top: F = itertools.islice(F, extra)                             # vectors of order `top` are not stored, so these trees have >= 2 subtrees
        for gg, w, nl, ct in F:
            x, rx = w or e; cat = ct and nl <= 1; g = gg*o; s = (sum(map(int.__mul__, bm, x)) >> p)*g-one; r = (((nb*rx+rb*sum(map(abs, x))) >> p)+2)*g
            k = 0 if cat else 2; c[k] += 1; c[k+1] += abs(s) > r; c[4] = max(c[4], abs(s)+r)
            if o < top: new.append((o, g, mat((x, rx)), o == 1, cat))
        T += new
    return res
