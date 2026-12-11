"""Is beta = 0 an isolated point of the set of beta whose conjugate gamma = beta*e*beta^(-1) has the classical
Hankel profile r(j,k) = min(j,k)+1 (all j + k <= p-1)?  Exact computation over Q.

Tangent test: with gamma(eps X) = e + eps G(X) + O(eps^2), a curve beta(eps) = eps X + O(eps^2) inside the
locus {rank H_{j,k}(gamma) <= rank H_{j,k}(e) for all blocks} must satisfy, for every block,
    Y^T G_{j,k}(X) Z = 0,    Y = basis of the left kernel of H_{j,k}(e), Z = basis of its right kernel
(first-order condition for a rank-preserving deformation).  These are linear in X.  If their only solution is
X = 0, the Zariski tangent space of the locus at 0 is 0, so beta = 0 is an isolated point of the locus [X].
Usage: python3 classical_locus.py <p>
"""
import sys
from fractions import Fraction as F
import catlib as L


class Dual:
    """a + b eps, eps^2 = 0, over Fraction."""
    __slots__ = ('a', 'b')
    def __init__(self, a, b=0):
        self.a = F(a); self.b = F(b)
    def _c(self, o): return o if isinstance(o, Dual) else Dual(o)
    def __add__(self, o): o = self._c(o); return Dual(self.a + o.a, self.b + o.b)
    __radd__ = __add__
    def __sub__(self, o): o = self._c(o); return Dual(self.a - o.a, self.b - o.b)
    def __rsub__(self, o): return self._c(o) - self
    def __mul__(self, o): o = self._c(o); return Dual(self.a * o.a, self.a * o.b + self.b * o.a)
    __rmul__ = __mul__
    def __neg__(self): return Dual(-self.a, -self.b)


def nullspace(M):
    """Right nullspace basis of a Fraction matrix (list of rows)."""
    M = [list(r) for r in M]
    nr = len(M); nc = len(M[0]) if M else 0
    piv = []
    r = 0
    for c in range(nc):
        pr = next((i for i in range(r, nr) if M[i][c] != 0), None)
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        inv = 1 / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(nr):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    basis = []
    for f in [c for c in range(nc) if c not in piv]:
        v = [F(0)] * nc
        v[f] = F(1)
        for i, pc in enumerate(piv):
            v[pc] = -M[i][f]
        basis.append(v)
    return basis


def main(p):
    unk = [t for n in range(2, p) for t in L.cats_of_order(n)]
    e = L.exact(p)
    # G(X) for unit vectors X
    Gs = []
    for t0 in unk:
        beta = {t: Dual(0, 1 if t == t0 else 0) for t in L.all_cats(p)}
        g = L.conjugate(beta, p, one=Dual(1), zero=Dual(0))
        assert all(g[t].a == e[t] for t in e)
        Gs.append({t: g[t].b for t in e})
    rows = []
    for j in range(p):
        for k in range(p - j):
            H, ru, cv = L.hankel(e, j, k)
            Z = nullspace(H)
            Y = nullspace([list(x) for x in zip(*H)])
            if not Z or not Y:
                continue
            for y in Y:
                for z in Z:
                    row = []
                    for G in Gs:
                        val = F(0)
                        for iu, u in enumerate(ru):
                            if y[iu] == 0:
                                continue
                            for iv, v in enumerate(cv):
                                if z[iv] != 0:
                                    val += y[iu] * G[L.word_tree(u + v)] * z[iv]
                        row.append(val)
                    rows.append(row)
    r = L.rank_frac(rows)
    print('p = %d: %d beta unknowns (caterpillars of order 2..p-1), %d tangent conditions, rank %d -> tangent space dim %d'
          % (p, len(unk), len(rows), r, len(unk) - r))


if __name__ == '__main__':
    main(int(sys.argv[1]))
