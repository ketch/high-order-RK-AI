"""Certified rational preparations for the degree-13, degree-28 and degree-29 blocks."""
from pathlib import Path
import sys
from flint import nmod_mat
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "order50"))
from moments import Q, Ji, ev
from tableau import B, BM, assemble, mix

PRIME = 1000000007

def residue(t, p):
    return int(t.numerator) * pow(int(t.denominator), -1, p) % p


def pivots(a):
    T, r = a.rref()
    return [next((j for j in range(T.ncols()) if T[i, j])) for i in range(r)]


class Pair:
    """Two evaluations of a rational matrix: a real enclosure and its reduction modulo PRIME."""

    def __init__(self, b, m):
        self.b = b
        self.m = m

    @classmethod
    def of(cls, ls):
        return cls(BM([[B(t) for t in row] for row in ls]), nmod_mat([[residue(Q(t), PRIME) for t in row] for row in ls], PRIME))

    def sub(self, ii, jj):
        return Pair(BM([[self.b[i, j] for j in jj] for i in ii]), nmod_mat([[int(self.m[i, j]) for j in jj] for i in ii], PRIME))

    def __mul__(self, o):
        return Pair(self.b * o.b, self.m * o.m)

    def __sub__(self, o):
        return Pair(self.b - o.b, self.m - o.m)

    def inverse(self):
        t = self.b.inv()
        assert all((v.is_finite() for row in t.tolist() for v in row))
        return Pair(t, self.m.inv())

    def tr(self):
        return Pair(self.b.transpose(), self.m.transpose())


def stack(rows):
    return Pair(BM([t.b.tolist()[0] for t in rows]), nmod_mat([t.m.tolist()[0] for t in rows], PRIME))


class Realizer:
    """Complete a graded stage system using implicit rational square solves."""

    def __init__(self, s, K, vmin, physical=None):
        self.A, self.R, self.z = assemble(s) if physical is None else physical
        self.nodes = s.nodes[:]
        self.K = K
        self.rows = {j: Pair.of([f[:min(K, k) + 1]]) for j, (k, f, v) in enumerate(s.rows) if k >= K - 1 and v >= vmin}
        assert all((v >= vmin for k, f, v in s.rows if k >= K - 1))
        self.k = {j: s.rows[j][0] for j in self.rows}
        self.evals = {}
        self.forbidden = [j for j, v in enumerate(s.v) if v < vmin]

    def basis(self, grade):
        """Select independent signed rows and a nonsingular square column minor."""
        ids = [j for j in self.rows if self.k[j] >= grade]
        S = stack([self.rows[j].sub([0], range(grade + 1)) for j in ids])
        picks = pivots(S.m.transpose())
        L = S.sub(picks, range(grade + 1))
        cols = pivots(L.m)
        inv = L.sub(range(len(picks)), cols).inverse()
        return ([ids[i] for i in picks], L, cols, inv)

    def append(self, x, k, f, g, m):
        i = len(self.nodes)
        gg = mix(g, self.R, i)
        mm = mix(m, self.R, i)
        assert all(mm[j].is_zero() for j in self.forbidden)
        for j, y in enumerate(self.nodes):
            if y == x:
                assert mm[j].is_zero()
            else:
                mm[j] /= B(x - y)
        a = gg[:]
        for j, w in enumerate(mm):
            if not w.is_zero():
                for h, v in enumerate(self.A[j]):
                    a[h] += w * v
        self.R.append([-v for v in mm] + [B(1)])
        self.z.append(f.b[0, 0] + sum((p * q for p, q in zip(mm, self.z))))
        self.A.append(a)
        self.nodes.append(x)
        self.rows[i] = f
        self.k[i] = k
        return i

    def prep(self, x, T):
        """Fix the first coefficient to one and solve every predecessor constraint."""
        k = self.K
        ids, L, cols, inv = self.basis(k - 1)
        T = Pair.of(T)
        q = T.b.nrows()
        allcols = range(k)
        js = Pair.of([[Q(int(j == i + 1), i + 1) for i in allcols] for j in range(k + 1)])
        mx = Pair.of([[Q(int(j == i + 1)) - x * int(j == i) for i in allcols] for j in range(k + 1)])
        G, M = (T * js, T * mx)

        # Interpolate predecessor coordinates on the nonsingular column minor.
        def project(V):
            return V.sub(range(q), cols) * inv
        wg, wm = (project(G), project(M))
        free = [j for j in allcols if j not in cols]
        weights = Pair.of([[Q(1)] + [Q(0)] * (q - 1)])
        if free:
            # Both residuals must vanish on every remaining column.
            E = (G - wg * L).sub(range(q), free)
            F = (M - wm * L).sub(range(q), free)
            C = Pair(BM([a + b for a, b in zip(E.b.tolist(), F.b.tolist())]), nmod_mat([a + b for a, b in zip(E.m.tolist(), F.m.tolist())], PRIME)).tr()
            height = 2 * len(free)
            picks = [j + 1 for j in pivots(C.sub(range(height), range(1, q)).m)]
            assert len(picks) == height, (k, q, len(free), len(picks))
            # This square system includes every residual equation.
            rows = range(height)
            sol = C.sub(rows, picks).inverse() * C.sub(rows, [0])
            for a, j in enumerate(picks):
                weights.b[0, j] = -sol.b[a, 0]
                weights.m[0, j] = -sol.m[a, 0]
        f = weights * T

        def sparse(w):
            return [(j, v) for j, v in zip(ids, (weights * w).b.tolist()[0]) if not v.is_zero()]
        return (self.append(x, k, f, sparse(wg), sparse(wm)), weights)

    def finish_predict(self, ys, draw):
        """Descending integral preparations followed by ascending marked evaluations."""
        k = self.K
        m = len(ys)
        preps = {}
        ints = [Ji(ev(y, k + 1)) for y in ys]
        es = [ev(y, k) for y in ys]
        for j in reversed(range(m)):
            preps[j] = self.prep(draw(), [ints[j]] + ints[:j] + es[:j])
        introws = []
        for j, y in enumerate(ys):
            pre, w = preps[j]
            g = {pre: B(1)}
            for h in range(j):
                for a, v in introws[h].items():
                    g[a] = g.get(a, B(0)) - w.b[0, 1 + h] * v
                a = self.evals[ys[h]]
                g[a] = g.get(a, B(0)) - w.b[0, 1 + j + h]
            introws.append(g)
            self.evals[y] = self.append(y, k + 1, Pair.of([ev(y, k + 1)]), list(g.items()), [])
        ids, L, cols, inv = self.basis(k)
        assert len(ids) == k + 1

    def predictor(self, ms, reuse):
        assert all((not t.contains(0) for t in self.z))
        A = [[v * self.z[j] / self.z[i] for j, v in enumerate(row)] for i, row in enumerate(self.A)]
        ids, L, cols, inv = self.basis(self.K)
        assert len(cols) == self.K + 1
        raw = BM([[self.R[j][i] * self.z[i] if i <= j else B(0) for i in range(len(A))] for j in ids])
        H = (inv.b * raw).tolist()
        idx = []
        for x in ms:
            if x in reuse:
                i = reuse[x]
            else:
                i = len(A)
                r = (BM([[B(x ** (k + 1) / (k + 1)) for k in range(len(H))]]) * BM(H)).tolist()[0]
                A.append(r + [B(0)] * (i - len(r)))
            idx.append(i)
        for r in H:
            r.extend([B(0)] * (len(A) - len(r)))
        return (A, H, idx)
