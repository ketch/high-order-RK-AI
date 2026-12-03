"""Fast (numba) residuals and Jacobians of the SPINE-tree order conditions Sp(p,s).

Spine tree of order m >= 2  <->  word Z_{m-1}...Z_2 in {A, C}; condition
    b^T Z_{m-1} ... Z_2 c = z / (n+m)!,   z = prod_{k: Z_k = C} k
(Butcher 1985 eq. (1.3); n = 0 is ordinary order, n > 0 the weighted conditions S_n).
Residual: r_w = ((n+m)!/z) b.v_w - 1.  The order-1 condition sum(b) = 1 is NOT included:
b_1 does not occur in any other spine condition (v_w[0] = 0 always), so it is fixed by sum(b)=1.

Reduced unknowns (stage 1 has c_1 = 0; a_{i1} and b_1 never occur since v_w[0] = 0):
    x = [c_2..c_s (s-1),  a_ij for 2<=j<i<=s row by row (M=(s-1)(s-2)/2),  b_2..b_s (s-1)]
(1-based stage indices).  a_{i1} = c_i - sum_{j>=2} a_ij, b_1 = 1 - sum_{i>=2} b_i.
Total unknowns (s-1)(s+2)/2 = 77 for s = 12; equations 2^{p-1}-1 = 255 for p = 9.

Usage:
    sp = Spine(s, p, n=0)
    r, J = sp(x)          # views into buffers
    sp.res(x)             # residual only
    python spinejit.py    # self-test against an independent tree-based computation
"""
import math
import numpy as np
from numba import njit


def words(p):
    """List of (parent index, op) in BFS order; op 0 = A, 1 = C; word 0 = empty (v = c).
    Also returns length L (order m = L+2) and z = prod of positions of C letters."""
    par, op, L, z = [-1], [-1], [0], [1]
    frontier = [0]
    for length in range(1, p - 1):
        nf = []
        for k in frontier:
            for o in (0, 1):
                par.append(k); op.append(o); L.append(length)
                # the new letter is Z_{length+1} (Z_2 is the first one applied)
                z.append(z[k] * ((length + 1) if o == 1 else 1))
                nf.append(len(par) - 1)
        frontier = nf
    return [np.array(v, dtype=np.int64) for v in (par, op, L, z)]


@njit(cache=True)
def _unpack(x, s, c, A, b):
    q = 0
    c[0] = 0.0
    for i in range(1, s):
        c[i] = x[q]; q += 1
    for i in range(s):
        for j in range(s):
            A[i, j] = 0.0
    for i in range(2, s):
        for j in range(1, i):
            A[i, j] = x[q]; q += 1
    b[0] = 0.0
    for i in range(1, s):
        b[i] = x[q]; q += 1


@njit(cache=True)
def _resjac(x, s, par, op, wt, V, dV, r, J, c, A, b, want_jac):
    # index maps: column of c_i (i>=1): i-1 ; column of a_ij (2<=... 0-based i>=2, 1<=j<i): aidx[i,j]
    _unpack(x, s, c, A, b)
    nc = s - 1
    M = (s - 1) * (s - 2) // 2
    nca = nc + M
    nw = par.shape[0]
    # word 0
    for i in range(s):
        V[0, i] = c[i]
        if want_jac:
            for q in range(nca):
                dV[0, i, q] = 0.0
            if i >= 1:
                dV[0, i, i - 1] = 1.0
    for w in range(1, nw):
        pw = par[w]
        if op[w] == 0:  # A v
            for i in range(s):
                acc = 0.0
                for j in range(1, i):
                    acc += A[i, j] * V[pw, j]
                V[w, i] = acc
            if want_jac:
                for i in range(s):
                    for q in range(nca):
                        dV[w, i, q] = 0.0
                    base = nc + (i - 2) * (i - 1) // 2  # first a column of row i (0-based i>=2)
                    for j in range(1, i):
                        a = A[i, j]
                        if a != 0.0:
                            for q in range(nca):
                                dV[w, i, q] += a * dV[pw, j, q]
                        dV[w, i, base + (j - 1)] += V[pw, j]
        else:  # C v
            for i in range(s):
                V[w, i] = c[i] * V[pw, i]
            if want_jac:
                for i in range(s):
                    for q in range(nca):
                        dV[w, i, q] = c[i] * dV[pw, i, q]
                    if i >= 1:
                        dV[w, i, i - 1] += V[pw, i]
    for w in range(nw):
        acc = 0.0
        for i in range(1, s):
            acc += b[i] * V[w, i]
        r[w] = wt[w] * acc - 1.0
        if want_jac:
            for q in range(nca):
                t = 0.0
                for i in range(1, s):
                    t += b[i] * dV[w, i, q]
                J[w, q] = wt[w] * t
            for i in range(1, s):
                J[w, nca + i - 1] = wt[w] * V[w, i]


class Spine:
    def __init__(self, s, p, n=0):
        self.s, self.p, self.n = s, p, n
        self.par, self.op, self.L, self.z = words(p)
        m = self.L + 2
        self.wt = np.array([math.factorial(n + int(mm)) / float(zz) for mm, zz in zip(m, self.z)])
        self.nw = len(self.par)
        self.nx = (s - 1) * (s + 2) // 2
        self.V = np.zeros((self.nw, s)); self.dV = np.zeros((self.nw, s, self.nx - (s - 1)))
        self.r = np.zeros(self.nw); self.J = np.zeros((self.nw, self.nx))
        self._c = np.zeros(s); self._A = np.zeros((s, s)); self._b = np.zeros(s)

    def __call__(self, x):
        _resjac(np.ascontiguousarray(x, dtype=np.float64), self.s, self.par, self.op, self.wt,
                self.V, self.dV, self.r, self.J, self._c, self._A, self._b, True)
        return self.r, self.J

    def res(self, x):
        _resjac(np.ascontiguousarray(x, dtype=np.float64), self.s, self.par, self.op, self.wt,
                self.V, self.dV, self.r, self.J, self._c, self._A, self._b, False)
        return self.r.copy()

    # conversions -------------------------------------------------------------
    def to_full(self, x):
        """reduced x -> (A full s x s with a_{i1} = c_i - sum, b with b_1 = 1 - sum, c)."""
        s = self.s
        c = np.zeros(s); A = np.zeros((s, s)); b = np.zeros(s)
        _unpack(np.asarray(x, float), s, c, A, b)
        A[:, 0] = c - A.sum(1)
        b[0] = 1.0 - b.sum()
        return A, b, c

    def from_full(self, A, b):
        s = self.s
        c = A.sum(1)
        xs = [c[1:]]
        for i in range(2, s):
            xs.append(A[i, 1:i])
        xs.append(b[1:])
        return np.concatenate(xs)


def random_start(s, rng):
    cn = np.sort(rng.uniform(0, 1, s)); cn[0] = 0
    A = np.zeros((s, s))
    for i in range(1, s):
        A[i, :i] = cn[i] * rng.dirichlet(np.ones(i))
    b = rng.uniform(0, 1, s); b /= b.sum()
    return A, b


def _selftest():
    import sys, os
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "search"))
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "search"))  # workstation layout
    from rkorder import all_trees, gamma

    def spine(t):
        return sum(1 for u in t if u != ()) <= 1 and all(spine(u) for u in t)

    rng = np.random.default_rng(0)
    for s, p in ((5, 5), (8, 7), (12, 9)):
        sp = Spine(s, p)
        ts = [t for t in all_trees(p) if spine(t) and t != ()]
        assert len(ts) == sp.nw == 2 ** (p - 1) - 1, (len(ts), sp.nw)
        A, b = random_start(s, rng)
        A = A + 0.3 * np.tril(rng.standard_normal((s, s)), -1)
        b = b + 0.3 * rng.standard_normal(s)
        x = sp.from_full(A, b)
        r, J = sp(x); r = r.copy(); J = J.copy()
        # independent: tree recursion with the full tableau (A, b), c = A 1
        A2, b2, c2 = sp.to_full(x)
        assert np.allclose(A2.sum(1), c2)

        def Phi(t):  # stage vector of t (product over children of A Phi(child))
            v = np.ones(s)
            for u in t:
                v = v * (A2 @ Phi(u))
            return v
        rt = np.array([gamma(t) * (b2 @ Phi(t)) - 1 for t in ts])
        e1 = np.max(np.abs(np.sort(rt) - np.sort(r))) / np.max(np.abs(r))
        # Jacobian by central differences
        h = 1e-6; Jfd = np.zeros_like(J)
        for k in range(len(x)):
            xp = x.copy(); xp[k] += h; xm = x.copy(); xm[k] -= h
            Jfd[:, k] = (sp.res(xp) - sp.res(xm)) / (2 * h)
        e2 = np.max(np.abs(Jfd - J)) / np.max(np.abs(J))
        print(f"(s={s},p={p}) eqs={sp.nw} unknowns={sp.nx}: residual rel.err {e1:.1e}, Jacobian FD rel.err {e2:.1e}")
        assert e1 < 1e-12 and e2 < 1e-6
        # weighted n check: n=1 values = (m+1)! / z * b.v - 1 relation
        sp1 = Spine(s, p, n=1)
        r1 = sp1.res(x)
        m = sp.L + 2
        assert np.allclose((r1 + 1), (r + 1) * (m + 1))
    print("selftest ok")


if __name__ == "__main__":
    _selftest()
