"""Fast float64 residual and Jacobian of all rooted-tree order conditions for a DIRK tableau.

Variables x = (lower triangle of A including the diagonal, row by row; then b).  c = A 1 (row sums).
Trees through order p are built by the Butcher product: Phi(t) = Phi(t') o (A Phi(t'')), where t'' is
the largest child of t and t' = t without it (the instruction-table idea of Zhang's evaluator, as in
search/rkjit.py, which handles only strictly lower A).  Forward mode with triangular sparsity: Phi(t)_i
depends only on rows <= i of A.

Residual of tree t: w_t * (b.Phi(t) - 1/gamma(t)), with w_t = gamma(t) (default) or 1.
"""
import numpy as np
from numba import njit


def tree_table(p):
    """All rooted trees through order p.  Returns (order, gamma, left, right) arrays; tree 0 = single node.
    left/right = -1 for the single node."""
    canon = {}          # canonical form (sorted tuple of child ids) -> id
    order, gamma, left, right, kids = [], [], [], [], []
    canon[()] = 0
    order.append(1); gamma.append(1); left.append(-1); right.append(-1); kids.append(())
    by_order = {1: [0]}

    def get(ch):
        ch = tuple(sorted(ch))
        if ch in canon:
            return canon[ch]
        # t = t' o t'' with t'' = largest child id (last after sorting)
        tl = get(ch[:-1]); tr = ch[-1]
        k = len(order)
        canon[ch] = k
        o = 1 + sum(order[c] for c in ch)
        g = o
        for c in ch:
            g *= gamma[c]
        order.append(o); gamma.append(g); left.append(tl); right.append(tr); kids.append(ch)
        by_order.setdefault(o, []).append(k)
        return k

    # generate multisets of children with total order m-1
    def forests(m, maxid, ids):
        if m == 0:
            yield ()
            return
        for t in reversed([i for i in ids if i <= maxid]):
            if order[t] <= m:
                for f in forests(m - order[t], t, ids):
                    yield f + (t,)

    for m in range(2, p + 1):
        ids = sorted(i for o in range(1, m) for i in by_order.get(o, []))
        for f in list(forests(m - 1, max(ids), ids)):
            get(f)
    # ids are created in an order where left/right exist before; but forests may create helper
    # trees (t' of a larger tree) of any order <= p, fine.
    keep = [k for k in range(len(order)) if order[k] <= p]
    assert len(keep) == len(order)
    return (np.array(order), np.array(gamma, dtype=np.float64), np.array(left), np.array(right), kids)


NTREES = {1: 1, 2: 2, 3: 4, 4: 8, 5: 17, 6: 37, 7: 85, 8: 200, 9: 486, 10: 1205, 11: 3047}


@njit(cache=True)
def _resjac(x, s, left, right, gamma, w, P, dP, r, J, want_jac):
    nA = s * (s + 1) // 2
    nt = left.shape[0]
    # unpack A
    A = np.zeros((s, s))
    m = 0
    for i in range(s):
        for j in range(i + 1):
            A[i, j] = x[m]; m += 1
    b = x[nA:nA + s]
    g = np.zeros(s)
    dg = np.zeros((s, nA))
    for i in range(s):
        P[0, i] = 1.0
    if want_jac:
        for i in range(s):
            for mm in range(nA):
                dP[0, i, mm] = 0.0
    for k in range(1, nt):
        L = left[k]; R = right[k]
        for i in range(s):
            acc = 0.0
            for j in range(i + 1):
                acc += A[i, j] * P[R, j]
            g[i] = acc
        if want_jac:
            for i in range(s):
                ni = (i + 1) * (i + 2) // 2   # vars in rows <= i
                for mm in range(ni):
                    acc = 0.0
                    for j in range(i + 1):
                        acc += A[i, j] * dP[R, j, mm]
                    dg[i, mm] = acc
                base = i * (i + 1) // 2
                for j in range(i + 1):
                    dg[i, base + j] += P[R, j]
            for i in range(s):
                ni = (i + 1) * (i + 2) // 2
                for mm in range(ni):
                    dP[k, i, mm] = dP[L, i, mm] * g[i] + P[L, i] * dg[i, mm]
                for mm in range(ni, nA):
                    dP[k, i, mm] = 0.0
        for i in range(s):
            P[k, i] = P[L, i] * g[i]
    for k in range(nt):
        acc = 0.0
        for i in range(s):
            acc += b[i] * P[k, i]
        r[k] = w[k] * (acc - 1.0 / gamma[k])
        if want_jac:
            for mm in range(nA):
                acc = 0.0
                for i in range(s):
                    acc += b[i] * dP[k, i, mm]
                J[k, mm] = w[k] * acc
            for i in range(s):
                J[k, nA + i] = w[k] * P[k, i]


class DirkEval:
    def __init__(self, s, p, weight='gamma'):
        self.s, self.p = s, p
        order, gamma, left, right, kids = tree_table(p)
        assert len(order) == NTREES[p], (len(order), NTREES[p])
        self.order, self.gamma, self.left, self.right, self.kids = order, gamma, left, right, kids
        self.nt = len(order)
        self.nA = s * (s + 1) // 2
        self.nx = self.nA + s
        self.w = gamma.copy() if weight == 'gamma' else np.ones(self.nt)
        self.P = np.zeros((self.nt, s))
        self.dP = np.zeros((self.nt, s, self.nA))
        self.r = np.zeros(self.nt)
        self.J = np.zeros((self.nt, self.nx))

    def __call__(self, x, jac=True):
        _resjac(np.ascontiguousarray(x, dtype=np.float64), self.s, self.left, self.right, self.gamma,
                self.w, self.P, self.dP, self.r, self.J, jac)
        return (self.r.copy(), self.J.copy()) if jac else self.r.copy()

    def unpack(self, x):
        s = self.s
        A = np.zeros((s, s)); m = 0
        for i in range(s):
            for j in range(i + 1):
                A[i, j] = x[m]; m += 1
        return A, np.array(x[self.nA:self.nA + s])

    def pack(self, A, b):
        s = self.s
        return np.concatenate([[A[i, j] for i in range(s) for j in range(i + 1)], b])

    def aidx(self, i, j):
        return i * (i + 1) // 2 + j


def _selftest():
    import itertools
    rng = np.random.default_rng(1)
    for (s, p) in [(3, 4), (4, 6), (5, 7)]:
        E = DirkEval(s, p)
        x = rng.normal(size=E.nx)
        r, J = E(x)
        # finite-difference Jacobian
        Jf = np.zeros_like(J); h = 1e-6
        for m in range(E.nx):
            xp = x.copy(); xp[m] += h; xm = x.copy(); xm[m] -= h
            Jf[:, m] = (E(xp, False) - E(xm, False)) / (2 * h)
        # independent residual: recursion on child lists
        A, b = E.unpack(x)
        Phi = {}
        rr = []
        for k, ch in enumerate(E.kids):
            v = np.ones(s)
            for c in ch:
                v = v * (A @ Phi[c])
            Phi[k] = v
            rr.append(E.gamma[k] * (b @ v - 1 / E.gamma[k]))
        print(s, p, E.nt, 'jac err %.1e' % (np.abs(J - Jf).max() / np.abs(J).max()),
              'res err %.1e' % np.abs(np.array(rr) - r).max())


if __name__ == '__main__':
    _selftest()
