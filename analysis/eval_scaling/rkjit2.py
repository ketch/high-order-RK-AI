"""Variants of search/rkjit.py for large order-condition sets (orders 11, 12).

Same instruction table (search/rkfast.Table), unknown layout (x = strict lower part of A row by row,
then b) and residual convention (weighted r_t = gamma(t) b.Phi(t) - 1) as rkjit.TriJac.

1. TriJacSlots: residual + Jacobian with the derivative buffers dP reused.
   rkjit keeps dP for every table entry: n_entries x s x s(s-1)/2 doubles (414 MB at (24,12)).
   Here each entry's dP lives in a "slot" only from the instruction that produces it to its last
   use as an operand; the Jacobian row of a selected tree is formed as soon as the tree is computed.
   Slots are assigned once, at setup, by a greedy liveness scan of the instruction list.
2. grad: cost 0.5*||r||^2 and its gradient J^T r by reverse mode (adjoint) through the table,
   without forming J. Memory O(n_entries * s); cost a few residual evaluations.

Self-test (against rkjit.TriJac): python3 rkjit2.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "search"))
import numpy as np  # noqa: E402
from numba import njit  # noqa: E402
from rkfast import Table  # noqa: E402
from rkjit import flatten  # noqa: E402
from rkorder import all_trees, gamma  # noqa: E402


def assign_slots(kind, out, lft, rgt, n, selected):
    """Greedy slot allocation for dP. Entry 0 (trivial tree, dP = 0) gets the permanent slot 0."""
    L = len(kind)
    last = np.full(n, -1, dtype=np.int64)
    for idx in range(L):
        last[lft[idx]] = idx
        if kind[idx] == 1:
            last[rgt[idx]] = idx
    slot = np.full(n, -1, dtype=np.int64)
    slot[0] = 0
    free, nslots = [], 1
    for idx in range(L):
        k = out[idx]
        if free:
            slot[k] = free.pop()
        else:
            slot[k] = nslots
            nslots += 1
        # operands whose last use is this instruction can be released now (after k got its slot)
        ops = [lft[idx]] + ([rgt[idx]] if kind[idx] == 1 else [])
        for o in set(ops):
            if o != 0 and last[o] == idx:
                free.append(slot[o])
        if last[k] < 0:                 # selected tree never used again: its row is formed at once
            free.append(slot[k])
    return slot, nslots


@njit(cache=False)
def resjac_slots(x, s, kind, out, lft, rgt, slot, tpos, w, c0, P, dP, r, J):
    m = s * (s - 1) // 2
    A = np.zeros((s, s))
    b = x[m:]
    q = 0
    for i in range(s):
        for j in range(i):
            A[i, j] = x[q]
            q += 1
    for i in range(s):
        P[0, i] = 1.0
    # slot 0 holds the zero derivative of the trivial tree
    for i in range(s):
        for qq in range(m):
            dP[0, i, qq] = 0.0
    t0 = tpos[0]
    if t0 >= 0:                         # the one-vertex tree: b.1
        acc = 0.0
        for i in range(s):
            acc += b[i]
            J[t0, m + i] = w[t0]
        r[t0] = w[t0] * acc - c0[t0]
        for qq in range(m):
            J[t0, qq] = 0.0
    for idx in range(kind.shape[0]):
        k = out[idx]
        p = lft[idx]
        sk = slot[k]
        sp = slot[p]
        if kind[idx] == 0:
            for i in range(s):
                for qq in range(i * (i + 1) // 2):
                    dP[sk, i, qq] = 0.0
                acc = 0.0
                base = i * (i - 1) // 2
                for j in range(i):
                    a = A[i, j]
                    acc += a * P[p, j]
                    for qq in range(j * (j + 1) // 2):
                        dP[sk, i, qq] += a * dP[sp, j, qq]
                    dP[sk, i, base + j] += P[p, j]
                P[k, i] = acc
        else:
            rr = rgt[idx]
            sr = slot[rr]
            for i in range(s):
                pl = P[p, i]
                pr = P[rr, i]
                P[k, i] = pl * pr
                for qq in range(i * (i + 1) // 2):
                    dP[sk, i, qq] = dP[sp, i, qq] * pr + pl * dP[sr, i, qq]
        t = tpos[k]
        if t >= 0:
            acc = 0.0
            for i in range(s):
                acc += b[i] * P[k, i]
                J[t, m + i] = w[t] * P[k, i]
            r[t] = w[t] * acc - c0[t]
            for qq in range(m):
                J[t, qq] = 0.0
            for i in range(s):
                bi = w[t] * b[i]
                for qq in range(i * (i + 1) // 2):
                    J[t, qq] += bi * dP[sk, i, qq]


@njit(cache=False)
def cost_grad(x, s, kind, out, lft, rgt, sel, w, c0, P, G, r, g):
    m = s * (s - 1) // 2
    A = np.zeros((s, s))
    b = x[m:]
    q = 0
    for i in range(s):
        for j in range(i):
            A[i, j] = x[q]
            q += 1
    for i in range(s):
        P[0, i] = 1.0
    for idx in range(kind.shape[0]):
        k = out[idx]
        p = lft[idx]
        if kind[idx] == 0:
            for i in range(s):
                acc = 0.0
                for j in range(i):
                    acc += A[i, j] * P[p, j]
                P[k, i] = acc
        else:
            rr = rgt[idx]
            for i in range(s):
                P[k, i] = P[p, i] * P[rr, i]
    G[:, :] = 0.0
    for i in range(s):
        g[m + i] = 0.0
    f = 0.0
    for t in range(sel.shape[0]):
        k = sel[t]
        acc = 0.0
        for i in range(s):
            acc += b[i] * P[k, i]
        rt = w[t] * acc - c0[t]
        r[t] = rt
        f += 0.5 * rt * rt
        wr = w[t] * rt
        for i in range(s):
            G[k, i] += wr * b[i]
            g[m + i] += wr * P[k, i]
    gA = np.zeros((s, s))
    for idx in range(kind.shape[0] - 1, -1, -1):
        k = out[idx]
        p = lft[idx]
        if kind[idx] == 0:
            for i in range(s):
                gki = G[k, i]
                if gki != 0.0:
                    for j in range(i):
                        gA[i, j] += gki * P[p, j]
                        G[p, j] += gki * A[i, j]
        else:
            rr = rgt[idx]
            for i in range(s):
                gki = G[k, i]
                G[p, i] += gki * P[rr, i]
                G[rr, i] += gki * P[p, i]
    q = 0
    for i in range(s):
        for j in range(i):
            g[q] = gA[i, j]
            q += 1
    return f


class TriJacSlots:
    def __init__(self, s, p, weighted=True):
        ts = all_trees(p)
        self.T = Table(ts)
        self.s = s
        self.kind, self.out, self.lft, self.rgt = flatten(self.T)
        g = np.array([gamma(t) for t in ts], float)
        self.w, self.c0 = (g, np.ones_like(g)) if weighted else (np.ones_like(g), 1 / g)
        self.slot, self.nslots = assign_slots(self.kind, self.out, self.lft, self.rgt, self.T.n,
                                              self.T.selected)
        self.tpos = np.full(self.T.n, -1, dtype=np.int64)
        self.tpos[self.T.selected] = np.arange(len(ts))
        m = s * (s - 1) // 2
        self.P = np.zeros((self.T.n, s))
        self.dP = np.zeros((self.nslots, s, m))
        self.r = np.zeros(len(ts))
        self.J = np.zeros((len(ts), m + s))

    def __call__(self, x):
        resjac_slots(x, self.s, self.kind, self.out, self.lft, self.rgt, self.slot, self.tpos,
                     self.w, self.c0, self.P, self.dP, self.r, self.J)
        return self.r, self.J


class Grad:
    """f, g = Grad(s, p)(x): f = 0.5*||r||^2, g = J^T r (views into internal buffers)."""

    def __init__(self, s, p, weighted=True):
        ts = all_trees(p)
        self.T = Table(ts)
        self.s = s
        self.kind, self.out, self.lft, self.rgt = flatten(self.T)
        gm = np.array([gamma(t) for t in ts], float)
        self.w, self.c0 = (gm, np.ones_like(gm)) if weighted else (np.ones_like(gm), 1 / gm)
        self.P = np.zeros((self.T.n, s))
        self.G = np.zeros((self.T.n, s))
        self.r = np.zeros(len(ts))
        self.g = np.zeros(s * (s - 1) // 2 + s)

    def __call__(self, x):
        f = cost_grad(x, self.s, self.kind, self.out, self.lft, self.rgt, self.T.selected,
                      self.w, self.c0, self.P, self.G, self.r, self.g)
        return f, self.g


def _selftest():
    from rkjit import TriJac
    rng = np.random.default_rng(0)
    for s, p in ((7, 6), (11, 8), (13, 9), (16, 10)):
        tj, ts_, gr = TriJac(s, p), TriJacSlots(s, p), Grad(s, p)
        for _ in range(3):
            x = rng.uniform(-1, 1, s * (s - 1) // 2 + s)
            r0, J0 = (v.copy() for v in tj(x))
            r1, J1 = ts_(x)
            f2, g2 = gr(x)
            g0 = J0.T @ r0
            err = max(np.max(np.abs(r1 - r0)) / np.max(np.abs(r0)),
                      np.max(np.abs(J1 - J0)) / np.max(np.abs(J0)),
                      abs(f2 - 0.5 * r0 @ r0) / (0.5 * r0 @ r0),
                      np.max(np.abs(g2 - g0)) / np.max(np.abs(g0)))
            assert err < 1e-12, (s, p, err)
        print(f"(s={s},p={p}) ok; dP slots {ts_.nslots} of {ts_.T.n} table entries")


if __name__ == "__main__":
    _selftest()


# ---------------------------------------------------------------- per-tree reverse mode
def subdag_lists(kind, out, lft, rgt, n, selected):
    """For each selected tree, the table entries of its evaluation sub-DAG in forward order.
    Returns (ptr, nodes): nodes[ptr[t]:ptr[t+1]] are instruction indices (into kind/out/...)."""
    instr_of = np.full(n, -1, dtype=np.int64)
    for idx in range(len(kind)):
        instr_of[out[idx]] = idx
    ptr, nodes = [0], []
    for k in selected:
        seen, stack, lst = set(), [int(k)], []
        while stack:
            e = stack.pop()
            if e == 0 or e in seen:
                continue
            seen.add(e)
            idx = instr_of[e]
            lst.append(idx)
            stack.append(int(lft[idx]))
            if kind[idx] == 1:
                stack.append(int(rgt[idx]))
        lst.sort()                              # instruction order is a topological order
        nodes.extend(lst)
        ptr.append(len(nodes))
    return np.array(ptr, dtype=np.int64), np.array(nodes, dtype=np.int64)


@njit(cache=False)
def resjac_rev(x, s, kind, out, lft, rgt, sel, w, c0, ptr, nodes, P, LAM, gA, r, J):
    """r and J, one reverse sweep per tree over its own sub-DAG. LAM: n x s adjoint buffer."""
    m = s * (s - 1) // 2
    A = np.zeros((s, s))
    b = x[m:]
    q = 0
    for i in range(s):
        for j in range(i):
            A[i, j] = x[q]
            q += 1
    for i in range(s):
        P[0, i] = 1.0
    for idx in range(kind.shape[0]):
        k = out[idx]
        p = lft[idx]
        if kind[idx] == 0:
            for i in range(s):
                acc = 0.0
                for j in range(i):
                    acc += A[i, j] * P[p, j]
                P[k, i] = acc
        else:
            rr = rgt[idx]
            for i in range(s):
                P[k, i] = P[p, i] * P[rr, i]
    for t in range(sel.shape[0]):
        k = sel[t]
        acc = 0.0
        for i in range(s):
            acc += b[i] * P[k, i]
            J[t, m + i] = w[t] * P[k, i]
        r[t] = w[t] * acc - c0[t]
        a0, a1 = ptr[t], ptr[t + 1]
        # zero the adjoints of this tree's sub-DAG (and the trivial entry), and gA
        for u in range(a0, a1):
            e = out[nodes[u]]
            for i in range(s):
                LAM[e, i] = 0.0
        for i in range(s):
            LAM[0, i] = 0.0
            for j in range(i):
                gA[i, j] = 0.0
        for i in range(s):
            LAM[k, i] = w[t] * b[i]
        for u in range(a1 - 1, a0 - 1, -1):
            idx = nodes[u]
            e = out[idx]
            p = lft[idx]
            if kind[idx] == 0:
                for i in range(s):
                    li = LAM[e, i]
                    if li != 0.0:
                        for j in range(i):
                            gA[i, j] += li * P[p, j]
                            LAM[p, j] += li * A[i, j]
            else:
                rr = rgt[idx]
                for i in range(s):
                    li = LAM[e, i]
                    LAM[p, i] += li * P[rr, i]
                    LAM[rr, i] += li * P[p, i]
        q = 0
        for i in range(s):
            for j in range(i):
                J[t, q] = gA[i, j]
                q += 1


class TriJacRev:
    """r, J by per-tree reverse mode: no n x s x m derivative buffer (memory O(n s + s^2))."""

    def __init__(self, s, p, weighted=True):
        ts = all_trees(p)
        self.T = Table(ts)
        self.s = s
        self.kind, self.out, self.lft, self.rgt = flatten(self.T)
        gm = np.array([gamma(t) for t in ts], float)
        self.w, self.c0 = (gm, np.ones_like(gm)) if weighted else (np.ones_like(gm), 1 / gm)
        self.ptr, self.nodes = subdag_lists(self.kind, self.out, self.lft, self.rgt, self.T.n,
                                            self.T.selected)
        self.P = np.zeros((self.T.n, s))
        self.LAM = np.zeros((self.T.n, s))
        self.gA = np.zeros((s, s))
        self.r = np.zeros(len(ts))
        self.J = np.zeros((len(ts), s * (s - 1) // 2 + s))

    def __call__(self, x):
        resjac_rev(x, self.s, self.kind, self.out, self.lft, self.rgt, self.T.selected, self.w,
                   self.c0, self.ptr, self.nodes, self.P, self.LAM, self.gA, self.r, self.J)
        return self.r, self.J
