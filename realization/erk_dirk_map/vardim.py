"""Local dimension of the solution set of the caterpillar (linear-problem) conditions, numerically [N].

Unknowns: the free entries of A (strictly lower for 'erk', lower with a_11 = 0 for 'dirkO', lower for 'dirk'), and b.
c = A 1. Conditions: b w(A,C) 1 = <w(J,t) 1> for all words of length <= p-1 (words ending in C are dropped: same column).
Option endO: also c_n = 1 and a_nn = 0 (type O at the end).

From random complex starts, Gauss-Newton with the pseudoinverse converges to a point of the solution set; the local dimension
there is (number of unknowns) - rank of the Jacobian (exact if the point is a smooth point of a reduced component).

Usage: python3 vardim.py KIND P S [NSTARTS] [endO]
"""
import itertools
import sys
from fractions import Fraction

import numpy as np


def words(p):
    out = [()]
    for L in range(1, p):
        out += [w for w in itertools.product("AC", repeat=L) if w[-1] == "A"]
    return out


def exact_value(w):
    """<w(J,t) 1> for a word w (letters applied right to left). Polynomial as dict degree -> Fraction."""
    f = {0: Fraction(1)}
    for x in reversed(w):
        if x == "A":
            f = {k + 1: v / (k + 1) for k, v in f.items()}
        else:
            f = {k + 1: v for k, v in f.items()}
    return float(sum(v / (k + 1) for k, v in f.items()))


class System:
    def __init__(self, kind, p, s, endO=False):
        self.kind, self.p, self.s, self.endO = kind, p, s, endO
        self.idx = []
        for i in range(s):
            for j in range(i + 1):
                if j == i and (kind == "erk" or (kind == "dirkO" and i == 0) or (endO and i == s - 1)):
                    continue
                self.idx.append((i, j))
        self.nA = len(self.idx)
        self.n = self.nA + s
        self.W = words(p)
        self.rhs = np.array([exact_value(w) for w in self.W])

    def unpack(self, x):
        A = np.zeros((self.s, self.s), dtype=x.dtype)
        for k, (i, j) in enumerate(self.idx):
            A[i, j] = x[k]
        return A, x[self.nA:]

    def F(self, x):
        A, b = self.unpack(x)
        c = A.sum(axis=1)
        one = np.ones(self.s, dtype=x.dtype)
        r = []
        for w in self.W:
            v = one
            for ch in reversed(w):
                v = A @ v if ch == "A" else c * v
            r.append(b @ v)
        r = np.array(r) - self.rhs
        if self.endO:
            r = np.append(r, c[-1] - 1)
        return r

    def Jac(self, x, h=1e-7):
        f0 = self.F(x)
        Jm = np.zeros((len(f0), self.n), dtype=complex)
        for k in range(self.n):
            e = np.zeros(self.n, dtype=complex)
            e[k] = h
            Jm[:, k] = (self.F(x + e) - self.F(x - e)) / (2 * h)
        return Jm


def solve(S, rng, iters=400):
    """Gauss-Newton (minimum-norm steps) with backtracking on |F|."""
    x = (rng.standard_normal(S.n) + 1j * rng.standard_normal(S.n)) * 0.5
    f = S.F(x)
    nf = np.linalg.norm(f)
    for _ in range(iters):
        if nf < 1e-13:
            break
        dx = np.linalg.lstsq(S.Jac(x), -f, rcond=None)[0]
        lam = 1.0
        while lam > 1e-4:
            y = x + lam * dx
            g = S.F(y)
            if np.linalg.norm(g) < nf:
                break
            lam /= 2
        x, f, nf = y, g, np.linalg.norm(g)
        if np.linalg.norm(x) > 1e6:
            return None
    if nf > 1e-11:
        return None
    return x


def main():
    kind, p, s = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    N = int(sys.argv[4]) if len(sys.argv) > 4 else 20
    endO = len(sys.argv) > 5 and sys.argv[5] == "endO"
    S = System(kind, p, s, endO)
    rng = np.random.default_rng(1)
    dims = {}
    for _ in range(N):
        x = solve(S, rng)
        if x is None:
            dims["fail"] = dims.get("fail", 0) + 1
            continue
        sv = np.linalg.svd(S.Jac(x), compute_uv=False)
        rank = int(np.sum(sv > 1e-6 * sv[0]))
        gap = (sv[rank - 1], sv[rank] if rank < len(sv) else 0.0)
        d = S.n - rank
        dims[d] = dims.get(d, 0) + 1
    print(f"{kind} p={p} s={s} endO={endO}: unknowns {S.n}, equations {len(S.W) + endO}, local dimensions {dims}")


if __name__ == "__main__":
    main()
