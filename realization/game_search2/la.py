"""Lookahead move (new move type; NOTES.md Section 3).

A stage A (node x, order H_A, restriction Lc_A) is added with a functional on a line psi(lam) = V^T (c0 + lam c1) of
its feasible space V. For every lam the next move B (one stage, order H_B) has a special node y(lam) (the unique
root of the rank-drop locus of env.State.special_nodes(1, H_B) after removing 0 and earlier nodes, i.e. a
degree-1 locus). The obstruction
    delta(lam) = det(L [X_B(y(lam)); U_(Lc_B - 1)] R)      (random L, R; size = generic rank r)
vanishes where the augmented constraint matrix of B drops rank at its special node, i.e. where B can be added
with the restriction Lc_B ("not useful below Lc_B") and keeps a larger feasible space. delta is a rational
function of lam; it is reconstructed from values (linear algebra modulo P) and its numerator's roots in F_P are
returned.
"""
import numpy as np
from env import P
from env2 import constraint_rows
from linalg import rank, det, matmul, matvec, nullspace, roots, pgcd, ptrim, _pdiv


def _eval_poly(c, x):
    r = 0
    for a in reversed(c):
        r = (r * x + int(a)) % P
    return r


def rat_reconstruct(xs, ys, a, b):
    """n, d with deg n <= a, deg d <= b and ys*d(xs) = n(xs); returns (n, d) or None."""
    N = len(xs)
    assert N >= a + b + 2
    M = np.zeros((N, a + 1 + b + 1), dtype=np.int64)
    for i, (x, y) in enumerate(zip(xs, ys)):
        p = 1
        for e in range(a + 1):
            M[i, e] = p; p = p * x % P
        p = 1
        for e in range(b + 1):
            M[i, a + 1 + e] = (-y * p) % P; p = p * x % P
    Nn = nullspace(M, a + b + 2)
    if Nn.shape[0] == 0:
        return None
    v = Nn[0]
    n = ptrim(v[:a + 1].copy()); d = ptrim(v[a + 1:].copy())
    return n, d


class Lookahead:
    def __init__(self, S, x, HA, LcA, HB, LcB, rng):
        self.S, self.x, self.HA, self.LcA, self.HB, self.LcB, self.rng = S, x, HA, LcA, HB, LcB, rng
        self.V = S.chain_space(x, 1, HA, LcA)
        f = self.V.shape[0]
        self.c0 = rng.integers(1, P, size=f).astype(np.int64)
        self.c1 = rng.integers(1, P, size=f).astype(np.int64)
        self.LR = None

    def stateA(self, lam):
        coef = (self.c0 + lam * self.c1) % P
        psi = matvec(self.V.T.copy(), coef)
        T = self.S.copy()
        if not T.useful(psi, self.HA):
            return None
        if T.add_stage(self.x, self.HA, psi, extend=True) is None:
            return None
        T.log.append(("chain", int(self.x) % P, 1, self.HA, self.LcA, "la"))
        return T

    def delta(self, lam):
        T = self.stateA(lam)
        if T is None:
            return None
        ys = T.special_nodes(1, self.HB)
        if len(ys) != 1:
            return None
        y = ys[0]
        X = constraint_rows(T, y, 1, self.HB, self.LcB, False)
        if self.LR is None:
            yr = int(self.rng.integers(2, P))
            r = rank(constraint_rows(T, yr, 1, self.HB, self.LcB, True).copy())
            self.r = r
            self.LR = (self.rng.integers(0, P, size=(r, X.shape[0])).astype(np.int64),
                       self.rng.integers(0, P, size=(X.shape[1], r)).astype(np.int64))
        Lm, Rm = self.LR
        if Lm.shape[1] != X.shape[0]:
            return None
        return det(matmul(matmul(Lm, X), Rm))

    def solve(self, deg=30):
        xs, ys = [], []
        while len(xs) < 2 * deg + 4:
            lam = int(self.rng.integers(1, P))
            v = self.delta(lam)
            if v is None:
                if len(xs) == 0 and len(ys) == 0 and self.V.shape[0] < 2:
                    return []
                continue
            xs.append(lam); ys.append(v)
            if len(xs) > 6 and all(y == 0 for y in ys):
                return "identically zero"
        rr = rat_reconstruct(xs[:-2], ys[:-2], deg, deg)
        if rr is None:
            return None
        n, d = rr
        # check on the two spare points
        for x, y in zip(xs[-2:], ys[-2:]):
            if (y * _eval_poly(d, x) - _eval_poly(n, x)) % P:
                return None
        g = pgcd(n, d)
        if g.shape[0] > 1:
            n = _pdiv(n, g); d = _pdiv(d, g)
        self.degs = (n.shape[0] - 1, d.shape[0] - 1)
        return roots(n, self.rng)


# ---------------- parametric replay: a free parameter at an earlier step, fixed by a later obstruction ----------------
from env import compJ


def apply_choice(S, ch, nodes, lam=None, param=None):
    """Apply one recorded move. ch: dict(kind in fresh/spec/rep, y, cls, m, H, Lc, coef). param in (None, 'node', 'func')."""
    m, H, Lc = ch['m'], ch['H'], ch['Lc']
    if param == 'node':
        y = lam
    elif ch['kind'] == 'spec':
        ys = S.special_nodes(m, H)
        if len(ys) != 1:
            return None, None
        y = ys[0]
    elif ch['kind'] == 'rep':
        y = nodes[ch['cls']]
    else:
        y = ch['y']
    V = S.chain_space(y, m, H, Lc)
    if V.shape[0] != len(ch['coef']):
        return None, None
    coef = np.array(ch['coef'], dtype=np.int64)
    if param == 'func':
        coef = (coef + lam * np.array(ch['coef1'], dtype=np.int64)) % P
    psi = matvec(V.T.copy(), coef)
    T = S.copy()
    for i in range(1, m + 1):
        Hi = H + i - 1
        nu = compJ(psi, m - i, Hi + 1)
        if not T.useful(nu, Hi):
            return None, None
        if T.add_stage(y, Hi, nu, extend=(i == m)) is None:
            return None, None
    T.log.append(("chain", int(y) % P, m, H, Lc, ch['kind']))
    return T, y


def obstruction(T, HB, LcB, LR, rng):
    """det of the projected augmented matrix of the next single stage at its (unique) special node."""
    ys = T.special_nodes(1, HB)
    if len(ys) != 1:
        return None, LR
    X = constraint_rows(T, ys[0], 1, HB, LcB, False)
    if LR is None:
        yr = int(rng.integers(2, P))
        r = rank(constraint_rows(T, yr, 1, HB, LcB, True).copy())
        LR = (rng.integers(0, P, size=(r, X.shape[0])).astype(np.int64),
              rng.integers(0, P, size=(X.shape[1], r)).astype(np.int64))
    Lm, Rm = LR
    if Lm.shape[1] != X.shape[0]:
        return None, LR
    return det(matmul(matmul(Lm, X), Rm)), LR


def param_scan(S0, nodes0, choices, i0, param, HB, LcB, rng, deg=16, maxtries=None):
    """Replay choices[i0:] from S0 (state before step i0) with lam as parameter of step i0; reconstruct
    delta(lam) = obstruction of the next stage; return (degrees, roots) or a string."""
    LR = None
    xs, ys = [], []
    tries = 0
    maxtries = maxtries or 8 * deg + 40
    while len(xs) < 2 * deg + 4 and tries < maxtries:
        tries += 1
        lam = int(rng.integers(2, P))
        S, nodes = S0, dict(nodes0)
        ok = True
        for i in range(i0, len(choices)):
            T, y = apply_choice(S, choices[i], nodes, lam if i == i0 else None, param if i == i0 else None)
            if T is None:
                ok = False; break
            nodes[choices[i]['cls']] = y
            S = T
        if not ok:
            continue
        v, LR = obstruction(S, HB, LcB, LR, rng)
        if v is None:
            continue
        xs.append(lam); ys.append(v)
    if len(xs) < 2 * deg + 4:
        return f"only {len(xs)} evaluations in {tries} tries", []
    rr = rat_reconstruct(xs[:-2], ys[:-2], deg, deg)
    if rr is None:
        return "no reconstruction", []
    n, d = rr
    for x, y in zip(xs[-2:], ys[-2:]):
        if (y * _eval_poly(d, x) - _eval_poly(n, x)) % P:
            return "degree too small", []
    g = pgcd(n, d)
    if g.shape[0] > 1:
        n = _pdiv(n, g); d = _pdiv(d, g)
    return (n.shape[0] - 1, d.shape[0] - 1), roots(n, rng)
