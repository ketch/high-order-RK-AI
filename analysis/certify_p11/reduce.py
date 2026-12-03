"""Exact reduction of the order conditions of an explicit RK method with given structure.

Notation (stages 1..s, 0-based in code): A strictly lower triangular, b weights, c = A 1, elementwise
products written o. C-defect vectors  X_k = A c^(k-1) - c^k / k  (k >= 2; A 1 = c exactly).
D-defect vectors  eta_m = A^T (b o c^m) - b o (1 - c^(m+1)) / (m+1)  (m >= 0).
B-defects  beta_m = b^T c^m - 1/(m+1).

Normal form. Every vector polynomial built from 1 by o-products and multiplication by A is written
as a Q-linear combination of "monomials"  c^m o a_1 o ... o a_r, where the atoms a are X_k or A(mu)
for a monomial mu with r >= 1, using only the identity  A c^n = c^(n+1)/(n+1) + X_(n+1)  (n >= 1;
A 1 = c). Scalars b^T(mono) are rewritten with B-defects (no atoms) or with the D identity
    (b o c^m)^T A nu = eta_m^T nu + [ b^T nu - b^T (c^(m+1) o nu) ] / (m+1)
(when the monomial is a single atom A(nu)). Each order condition gamma(T) b^T Phi(T) - 1 becomes
    gamma(T) * [ const + sum over kept scalar monomials ] - 1   (+ terms that vanish on S),
and the constant must give exactly 0 (checked).

Structure S (equations that hold at the method; they are listed and become part of the square
system G): pattern zeros of A and b (variables removed), C-orders q_i (X_k,i = 0 for k <= q_i),
"atom-row" zeros (A(mu))_i = 0, eta-column zeros eta_m,j = 0, and B(11) (beta_m = 0, m <= 10).
Support pruning: a monomial whose support (rows where it can be nonzero on S) is empty is dropped;
this is valid on the set where S holds, since it has a factor that is zero there.
"""
from fractions import Fraction
from functools import lru_cache

import numpy as np


@lru_cache(maxsize=None)
def trees(n):
    if n == 1:
        return [()]
    out = set()

    def gen(remaining, maxsize, acc):
        if remaining == 0:
            out.add(tuple(sorted(acc)))
            return
        for m in range(min(remaining, maxsize), 0, -1):
            for t in trees(m):
                gen(remaining - m, m, acc + [t])
    gen(n - 1, n - 1, [])
    return sorted(out)


@lru_cache(maxsize=None)
def order(t):
    return 1 + sum(order(u) for u in t)


@lru_cache(maxsize=None)
def gamma(t):
    g = order(t)
    for u in t:
        g *= gamma(u)
    return g


def all_trees(p):
    return [t for n in range(1, p + 1) for t in trees(n)]


class Structure:
    """Pattern (which a_ij, b_i are variables) + stage orders q[i] + proven atom-row zeros.
    q[i]: imposed (tree) stage order of stage i: delta_i(t) = (A Phi(t))_i - c_i^|t|/gamma(t) = 0 for
    |t| <= q[i]. Stage 0 has c = 0 and an empty row, so every atom vanishes there (exact).
    decl[atom] = set of rows where the atom is PROVEN zero from the stage-order equations (see
    derive_zeros). eta_zero[m] = columns where eta_m = 0 is DECLARED (then an equation of G)."""

    def __init__(self, pat, W, q, use_D=False, eta_zero=None):
        self.s = len(q)
        self.pat = pat
        self.W = frozenset(W)
        self.q = q
        self.use_D = use_D
        self.decl = {}
        self.eta_zero = eta_zero or {}
        self.reset()

    def reset(self):
        self._sa, self._sm = {}, {}

    def supp_atom(self, a):
        if a in self._sa:
            return self._sa[a]
        if a[0] == 'X':
            rows = frozenset(i for i in range(1, self.s) if any(self.pat[i, :i]))
        else:
            inner = self.supp_mono(a[1])
            rows = frozenset(i for i in range(self.s) if any(self.pat[i, j] for j in inner))
        rows = rows - self.decl.get(a, frozenset())
        self._sa[a] = rows
        return rows

    def supp_mono(self, mono):
        if mono in self._sm:
            return self._sm[mono]
        m, atoms = mono
        S = frozenset(range(1, self.s)) if m > 0 else frozenset(range(self.s))
        for a in atoms:
            S = S & self.supp_atom(a)
            if not S:
                break
        self._sm[mono] = S
        return S

    def supp_eta(self, m):
        return frozenset(range(self.s)) - self.eta_zero.get(m, frozenset())


def rref(rows, ncols):
    """Exact RREF over Q of a list of dict rows {col: Fraction}. Returns list of (pivot, row)."""
    piv = []
    for r in rows:
        r = {k: Fraction(v) for k, v in r.items() if v != 0}
        for p, pr in piv:
            if p in r:
                f = r[p]
                for k, v in pr.items():
                    r[k] = r.get(k, 0) - f * v
                r = {k: v for k, v in r.items() if v != 0}
        if r:
            p = min(r)
            f = r[p]
            r = {k: v / f for k, v in r.items()}
            new = []
            for pp, pr in piv:
                if p in pr:
                    g = pr[p]
                    pr = {k: pr.get(k, 0) - g * r.get(k, 0) for k in set(pr) | set(r)}
                    pr = {k: v for k, v in pr.items() if v != 0}
                new.append((pp, pr))
            piv = new + [(p, r)]
    return piv


def derive_zeros(st, maxq, verbose=False):
    """Fixed-point iteration: with the current proven zeros, write delta_i(t) (|t| <= q_i) as a
    Q-linear combination of atom values at row i (the normal form of A Phi(t) is c^|t|/gamma(t)
    plus single atoms); an atom is proven zero at row i if its unit vector lies in the row space of
    that rational matrix. Returns {i: list of RREF rows (dict atom -> Fraction)}: the independent
    stage-order equations of row i."""
    while True:
        st.reset()
        R = Reducer(st)
        changed = False
        eqs = {}
        for i in range(1, st.s):
            rows = []
            for n in range(1, st.q[i] + 1):
                for t in trees(n):
                    nf = R.AP(t)
                    row = {}
                    for (m, atoms), k in nf.items():
                        if not atoms:
                            assert m == order(t) and k == Fraction(1, gamma(t)), (t, m, k)
                            continue
                        assert m == 0 and len(atoms) == 1
                        a = atoms[0]
                        if i in st.supp_atom(a):
                            row[a] = row.get(a, 0) + k
                    rows.append(row)
            cols = sorted({a for r in rows for a in r}, key=repr)
            idx = {a: j for j, a in enumerate(cols)}
            piv = rref([{idx[a]: v for a, v in r.items()} for r in rows], len(cols))
            new0 = [cols[p] for p, r in piv if len(r) == 1]
            for a in new0:
                st.decl[a] = st.decl.get(a, frozenset()) | {i}
                changed = True
            eqs[i] = [{cols[k]: v for k, v in r.items()} for p, r in piv]
        if verbose:
            print("derive_zeros pass:", sum(len(v) for v in st.decl.values()), "zero declarations", flush=True)
        if not changed:
            return eqs


def mono_mul(x, y):
    return (x[0] + y[0], tuple(sorted(x[1] + y[1])))


class Reducer:
    def __init__(self, st):
        self.st = st
        self.nfA = {}       # tree -> normal form of A Phi(t)
        self.nfP = {(): {(0, ()): Fraction(1)}}

    def prune(self, nf):
        return {mo: k for mo, k in nf.items() if k != 0 and self.st.supp_mono(mo)}

    def apply_A(self, nf):
        out = {}
        for mo, k in nf.items():
            m, atoms = mo
            if not atoms:
                if m == 0:
                    terms = [((1, ()), k)]
                else:
                    terms = [((m + 1, ()), k / (m + 1)), ((0, (('X', m + 1),)), k)]
            else:
                terms = [((0, (('A', mo),)), k)]
            for t, v in terms:
                out[t] = out.get(t, 0) + v
        return self.prune(out)

    def mul(self, f, g):
        out = {}
        for x, kx in f.items():
            for y, ky in g.items():
                mo = mono_mul(x, y)
                out[mo] = out.get(mo, 0) + kx * ky
        return self.prune(out)

    def Phi(self, t):
        if t in self.nfP:
            return self.nfP[t]
        nf = {(0, ()): Fraction(1)}
        for u in t:
            nf = self.mul(nf, self.AP(u))
        self.nfP[t] = nf
        return nf

    def AP(self, t):
        if t not in self.nfA:
            self.nfA[t] = self.apply_A(self.Phi(t))
        return self.nfA[t]

    def bT(self, mo, k, out):
        """Add k * b^T(mo) to the scalar normal form out (dict; key 'const' for the constant)."""
        st = self.st
        m, atoms = mo
        if not atoms:
            out['const'] = out.get('const', 0) + k * Fraction(1, m + 1)     # beta_m = 0 on S
            return
        S = st.supp_mono(mo)
        if not (S & st.W):
            return
        if st.use_D and len(atoms) == 1 and atoms[0][0] == 'A':
            nu = atoms[0][1]
            if st.supp_mono(nu) & st.supp_eta(m):
                key = ('eta', m, nu)
                out[key] = out.get(key, 0) + k
            self.bT(nu, k / (m + 1), out)
            nu2 = mono_mul((m + 1, ()), nu)
            if st.supp_mono(nu2):
                self.bT(nu2, -k / (m + 1), out)
            return
        key = ('b', mo)
        out[key] = out.get(key, 0) + k

    def condition(self, T):
        out = {}
        for mo, k in self.Phi(T).items():
            self.bT(mo, k, out)
        out = {key: v for key, v in out.items() if v != 0}
        const = out.pop('const', Fraction(0))
        return gamma(T) * const - 1, {key: gamma(T) * v for key, v in out.items()}
