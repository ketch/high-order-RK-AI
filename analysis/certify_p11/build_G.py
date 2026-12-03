"""Build the reduced system G for a structured order-11 method and check it numerically.

G (all polynomial in the variables v = (a_ij on the pattern, b_i on W)):
  (S0) stage-order equations, row by row: every atom proven zero at row i (derive_zeros), plus the
       remaining independent rational combinations (non-singleton RREF rows) of row-i atoms;
  (S1) declared D-defect zeros eta_m,j = 0 (only if use_D);
  (S2) B(11): b^T c^m - 1/(m+1) = 0, m = 0..10;
  (S3) reduced order conditions: RREF rows of the rational matrix K (trees x kept scalar keys).
Implication (exact): on the set where S0-S2 hold, every order condition gamma(T) b^T Phi(T) - 1
(|T| <= 11) equals sum_key K[T, key] * key(v), and K's rows lie in the Q-span of the S3 rows.

Numerics: G and its Jacobian (complex step) at a float point; singular values -> independence.
"""
import sys
from fractions import Fraction

import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from reduce import Structure, Reducer, derive_zeros, rref, trees, all_trees, gamma, order  # noqa


def load(fn):
    x = np.loadtxt(fn, comments="#")
    n = len(x)
    s = int(round((-1 + np.sqrt(1 + 8 * n)) / 2))
    A = np.zeros((s, s))
    A[np.tril_indices(s, -1)] = x[:n - s]
    return A, x[n - s:]


class System:
    def __init__(self, A, b, q, p=11, use_D=False, eta_zero=None, ztol=1e-8, verbose=True):
        s = len(b)
        self.s, self.p = s, p
        self.pat = np.abs(A) > ztol
        self.W = [i for i in range(s) if abs(b[i]) > ztol]
        self.vars = [("a", i, j) for i in range(s) for j in range(i) if self.pat[i, j]] + \
                    [("b", i) for i in self.W]
        st = Structure(self.pat, self.W, q, use_D=use_D, eta_zero=eta_zero)
        self.st = st
        eqs_rows = derive_zeros(st, max(q[1:]), verbose=verbose)
        # S0
        self.S0 = []       # list of (row i, {atom: coef})
        st.reset()
        for a, rows in st.decl.items():
            if a[0] == 'A':
                inner = st.supp_mono(a[1])
                live = {i for i in range(s) if any(self.pat[i, j] for j in inner)}
            else:
                live = {i for i in range(s) if any(self.pat[i, :i])}
            for i in sorted(rows & live):    # declarations outside 'live' hold identically
                self.S0.append((i, {a: Fraction(1)}))
        for i, rr in eqs_rows.items():
            for r in rr:
                if len(r) > 1:
                    self.S0.append((i, r))
        # S1
        self.S1 = [(m, j) for m, cols in (eta_zero or {}).items() for j in sorted(cols)] if use_D else []
        # S3
        st.reset()
        R = Reducer(st)
        keys, Krows = {}, []
        for T in all_trees(p):
            c0, f = R.condition(T)
            assert c0 == 0, ("constant part does not cancel", T, c0)
            for k in f:
                keys.setdefault(k, len(keys))
            Krows.append({keys[k]: v for k, v in f.items()})
        self.keys = list(keys)
        piv = rref(Krows, len(keys))
        self.S3 = [{self.keys[k]: v for k, v in r.items()} for p_, r in piv]
        self.Krows = Krows
        if verbose:
            print(f"vars {len(self.vars)}; S0 {len(self.S0)} (proven atom zeros "
                  f"{sum(1 for _, r in self.S0 if len(r) == 1)}), S1 {len(self.S1)}, S2 11, "
                  f"S3 {len(self.S3)} (keys {len(self.keys)}); total {self.neq()}", flush=True)

    def neq(self):
        return len(self.S0) + len(self.S1) + 11 + len(self.S3)

    # ---------------- evaluation for any numeric type (float, complex, arb objects)
    def unpack(self, v, zero):
        s = self.s
        A = np.array([[zero] * s for _ in range(s)], dtype=object)
        b = np.array([zero] * s, dtype=object)
        for val, var in zip(v, self.vars):
            if var[0] == "a":
                A[var[1], var[2]] = val
            else:
                b[var[1]] = val
        return A, b

    def evaluate(self, v, zero=0.0, one=1.0):
        A, b = self.unpack(v, zero)
        c = A.dot(np.array([one] * self.s, dtype=object))
        cache = {}

        def cpow(m):
            return np.array([ci ** m if m else one for ci in c], dtype=object)

        def atom(a):
            if a in cache:
                return cache[a]
            if a[0] == 'X':
                k = a[1]
                val = A.dot(cpow(k - 1)) - cpow(k) * (one / k)
            else:
                val = A.dot(mono(a[1]))
            cache[a] = val
            return val

        def mono(mo):
            m, atoms = mo
            val = cpow(m)
            for a in atoms:
                val = val * atom(a)
            return val

        def eta(m):
            return A.T.dot(b * cpow(m)) - b * (one - cpow(m + 1)) * (one / (m + 1))

        def key(k):
            if k[0] == 'b':
                return b.dot(mono(k[1]))
            return eta(k[1]).dot(mono(k[2]))

        def q(fr):
            return one * fr.numerator / fr.denominator

        out = []
        for i, r in self.S0:
            out.append(sum((q(k) * atom(a)[i] for a, k in r.items()), zero))
        for m, j in self.S1:
            out.append(eta(m)[j])
        for m in range(11):
            out.append(b.dot(cpow(m)) - one / (m + 1))
        for r in self.S3:
            out.append(sum((q(k) * key(kk) for kk, k in r.items()), zero))
        return np.array(out, dtype=object)

    def jac_cstep(self, v, h=1e-30):
        n = len(v)
        J = np.zeros((self.neq(), n))
        for j in range(n):
            vc = np.array(v, dtype=complex)
            vc[j] += 1j * h
            J[:, j] = np.array([complex(z).imag for z in self.evaluate(vc, 0j, 1 + 0j)]) / h
        return J

    def point(self, A, b):
        return np.array([A[v[1], v[2]] if v[0] == "a" else b[v[1]] for v in self.vars])


if __name__ == "__main__":
    fn = sys.argv[1]
    use_D = len(sys.argv) > 2 and sys.argv[2] == "D"
    A, b = load(fn)
    q = [99, 1, 2, 3, 3, 3, 4, 4, 4, 5] + [5] * (len(b) - 10)
    if len(sys.argv) > 3:
        q = [99] + [int(ch) for ch in sys.argv[3]]
    eta_zero = None
    if use_D:
        c = A.sum(1)
        eta_zero = {}
        for m in range(10):
            e = A.T @ (b * c ** m) - b * (1 - c ** (m + 1)) / (m + 1)
            eta_zero[m] = frozenset(j for j in range(len(b)) if abs(e[j]) < 1e-9)
    G = System(A, b, q, use_D=use_D, eta_zero=eta_zero)
    v = G.point(A, b)
    g = np.array([float(z) for z in G.evaluate(v)])
    print("max|G| at the float point", np.max(np.abs(g)))
    J = G.jac_cstep(v)
    sv = np.linalg.svd(J, compute_uv=False)
    print("J_G", J.shape, "sv: max", f"{sv[0]:.2e}", "smallest 12:", " ".join(f"{x:.2e}" for x in sv[-12:]))
    ratio = sv[:-1] / sv[1:]
    k = int(np.argmax(ratio))
    print(f"largest gap after sv #{k + 1}: {sv[k]:.2e} -> {sv[k + 1]:.2e}")
