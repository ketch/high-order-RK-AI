"""Krylov coordinates for G(omega;p,s) (proof NOTES Sec. 7).
On the open set Omega_K = {c_2 a_32 a_43 ... a_{s,s-1} != 0} the vectors K e_j = A^{j-1} c (stages 2..s,
j = 1..s-1) form a lower-triangular invertible basis K. Then A K = K N (N = lower shift), C K = K T with T
lower triangular, diag(T) = (c_2, ..., c_s), and l = b^T K has l_j = b^T A^{j-1} c. A word w in {A, C} gives
b^T w c = l w(N, T) e_1. So G(omega;p,s) restricted to Omega_K maps into the RELAXED system
    l w(N,T) e_1 = int_0^1 omega (w.t)   for all |w| <= p-2,
in the unknowns T (lower triangular) and l (l_j for j <= p-1 is fixed by the pure-A words). The relaxed
system does not impose that T comes from a tableau, so its emptiness implies emptiness on Omega_K only.
Functions: system(p, s, omega) -> (T, l, equations as sympy expressions); to_krylov(A, b) for exact witnesses."""
import itertools
import sympy as sp

t = sp.Symbol("t")


def exact(w, omega):
    poly = t
    for op in reversed(w):
        poly = sp.integrate(poly, (t, 0, t)) if op == "A" else t * poly
    return sp.integrate(sp.expand(omega * poly), (t, 0, 1))


def system(p, s, omega, prefix="t"):
    m = s - 1
    T = sp.zeros(m, m)
    for i in range(m):
        for j in range(i + 1):
            T[i, j] = sp.Symbol(f"{prefix}{i + 1}_{j + 1}")
    N = sp.zeros(m, m)
    for j in range(m - 1):
        N[j + 1, j] = 1
    l = [exact("A" * (j - 1), omega) if j <= p - 1 else sp.Symbol(f"l{j}") for j in range(1, m + 1)]
    L = sp.Matrix([l])
    e1 = sp.zeros(m, 1); e1[0] = 1
    eqs = []
    for k in range(0, p - 1):
        for w in itertools.product("AC", repeat=k):
            if "C" not in w:
                continue
            v = e1
            for op in reversed(w):
                v = (N if op == "A" else T) * v
            eqs.append(sp.expand((L * v)[0] - exact(w, omega)))
    return T, N, L, eqs


def to_krylov(A, b):
    """A: s x s (lists of Fractions/sympy Rationals), b: length s. Returns T, l (exact)."""
    A = sp.Matrix(A); b = sp.Matrix(b); s = A.rows
    c = A * sp.ones(s, 1)
    cols, v = [], c
    for j in range(s - 1):
        cols.append(v[1:, 0]); v = A * v
    K = sp.Matrix.hstack(*cols)
    assert K.det() != 0, "witness not in Omega_K"
    T = K.inv() * sp.diag(*list(c[1:, 0])) * K
    l = (b[1:, 0].T * K)
    return sp.simplify(T), l
