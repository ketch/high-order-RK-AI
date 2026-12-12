"""Common code for check B of realization/erk_dirk_map/NOTES.md (written independently of the note's scripts).

Tableau triples (A, D, z): left end (A, C = diag(A1), z = 1); right end (reflected) (Pi A^T Pi, Pi (I-C) Pi, Pi b^T).
G_k = span of the pairs (w(A,D) z, w(J,t) 1), |w| <= k, in K^n x P_k. Since (D^j z, t^j) lies in G_k,
F_k = {x : (x,0) in G_k} = span of the columns of X - V P, where [X; P] is a basis of G_k and V = [z, Dz, .., D^k z].
d_k = dim G_k - (k+1).  All arithmetic in mpmath (numpy object arrays); ranks by pivoted Gram-Schmidt with the
smallest accepted and largest rejected relative residual recorded (the "gap").
"""
import json
from pathlib import Path
import numpy as np
import mpmath as mp

ROOT = Path(__file__).resolve().parents[3]   # repository root
R = ROOT / "realization"

ERK = {
    "e12s": R / "../search/solutions/s19_p12_realization_smallcoef.txt",
    "e12b": R / "../search/solutions/s19_p12_realization_balanced.txt",
    "e13": R / "../search/solutions/s22_p13_realization_first.txt",
    "e14s": R / "../search/solutions/s25_p14_realization_small.txt",
    "e14f": R / "../search/solutions/s25_p14_realization_first.txt",
    "e15": R / "../search/solutions/s28_p15_realization_first.txt",
    "e16": R / "../search/solutions/s31_p16_realization_first.txt",
    "e17": R / "../search/solutions/s35_p17_realization_first.txt",
}
DIRK = {
    "d14f": R / "dirk/order14_nonlinear/methods/s20_p14_first.txt",
    "d14s": R / "dirk/order14_nonlinear/methods/s20_p14_second.txt",
    "d15f": R / "dirk/order15/methods/s23_p15_first.txt",
    "d15s": R / "dirk/order15/methods/s23_p15_second.txt",
    "d16f": R / "dirk/order16b/methods/s26_p16_first.txt",
    "d16s": R / "dirk/order16b/methods/s26_p16_small.txt",
    "d17": R / "dirk/order17/methods/s29_p17_first.txt",
    "d18f": R / "dirk/order18b/methods/s32_p18_first.txt",
    "d18s": R / "dirk/order18b/methods/s32_p18_second.txt",
    "d18m": R / "dirk/order18b/methods/s32_p18_small.txt",
    "d19": R / "dirk/order20/methods/s36_p19_first.txt",
}
# (ERK order p, list of ERK keys, list of DIRK keys)
PAIRS = [
    (12, ["e12s", "e12b"], ["d14f", "d14s"]),
    (13, ["e13"], ["d15f", "d15s"]),
    (14, ["e14s", "e14f"], ["d16f", "d16s"]),
    (15, ["e15"], ["d17"]),
    (16, ["e16"], ["d18f", "d18s", "d18m"]),
    (17, ["e17"], ["d19"]),
]
ZHANG_JSON = ROOT / "external/RKResearch/ai-generated/research/causal-profile-reduction/dirk-order10-eleven-real-coefficients.json"


def read_method(path):
    """Read lines 'a i j value', 'b i value' (1-based). Returns A (n x n object array of mpf), b."""
    ent, bent = {}, {}
    for line in open(path):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        t = line.split()
        if t[0] == "a":
            i, j = int(t[1]), int(t[2])
            assert j <= i, (path, line)
            assert (i, j) not in ent
            ent[(i, j)] = mp.mpf(t[3])
        elif t[0] == "b":
            bent[int(t[1])] = mp.mpf(t[2])
        else:
            raise ValueError("unexpected line in %s: %s" % (path, line[:60]))
    n = max(bent)
    assert sorted(bent) == list(range(1, n + 1))
    assert max(i for i, j in ent) <= n
    A = np.array([[mp.mpf(0)] * n for _ in range(n)], dtype=object)
    for (i, j), v in ent.items():
        A[i - 1, j - 1] = v
    b = np.array([bent[i] for i in range(1, n + 1)], dtype=object)
    return A, b


# ---------------- Zhang's exact DIRK (10,11), from his JSON (tower Q(k)(r8)(r9)) ----------------
def _rat(x):
    return mp.mpf(int(x[0])) / int(x[1])


def _ev_k(c, k):          # list over k-degree of rationals
    return sum(_rat(q) * k ** i for i, q in enumerate(c))


def _ev_r8(c, k, r8):     # list over r8-degree of Q(k)-elements
    return sum(_ev_k(q, k) * r8 ** i for i, q in enumerate(c))


def _ev_r9(c, k, r8, r9):
    return sum(_ev_r8(q, k, r8) * r9 ** i for i, q in enumerate(c))


def _root_in(f, lo, hi):
    flo, fhi = f(lo), f(hi)
    assert flo * fhi < 0, "no sign change in bracket"
    for _ in range(mp.mp.prec + 20):          # bisection to full precision
        mid = (lo + hi) / 2
        fm = f(mid)
        if fm == 0:
            return mid
        if (fm < 0) == (flo < 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return (lo + hi) / 2


def zhang_exact():
    """Evaluate Zhang's DIRK(10,11) from the exact export at the current mp precision.
    Returns A, b, c (nodes as exported), and the root values; checks root uniqueness in the brackets."""
    d = json.loads(ZHANG_JSON.read_text())
    br = d["real_roots_open_decimal_brackets"]
    fk = lambda x: sum(_rat(q) * x ** i for i, q in enumerate(d["mod_k"]))
    k = _root_in(fk, mp.mpf(br["k"][0]), mp.mpf(br["k"][1]))
    f8 = lambda x: sum(_ev_k(q, k) * x ** i for i, q in enumerate(d["mod_r8"]))
    r8 = _root_in(f8, mp.mpf(br["r8"][0]), mp.mpf(br["r8"][1]))
    f9 = lambda x: sum(_ev_r8(q, k, r8) * x ** i for i, q in enumerate(d["mod_r9"]))
    r9 = _root_in(f9, mp.mpf(br["r9"][0]), mp.mpf(br["r9"][1]))
    # uniqueness of the real roots inside the brackets
    for f, deg, (lo, hi) in [(fk, 3, br["k"]), (f8, 3, br["r8"]), (f9, 2, br["r9"])]:
        coeffs = [f(mp.mpf(0))]
        roots = mp.polyroots([c for c in reversed(_coeffs(f, deg))], maxsteps=200, extraprec=200)
        inside = [r for r in roots if abs(mp.im(r)) < mp.mpf(10) ** (-20) and mp.mpf(lo) < mp.re(r) < mp.mpf(hi)]
        assert len(inside) == 1, ("root not unique in bracket", roots)
    M = d["matrix_lower_triangular"]
    n = len(M)
    A = np.array([[mp.mpf(0)] * n for _ in range(n)], dtype=object)
    for i, row in enumerate(M):
        for j, e in enumerate(row):
            A[i, j] = _ev_r9(e, k, r8, r9)
    b = np.array([_ev_r9(e, k, r8, r9) for e in d["weights"]], dtype=object)
    c = np.array([_ev_r9(e, k, r8, r9) for e in d["nodes"]], dtype=object)
    res11 = [_ev_r9(e, k, r8, r9) for e in d["star11_residual"]]
    return A, b, c, (k, r8, r9), res11


def _coeffs(f, deg):
    """Coefficients (ascending) of a polynomial f of degree deg, by interpolation at 0..deg."""
    xs = [mp.mpf(i) for i in range(deg + 1)]
    V = mp.matrix([[x ** j for j in range(deg + 1)] for x in xs])
    y = mp.matrix([f(x) for x in xs])
    sol = mp.lu_solve(V, y)
    return [sol[i] for i in range(deg + 1)]


# ---------------- triples ----------------
def left_triple(A, b):
    n = len(b)
    c = A.dot(np.array([mp.mpf(1)] * n, dtype=object))
    return A, c, np.array([mp.mpf(1)] * n, dtype=object)


def right_triple(A, b):
    n = len(b)
    c = A.dot(np.array([mp.mpf(1)] * n, dtype=object))
    Ar = np.array([[A[n - 1 - j, n - 1 - i] for j in range(n)] for i in range(n)], dtype=object)
    Dr = np.array([1 - c[n - 1 - i] for i in range(n)], dtype=object)
    zr = np.array([b[n - 1 - i] for i in range(n)], dtype=object)
    return Ar, Dr, zr


# ---------------- linear algebra helpers ----------------
def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def nrm(u):
    return mp.sqrt(dot(u, u))


def pivoted_gs(basis, cands, tol):
    """Add the candidates to the orthonormal list `basis` by pivoted Gram-Schmidt (two passes).
    Returns (new vectors, smallest accepted residual, largest rejected residual) (absolute norms)."""
    work = []
    for v in cands:                  # residuals are absolute: candidates come from O(1) vectors, never rescaled
        v = np.array(v, dtype=object)
        for _ in range(2):
            for q in basis:
                v = v - dot(q, v) * q
        work.append(v)
    new, amin, rmax = [], None, mp.mpf(0)
    while work:
        norms = [nrm(v) for v in work]
        i = max(range(len(work)), key=lambda t: norms[t])
        if norms[i] <= tol:
            rmax = norms[i]
            break
        q = work.pop(i) / norms[i]
        for q2 in basis + new:                  # re-orthogonalize the pivot
            q = q - dot(q2, q) * q2
        q = q / nrm(q)
        amin = norms[i] if amin is None else min(amin, norms[i])
        new.append(q)
        work = [v - dot(q, v) * q for v in work]
    basis.extend(new)
    return new, amin, rmax


def profile(A, D, z, kmax, tol=mp.mpf(10) ** -40):
    """Return dict with d[k], gaps, pivot sets of F_k (1-based stages), orthonormal F_k bases, for k = 0..kmax."""
    n = len(z)
    L = n + kmax + 1
    one = np.array([mp.mpf(0)] * L, dtype=object)
    v0 = one.copy()
    v0[:n] = z
    v0[n] = mp.mpf(1)

    def opA(v):
        w = np.array([mp.mpf(0)] * L, dtype=object)
        w[:n] = A.dot(v[:n])
        for j in range(kmax):                       # J t^j = t^(j+1)/(j+1)
            w[n + j + 1] = v[n + j] / (j + 1)
        assert v[n + kmax] == 0 or abs(v[n + kmax]) < mp.mpf(10) ** -200
        return w

    def opD(v):
        w = np.array([mp.mpf(0)] * L, dtype=object)
        w[:n] = D * v[:n]
        for j in range(kmax):
            w[n + j + 1] = v[n + j]
        return w

    basis = []
    new, amin, rmax = pivoted_gs(basis, [v0], tol)
    out = {"d": [], "gapG": [], "piv": [], "gapF": [], "gapP": [], "F": []}
    Vcols = [np.array(z, dtype=object)]
    for k in range(kmax + 1):
        if k > 0:
            cands = [opA(v) for v in new] + [opD(v) for v in new]
            new, amin, rmax = pivoted_gs(basis, cands, tol)
            Vcols.append(D * Vcols[-1])
        r = len(basis)
        out["gapG"].append((amin, rmax))
        dk = r - (k + 1)
        out["d"].append(dk)
        # F_k = span of columns of X - V P
        cols = []
        for q in basis:
            x = q[:n].copy()
            for j in range(k + 1):
                x = x - q[n + j] * Vcols[j]
            for j in range(k + 1, kmax + 1):
                assert abs(q[n + j]) < mp.mpf(10) ** -100
            cols.append(x)
        Fb = []
        _, fa, fr = pivoted_gs(Fb, cols, tol)
        assert len(Fb) == dk, ("rank of X - V P differs from dim G_k - (k+1)", k, len(Fb), dk)
        out["gapF"].append((fa, fr))
        out["F"].append(Fb)
        # pivots: rows of the n x dk matrix [Fb], top to bottom
        piv, rb, pa, pr = [], [], None, mp.mpf(0)
        for i in range(n):
            row = np.array([f[i] for f in Fb], dtype=object)
            for _ in range(2):
                for q in rb:
                    row = row - dot(q, row) * q
            rn = nrm(row) if dk > 0 else mp.mpf(0)
            if rn > tol:
                piv.append(i + 1)
                rb.append(row / rn)
                pa = rn if pa is None else min(pa, rn)
            else:
                pr = max(pr, rn)
        assert len(piv) == dk
        out["piv"].append(piv)
        out["gapP"].append((pa, pr))
    return out


def combined_orders(piv, n):
    """Combined order of stage i: largest j with i not a pivot of F_j (99 if never a pivot)."""
    res = []
    for i in range(1, n + 1):
        js = [j for j in range(len(piv)) if i in piv[j]]
        res.append(99 if not js else min(js) - 1)
    return res


def fmt(x, d=2):
    return "None" if x is None else mp.nstr(x, d)
