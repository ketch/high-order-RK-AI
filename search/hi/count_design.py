"""Count parameters and remaining order conditions of a Stepanov-type order-11 design (order-11 searcher, 2026-12-04).

Notation. s stages, b weights, c nodes, A the tableau; Phi(u) in R^s the elementary weight vector of tree u
(Phi(.) = 1, Phi([u1..um]) = prod_k A Phi(u_k)); |u| the order of u. Weighted stages have stage order q = 5,
i.e. (A Phi(u))_i = c_i^{|u|+1} / ((|u|+1) gamma(u)) for |u| <= 5, and b satisfies B(11) by quadrature.

Then every tree whose root branches all have order <= 6 holds automatically. The other trees of order <= 11
are [u, (branches of total order m)] with |u| >= 6, |u| + m <= 10, m = 0..4, and their conditions are
    eta_m . Phi(u) = 0  for all u with |u| <= 10 - m,       eta_m = A^T C^m b - (1 - c^{m+1}) b / (m + 1),
where C = diag(c). eta_m . Phi(u) = 0 holds automatically for |u| <= 5, and eta_m[s] = 0 because c_s = 1.
With V_n = span{Phi(u): |u| <= n} and U = V_5 + span(e_s), the number of remaining independent conditions is
(generically)
    N_res = sum_{m=0}^{4} [dim(V_{10-m} + U) - dim U],
and the expected dimension of the solution set is nparams - N_res, where nparams counts the free entries of
the structured parametrization (structured2.System): per row i, i minus the rank of its stage-order system,
plus the free nodes, plus the weight splits. This is a count, not a proof (genericity is assumed).

Usage:
    python count_design.py DESIGN [DESIGN ...]      (designs from designs_hi; builds a consistent point)
    python count_design.py --sol FILE [FILE ...]    (stored solutions in the rkjit layout, s from the length)
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from rkorder import gamma, order, trees  # noqa: E402

TREES = {n: trees(n) for n in range(1, 11)}


def phis(A, nmax=10):
    s = A.shape[0]
    ph = {}
    for n in range(1, nmax + 1):
        for t in TREES[n]:
            v = np.ones(s)
            for u in t:
                v = v * (A @ ph[u])
            ph[t] = v
    return ph


def rank(M, tol=1e-9):
    if M.shape[1] == 0:
        return 0, np.array([])
    Mn = M / np.maximum(np.linalg.norm(M, axis=0), 1e-300)
    sv = np.linalg.svd(Mn, compute_uv=False)
    return int(np.sum(sv > tol * sv[0])), sv


def count(A, b, c, verbose=True, tol=1e-9):
    s = A.shape[0]
    ph = phis(A)
    es = np.zeros(s)
    es[-1] = 1.0
    V = {}
    for n in range(1, 11):
        V[n] = np.column_stack([ph[t] for k in range(1, n + 1) for t in TREES[k]])
    U = np.column_stack([V[5], es])
    rU, _ = rank(U, tol)
    dims = {n: rank(V[n], tol)[0] for n in range(1, 11)}
    terms = []
    gaps = []
    for m in range(5):
        r, sv = rank(np.column_stack([V[10 - m], U]), tol)
        terms.append(r - rU)
        if r < len(sv):
            gaps.append(sv[r - 1] / sv[r])
    nres = sum(terms)
    if verbose:
        print(f"  dim V_n (n=1..10): {[dims[n] for n in range(1, 11)]}, dim U = {rU}")
        print(f"  N_res terms m=0..4: {terms} -> N_res = {nres};  min sv gap at the cuts {min(gaps) if gaps else float('nan'):.1e}")
    return nres, dims, terms


def struct_params(design, A, tol=1e-9):
    """Free parameters of structured2.System at the consistent point A (pivot ranks computed here)."""
    s = len(design["node"])
    qmax = max(design["order"])
    small = [t for n in range(1, qmax + 1) for t in trees(n)]
    ph = phis(A, qmax)
    nz = 0
    for i in range(1, s):
        ct = [t for t in small if order(t) <= design["order"][i]]
        M = np.array([ph[t][:i] for t in ct])
        r = np.linalg.matrix_rank(M, tol=tol * max(1, np.abs(M).max()))
        nz += i - r
    nfree_c = sum(1 for i in range(1, s) if design["node"][i] is None)
    from structured2 import node_groups
    nsplit = sum(len(st) - 1 for _, st in node_groups(design))
    return nz + nfree_c + nsplit, (nz, nfree_c, nsplit)


def design_b(design, A):
    from structured2 import node_groups, quad_weights
    s = len(design["node"])
    groups = node_groups(design)
    w = quad_weights([v for v, _ in groups])
    b = np.zeros(s)
    for (v, st), wk in zip(groups, w):
        b[list(st)] = wk / len(st)
    return b


def main():
    args = sys.argv[1:]
    if args and args[0] == "--sol":
        for f in args[1:]:
            x = np.loadtxt(f, comments="#").ravel()
            s = int(round((-1 + np.sqrt(1 + 8 * len(x))) / 2))
            assert s * (s + 1) // 2 == len(x), f
            A = np.zeros((s, s))
            il = np.tril_indices(s, -1)
            A[il] = x[:len(il[0])]
            b = x[len(il[0]):]
            print(os.path.basename(f), "s =", s)
            count(A, b, A.sum(1))
        return
    import designs_hi
    from structured2 import consistent_point
    for name in args:
        d = designs_hi.DESIGNS[name]
        qmax = max(d["order"])
        small = [t for n in range(1, qmax + 1) for t in trees(n)]
        A = consistent_point(d, small, np.random.default_rng(12345))
        b = design_b(d, A)
        npar, parts = struct_params(d, A)
        print(name, "s =", len(d["node"]), "nparams =", npar, parts)
        nres, _, _ = count(A, b, A.sum(1))
        print(f"  expected dimension = {npar - nres}")


if __name__ == "__main__":
    main()
