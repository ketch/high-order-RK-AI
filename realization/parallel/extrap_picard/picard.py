"""Picard (deferred correction with theta = 0) skeletons with free weights b.
Usage: python3 picard.py PMAX NODES...   (NODES: comma-separated rationals in (0,1], e.g. 1/2,1 ; several sets allowed)
Skeleton with depth D and node set c_1..c_m: stage 1 = y0 (node 0); level 1: Y_i = y0 + c_i f(y0);
level k = 2..D-1: Y_i^[k] = y0 + sum_j a_ij f(Y_j^[k-1]) + a_i0 f(y0), a = integrals from 0 to c_i of the Lagrange
basis on the points {0, c_1, ..., c_m} (interpolatory quadrature; values at 0 from stage 1). This is discrete Picard
iteration started from the constant predictor y0, so every level has m stages (m processors) and the depth is D.
For each D <= PMAX: the largest order p <= D for which the order conditions (linear in b, b free on all stages) are
consistent (mod prime), with the order of the plain Picard output y0 + sum (quadrature weights) f(Y^[D-1]) for
comparison."""
import sys, numpy as np, skel
from fractions import Fraction as Fr

pmax = int(sys.argv[1])


def lagrange_integrals(pts, x):
    """int_0^x l_j(t) dt for the Lagrange basis on pts (exact, via monomial integration)"""
    out = []
    for j, xj in enumerate(pts):
        # polynomial coefficients of l_j
        coef = [Fr(1)]
        den = Fr(1)
        for k, xk in enumerate(pts):
            if k != j:
                coef = [Fr(0)] + coef  # multiply by t
                for i in range(len(coef) - 1):
                    coef[i] -= xk * coef[i + 1]
                den *= (xj - xk)
        out.append(sum(c * x ** (i + 1) / (i + 1) for i, c in enumerate(coef)) / den)
    return out


for arg in sys.argv[2:]:
    c = [Fr(x) for x in arg.split(',')]
    m = len(c)
    pts = [Fr(0)] + c
    Aint = [lagrange_integrals(pts, ci) for ci in c]   # m x (m+1)
    bq = lagrange_integrals(pts, Fr(1))               # quadrature weights for the plain output
    print(f'nodes {arg} (m = {m} processors):', flush=True)
    for D in range(2, pmax + 1):
        s = 1 + m * (D - 1)
        A = [[Fr(0)] * s for _ in range(s)]
        for i in range(m):
            A[1 + i][0] = c[i]
        for k in range(2, D):
            base = 1 + m * (k - 1); prev = 1 + m * (k - 2)
            for i in range(m):
                A[base + i][0] = Aint[i][0]
                for j in range(m):
                    A[base + i][prev + j] = Aint[i][1 + j]
        best = 0
        for p in range(1, D + 1):
            T = skel.trees_upto(p)
            M = np.concatenate([skel.phi_mod(A, T), skel.rhs_mod(T)[:, None]], axis=1)
            P = skel.project(M, min(s + 12, len(T)))
            if skel.feasible(P, range(s))[1]:
                best = p
            else:
                break
        # plain Picard output
        b = [Fr(0)] * s
        b[0] = bq[0]
        last = 1 + m * (D - 2)
        for j in range(m):
            b[last + j] += bq[1 + j]
        rep = skel.exact_order_report(A, b, skel.trees_upto(D))
        plain = max([q for q in range(1, D + 1) if all(rep[o][1] == 0 for o in range(1, q + 1))], default=0)
        print(f'  depth {D}: {s} stages; free b: order {best}; plain Picard output: order {plain}', flush=True)
