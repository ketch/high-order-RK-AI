"""hyperplanes(G, H, x, q, k): all functionals (up to scale) on P_H that kill W_x(H) and not U_H (copied from d4_search.py)."""
import itertools
from gf import rref, nullspace, dot



def hyperplanes(G, H, x, q, k):
    """all nu (up to scale) on P_H killing W_x(H) and not U_H, as vectors of length k+1."""
    W = G.W(H, x)
    rows = [w[:H + 1] for w in W]
    N = nullspace(rows, H + 1, q) if rows else [[1 if i == l else 0 for i in range(H + 1)] for l in range(H + 1)]
    # functionals modulo those killing U_H: enumerate the projective space of span(N) restricted to U_H
    B = [b[:H + 1] for b in G.U[H]]
    vals = [[dot(n, b, q) for b in B] for n in N]           # each n as a functional on U_H
    R = rref(vals, q)
    s = len(R)
    out = []
    for lead in range(s):
        for rest in itertools.product(range(q), repeat=s - lead - 1):
            coef = [0] * lead + [1] + list(rest)
            phi = [sum(c * r[i] for c, r in zip(coef, R)) % q for i in range(len(B))]
            # lift phi (values on the basis B of U_H) to a functional on P_H that kills W: solve in span(N)
            # find combination of N with these values: solve vals^T a = phi
            # solve by nullspace of [vals^T | -phi]
            Maug = [[vals[a][i] for a in range(len(N))] + [(-phi[i]) % q] for i in range(len(B))]
            ns = nullspace(Maug, len(N) + 1, q)
            sol = None
            for v in ns:
                if v[-1] % q:
                    iv = pow(v[-1], q - 2, q)
                    sol = [c * iv % q for c in v[:-1]]
                    break
            assert sol is not None
            nu = [sum(sol[a] * N[a][i] for a in range(len(N))) % q for i in range(H + 1)] + [0] * (k - H)
            out.append(nu)
    return out
