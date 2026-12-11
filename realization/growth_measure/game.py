"""The one-end problem for linear problems as a game on polynomial spaces (see NOTES.md, Section 1).

State: U[j] subset of P_j (j = 0..k), the polynomials of the columns of E_j that vanish on the
stages so far; stored as a basis in reduced row echelon form (rows = coefficient vectors of length
k+1, coefficient of t^i at index i), modulo a prime p.
Move (one stage) with node x and order H: a hyperplane K of U[H] that contains
W_x(H) = J U[H-1] + (t-x) U[H-1]; then U[j] <- U[j] cap K for all j <= H.
Only maximal moves are generated: K does not extend to order H+1 (H < k), see NOTES.md.
"""
import itertools


def inv(a, p):
    return pow(a, p - 2, p)


def rref(rows, p):
    """RREF of a list of vectors (lists) modulo p; returns (tuple of row tuples, pivot list)."""
    M = [list(r) for r in rows if any(r)]
    piv = []
    r = 0
    ncol = len(M[0]) if M else 0
    for c in range(ncol):
        sel = None
        for i in range(r, len(M)):
            if M[i][c] % p:
                sel = i
                break
        if sel is None:
            continue
        M[r], M[sel] = M[sel], M[r]
        iv = inv(M[r][c], p)
        M[r] = [(v * iv) % p for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                f = M[i][c]
                M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
        piv.append(c)
        r += 1
        if r == len(M):
            break
    return tuple(tuple(v) for v in M[:r]), piv


def initial(k, p):
    U = []
    for j in range(k + 1):
        U.append(tuple(tuple(1 if i == l else 0 for i in range(k + 1)) for l in range(j + 1)))
    return tuple(U)


def Jop(u, p, invs):
    # integral from 0: t^i -> t^(i+1)/(i+1); u has degree < k
    n = len(u)
    return [0] + [(u[i] * invs[i + 1]) % p for i in range(n - 1)]


def tminus(u, x, p):
    n = len(u)
    return [((u[i - 1] if i else 0) - x * u[i]) % p for i in range(n)]


def W_of(U, H, x, p, invs):
    if H == 0:
        return ()
    rows = []
    for u in U[H - 1]:
        rows.append(Jop(u, p, invs))
        rows.append(tminus(u, x, p))
    return rref(rows, p)[0]


def pivots(B):
    out = []
    for r in B:
        for i, v in enumerate(r):
            if v:
                out.append(i)
                break
    return out


def nullspace(C, ncols, p):
    """Basis of {lam : C lam = 0} for C given as list of rows of length ncols."""
    R, piv = rref(C, p) if C else ((), [])
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        v = [0] * ncols
        v[f] = 1
        for row, pc in zip(R, piv):
            v[pc] = (-row[f]) % p
        basis.append(v)
    return basis


def proj_points(basis, p):
    """All projective points of the span of basis (first nonzero coefficient 1)."""
    r = len(basis)
    n = len(basis[0]) if basis else 0
    for lead in range(r):
        for rest in itertools.product(range(p), repeat=r - lead - 1):
            coef = [0] * lead + [1] + list(rest)
            yield [sum(c * b[i] for c, b in zip(coef, basis)) % p for i in range(n)]


def dot(a, b, p):
    return sum(x * y for x, y in zip(a, b)) % p


def cut(B, nu, p):
    """B cap ker(nu) for an RREF basis B."""
    vals = [dot(r, nu, p) for r in B]
    idx = next((i for i, v in enumerate(vals) if v), None)
    if idx is None:
        return B
    piv = B[idx]
    iv = inv(vals[idx], p)
    rows = []
    for i, r in enumerate(B):
        if i == idx:
            continue
        if vals[i]:
            f = vals[i] * iv % p
            rows.append([(a - f * b) % p for a, b in zip(r, piv)])
        else:
            rows.append(list(r))
    return rref(rows, p)[0] if rows else ()


def in_span(S, v, p):
    R, _ = rref(list(S) + [v], p)
    return len(R) == len(rref(list(S), p)[0]) if S else not any(v)


def moves(U, k, p, invs, xs, maximal=True):
    """Yield (H, x, nu, newU) for all maximal moves with node in xs."""
    for H in range(k + 1):
        B = U[H]
        if not B:
            continue
        pv = pivots(B)
        for x in xs:
            W = W_of(U, H, x, p, invs)
            C = [[w[c] for c in pv] for w in W]
            N = nullspace(C, len(pv), p)
            if not N:
                continue
            W1 = W_of(U, H + 1, x, p, invs) if (maximal and H < k) else None
            for lam in proj_points(N, p):
                nu = [0] * (k + 1)
                for c, l in zip(pv, lam):
                    nu[c] = l
                if W1 is not None:
                    K = cut(B, nu, p)
                    S = rref(list(W1) + list(K), p)[0]
                    rS = len(S)
                    if any(len(rref(list(S) + [list(b)], p)[0]) > rS for b in B):
                        continue  # extends to order H+1: dominated
                newU = list(U)
                for j in range(H + 1):
                    newU[j] = cut(U[j], nu, p)
                yield H, x, nu, tuple(newU)


def scale_key(U, k, p, c):
    pw = [pow(c, i, p) for i in range(k + 1)]
    return tuple(rref([[(v * w) % p for v, w in zip(r, pw)] for r in B], p)[0] if B else () for B in U)


def canon(U, k, p, scales):
    return min(scale_key(U, k, p, c) for c in scales)
