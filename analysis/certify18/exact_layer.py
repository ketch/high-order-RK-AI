"""Exact solution of the linear layer of the lob18 design over a number field F (certifier18, 2026-12-04).

Notation as in linear_layer18.py: with c (nodes) and b (weights) given exactly in F, the equations
  q_k(i) = 0 (k = 1..order_i; k = 1 is the row sum A 1 = c), a_i2 = 0 (i >= 4), a_i3 = 0 (i >= z3+1),
  d_0(j) = 0 (all columns), d_n(j) = 0 (n = 1..3, columns 1..7), cluster sums of d_1..d_3 = 0, d_4(j) = 0
  (columns 2..6)
are linear in the 153 entries of A (stage indices 1-based in names, 0-based in code). solve_layer returns an
exact RREF: consistency (no pivot in the right-hand side), pivot and free unknowns, and the affine
parametrization A = A0 + sum_f t_f N_f in F.
"""
from nf import NFE  # noqa: F401

S = 18
IL = [(i, j) for i in range(S) for j in range(i)]
IDX = {ij: k for k, ij in enumerate(IL)}
NA = len(IL)
CL = [(10, 11), (12, 13), (14, 15), (8, 16), (9, 17)]


def layer_equations(F, c, b, order, z3, extra=()):
    """List of (row dict col -> F element, rhs F element, name). extra: additional (row, rhs, name)."""
    eqs = []
    one = F(1)
    for i in range(1, S):
        for k in range(1, order[i] + 1):
            eqs.append(({IDX[(i, j)]: c[j] ** (k - 1) for j in range(i)}, c[i] ** k / k, f"q{k}({i+1})"))
    for i in range(3, S):
        eqs.append(({IDX[(i, 1)]: one}, F(0), f"a{i+1},2"))
    for i in range(z3, S):
        eqs.append(({IDX[(i, 2)]: one}, F(0), f"a{i+1},3"))

    def dco(n, j):
        return ({IDX[(i, j)]: b[i] * c[i] ** n for i in range(j + 1, S) if not b[i].is_zero()},
                b[j] * (1 - c[j] ** (n + 1)) / (n + 1))

    for j in range(S - 1):
        r, v = dco(0, j)
        eqs.append((r, v, f"d0({j+1})"))
    for n in (1, 2, 3):
        for j in range(7):
            r, v = dco(n, j)
            eqs.append((r, v, f"d{n}({j+1})"))
        for cl in CL:
            row, rhs = {}, F(0)
            for m in cl:
                r, v = dco(n, m - 1)
                for k, x in r.items():
                    row[k] = row[k] + x if k in row else x
                rhs = rhs + v
            eqs.append((row, rhs, f"d{n}sum{cl}"))
    for j in range(1, 6):
        r, v = dco(4, j)
        eqs.append((r, v, f"d4({j+1})"))
    eqs.extend(extra)
    return eqs


def rref(F, eqs, ncols=NA, order_cols=None):
    """Exact Gauss-Jordan elimination. Rows as dicts with the rhs at key ncols.
    Returns (pivots dict col -> row, inconsistent list of names, dependent list of names)."""
    piv = {}
    incons, dep = [], []
    colrank = order_cols or list(range(ncols))
    pos = {cidx: r for r, cidx in enumerate(colrank)}
    for row, rhs, name in eqs:
        r = {k: v for k, v in row.items() if not v.is_zero()}
        if not rhs.is_zero():
            r[ncols] = rhs
        # reduce by existing pivots
        changed = True
        while changed:
            changed = False
            for k in sorted([k for k in r if k in piv], key=lambda k: pos[k]):
                if k not in r:
                    continue
                f = r[k]
                for kk, vv in piv[k].items():
                    nv = (r[kk] - f * vv) if kk in r else (-f * vv)
                    if nv.is_zero():
                        r.pop(kk, None)
                    else:
                        r[kk] = nv
                changed = True
        keys = [k for k in r if k != ncols]
        if not keys:
            if ncols in r:
                incons.append(name)
            else:
                dep.append(name)
            continue
        p = max(keys, key=lambda k: pos[k])          # pivot on the last column in the given order
        inv = r[p].inv()
        r = {k: v * inv for k, v in r.items()}
        for q, prow in piv.items():
            if p in prow:
                f = prow[p]
                for kk, vv in r.items():
                    nv = (prow[kk] - f * vv) if kk in prow else (-f * vv)
                    if nv.is_zero():
                        prow.pop(kk, None)
                    else:
                        prow[kk] = nv
        piv[p] = r
    return piv, incons, dep


def parametrize(F, piv, ncols=NA):
    """A0 (dict col -> F) and null vectors N_f (dict free col -> dict col -> F)."""
    free = [k for k in range(ncols) if k not in piv]
    A0 = {p: (r[ncols] if ncols in r else F(0)) for p, r in piv.items()}
    N = {}
    for f in free:
        v = {f: F(1)}
        for p, r in piv.items():
            if f in r:
                v[p] = -r[f]
        N[f] = v
    return A0, N, free
