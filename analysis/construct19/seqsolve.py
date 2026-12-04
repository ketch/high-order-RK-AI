"""Constructor (2026-12-04): simulate a block-triangular ('sequence of linear solves') construction numerically.

Given an ordered list of blocks of variables (fullsys.var_names), block 0 = free parameters, this
  1. finds, for each equation of fullsys.Full, the block in which it completes (its last variable),
  2. checks that every equation completing in block k is affine in the block-k variables (second differences),
  3. reports |block|, #equations, rank of the block Jacobian, and
  4. (optionally) perturbs the free parameters and solves block by block (one Gauss-Newton step = exact solve
     for affine equations, least squares if overdetermined), reporting the residual of each block; finally it
     evaluates all order conditions of order <= 11 of the resulting tableau.
"""
import random
import mpmath as mp
from fullsys import Full, var_names, from_point
from ordercheck import residuals


def jac_cols(full, V, vars_, h):
    F0 = full.F(V)
    cols = {}
    for x in vars_:
        V2 = dict(V); V2[x] = V[x] + h
        F1 = full.F(V2)
        cols[x] = [(a - b) / h for a, b in zip(F1, F0)]
    return F0, cols


def structure(full, V, names):
    """variables each equation depends on (exact zero test at a random non-solution point)."""
    random.seed(1)
    Vr = {k: v * (1 + mp.mpf(random.random()) / 10) + mp.mpf(random.random()) / 100 for k, v in V.items()}
    F0, cols = jac_cols(full, Vr, names, mp.mpf(10) ** -20)
    deps = [set() for _ in F0]
    for x in names:
        for e, val in enumerate(cols[x]):
            if val != 0:
                deps[e].add(x)
    return deps, Vr


def plan(full, V, blocks, check_affine=True, verbose=True):
    names = var_names()
    blk = {}
    for k, B in enumerate(blocks):
        for x in B:
            assert x not in blk, x
            blk[x] = k
    missing = [x for x in names if x not in blk]
    assert not missing, missing
    deps, Vr = structure(full, V, names)
    eqn = full.eqnames
    comp = [max(blk[x] for x in dep) if dep else 0 for dep in deps]
    rep = []
    for k, B in enumerate(blocks):
        E = [e for e in range(len(eqn)) if comp[e] == k]
        rep.append((k, B, E))
        if k == 0:
            if E and verbose:
                print("block 0 (free) equations (must hold for the chosen parameters):", [eqn[e] for e in E])
            continue
        # affinity check at the random point
        bad = []
        if check_affine and E:
            h = mp.mpf(10) ** -8
            base = full.F(Vr)
            for x in B:
                for y in B:
                    if y < x:
                        continue
                    V1 = dict(Vr); V1[x] += h
                    V2 = dict(Vr); V2[y] += h
                    V3 = dict(Vr); V3[x] += h; V3[y] += h
                    f1, f2, f3 = full.F(V1), full.F(V2), full.F(V3)
                    for e in E:
                        sd = (f3[e] - f1[e] - f2[e] + base[e]) / h ** 2
                        if abs(sd) > mp.mpf(10) ** -20 * (1 + abs(base[e])):
                            bad.append((eqn[e], x, y))
        F0, cols = jac_cols(full, V, B, mp.mpf(10) ** -25)
        J = mp.matrix(len(E), len(B))
        for a, e in enumerate(E):
            for bb, x in enumerate(B):
                J[a, bb] = cols[x][e]
        r = 0
        if len(E) and len(B):
            sv = mp.svd_r(J, compute_uv=False)
            sv = [sv[i] for i in range(len(sv))]
            r = sum(1 for v in sv if v > mp.mpf(10) ** -20 * max(sv))
        if verbose:
            print(f"block {k}: {len(B)} vars, {len(E)} eqs, rank {r}"
                  + (f", NONAFFINE {bad[:4]}" if bad else "")
                  + ("" if len(E) == r == len(B) else f"  [free {len(B) - r}, excess {len(E) - r}]"))
            if len(E) - r > 0 or len(B) - r > 0:
                print("     vars:", B)
                print("     eqs:", [eqn[e] for e in E])
    return rep


def run(full, V0, blocks, rep, delta, seed=0):
    """perturb block-0 values by relative delta, then solve block by block."""
    random.seed(seed)
    V = dict(V0)
    for x in blocks[0]:
        V[x] = V[x] * (1 + delta * mp.mpf(random.uniform(-1, 1)))
    eqn = full.eqnames
    for k, B, E in rep[1:]:
        if not E:
            continue
        for it in range(2):
            F0, cols = jac_cols(full, V, B, mp.mpf(10) ** -30)
            J = mp.matrix(len(E), len(B))
            for a, e in enumerate(E):
                for bb, x in enumerate(B):
                    J[a, bb] = cols[x][e]
            f = mp.matrix([F0[e] for e in E])
            # minimum-norm least squares via SVD-based pseudo-inverse
            U, Sg, Vt = mp.svd_r(J)
            sv = [Sg[i] for i in range(len(Sg))]
            tol = mp.mpf(10) ** -20 * max(sv)
            step = mp.matrix(len(B), 1)
            UTf = U.T * f
            for i in range(len(sv)):
                if sv[i] > tol:
                    for bb in range(len(B)):
                        step[bb] += Vt[i, bb] * UTf[i] / sv[i]
            for bb, x in enumerate(B):
                V[x] -= step[bb]
        F1 = full.F(V)
        res = max(abs(F1[e]) for e in E)
        print(f"block {k}: residual after solve {mp.nstr(res, 3)}")
    F1 = full.F(V)
    print("max residual of all equations:", mp.nstr(max(abs(v) for v in F1), 3))
    A, b = full.tableau(V)
    o = residuals(A, b, 11, mp.mpf(0), mp.mpf(1))
    print("max order-11 residual:", mp.nstr(max(abs(v) for t, v in o), 3))
    return V
