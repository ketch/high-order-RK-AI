"""C3/C4 probe: is the method at rational parameter values defined over the node field K? (certifier, 2026-12-04)

Idea: if the design admits a construction by successive linear solves over K (as Stepanov's order-10
family does over Q(alpha, beta)), then fixing 7 chart parameters at rational values gives a tableau with all
entries in K = Q(s, t) (knf.py). We compute that tableau to many digits and look for integer relations
  q0 x + q1 + q2 s + q3 s^2 + q4 s^3 + q5 t + q6 s t + q7 s^2 t + q8 s^3 t = 0
with PSLQ. Steps:
 1. chart: {c_2, b_12, b_14} + 3 of (c_3, c_5, c_6, c_7, c_8, a_65, a_87) + 1 interior entry, chosen to
    maximize the smallest singular value of the projected tangent space (or given by --chart);
 2. parameters: the refined values rounded to rationals with denominator <= --den;
 3. Gauss-Newton on [order conditions; design equations; parameter equations] (square in rank) at --dps0
    digits, then chord iterations (fixed (J^T J)^{-1} J^T from --dps0 digits) up to --dps digits;
 4. PSLQ on every entry (stops at the first failure unless --all).
Usage: python exact_probe.py POINT OUT [--den 1000] [--dps0 120] [--dps 1500] [--chart c2,b12,...]
"""
import argparse
import itertools
import sys
import time
from fractions import Fraction

import numpy as np
import mpmath as mp

sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else ".")
from refine_struct import Design, IDX, IL, M, S, load, to_mpf  # noqa: E402
from rkfast import Evaluator  # noqa: E402
from flint import arb, arb_mat, ctx  # noqa: E402

OPEN = {"c3": ("c", 2), "c5": ("c", 4), "c6": ("c", 5), "c7": ("c", 6), "c8": ("c", 7),
        "a65": ("a", (5, 4)), "a87": ("a", (7, 6))}


def coord_row(spec):
    """gradient row (length 190) of a parameter: ('c', i) row sum i (0-based), ('b', i), ('a', (i, j))."""
    kind, v = spec
    row = [mp.mpf(0)] * (M + S)
    if kind == "c":
        for j in range(v):
            row[IDX[(v, j)]] = mp.mpf(1)
    elif kind == "b":
        row[M + v] = mp.mpf(1)
    else:
        row[IDX[v]] = mp.mpf(1)
    return row


def coord_value(spec, x):
    kind, v = spec
    if kind == "c":
        return sum(x[IDX[(v, j)]] for j in range(v))
    if kind == "b":
        return x[M + v]
    return x[IDX[v]]


def parse_spec(name):
    if name == "c2":
        return ("c", 1)
    if name in ("b12", "b14"):
        return ("b", int(name[1:]) - 1)
    if name in OPEN:
        return OPEN[name]
    i, j = name[1:].split("_")
    return ("a", (int(i) - 1, int(j) - 1))


def name_of(spec):
    kind, v = spec
    if kind == "a":
        return f"a{v[0] + 1}_{v[1] + 1}"
    return f"{kind}{v + 1}"


def full_system(x, D, E, P, pvals):
    r1, J1 = E.residual_jacobian(x)
    r2, J2 = D.evaluate(x)
    r3 = np.array([coord_value(p, x) - v for p, v in zip(P, pvals)], dtype=object)
    J3 = np.array([coord_row(p) for p in P], dtype=object)
    return np.concatenate([r1, r2, r3]), np.vstack([J1, J2, J3])


def residual_only(x, D, E, P, pvals):
    r1 = E.residual(x)
    r2, _ = D.evaluate(x) if False else (np.array(D_values(D, x), dtype=object), None)
    r3 = np.array([coord_value(p, x) - v for p, v in zip(P, pvals)], dtype=object)
    return np.concatenate([r1, r2, r3])


def D_values(D, x):
    """design-equation values only (no gradients), mirroring Design.evaluate."""
    from refine_struct import unpack
    A, b = unpack(x)
    c = [sum(r) for r in A]
    out = []
    for kind, a in D.eqs:
        if kind == "node":
            out.append(c[a[0]] - a[1])
        elif kind == "bfix":
            out.append(b[a[0]] - a[1])
        elif kind == "bsum":
            out.append(b[a[0][0]] + b[a[0][1]] - a[1])
        elif kind == "zero":
            out.append(A[a[0]][a[1]])
        elif kind == "q":
            out.append(D.qval(A, c, a[0], a[1]))
        else:
            out.append(D.dval(A, b, a[0], a[1]))
    return out


def tangent(x, D, E):
    _, JO = E.residual_jacobian(x)
    _, JS = D.evaluate(x)
    Ja = arb_mat(np.vstack([JO, JS]).tolist())
    Hm = (Ja.transpose() * Ja).mid()
    H = mp.matrix([[to_mpf(Hm[i, j]) for j in range(Hm.ncols())] for i in range(Hm.nrows())])
    ev, Q = mp.eigsy(H)
    order = sorted(range(len(ev)), key=lambda i: abs(ev[i]))
    return [[Q[j, k] for k in order[:7]] for j in range(M + S)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("point")
    ap.add_argument("out")
    ap.add_argument("--den", type=int, default=1000)
    ap.add_argument("--dps0", type=int, default=120)
    ap.add_argument("--dps", type=int, default=1500)
    ap.add_argument("--chart", default="")
    ap.add_argument("--all", action="store_true")
    args = ap.parse_args()
    mp.mp.dps = 50
    ctx.dps = 50
    x = np.array(load(args.point), dtype=object)
    D = Design(x, "full", mp.mpf("1e-35"))
    E = Evaluator(S, 11, dtype=object, one=mp.mpf(1))
    t0 = time.time()
    if args.chart:
        P = [parse_spec(n) for n in args.chart.split(",")]
    else:
        T = tangent(x, D, E)
        proj = lambda spec: [sum(coord_row(spec)[j] * T[j][k] for j in range(M + S)) for k in range(7)]
        base = [("c", 1), ("b", 11), ("b", 13)]
        rows_base = [proj(p) for p in base]
        rows_open = {n: proj(s) for n, s in OPEN.items()}
        interior = [("a", (i, j)) for (i, j) in IL if i >= 8 and not any(k == "zero" and a == (i, j) for k, a in D.eqs)]
        rows_int = {s: [T[IDX[s[1]]][k] for k in range(7)] for s in interior}
        best = []
        for tri in itertools.combinations(OPEN, 3):
            for s in interior:
                Mx = mp.matrix(rows_base + [rows_open[n] for n in tri] + [rows_int[s]])
                sv = mp.svd_r(Mx, compute_uv=False)
                best.append((min(sv), [OPEN[n] for n in tri] + [s]))
        best.sort(key=lambda r: -r[0])
        print("best charts:", [(mp.nstr(v, 3), [name_of(p) for p in base + ps]) for v, ps in best[:5]], flush=True)
        P = base + best[0][1]
    print("chart:", [name_of(p) for p in P], f"({time.time() - t0:.0f} s)", flush=True)
    pvals_q = [Fraction(float(coord_value(p, x))).limit_denominator(args.den) for p in P]
    print("parameters:", [str(q) for q in pvals_q], "; moved from the point by",
          max(abs(float(coord_value(p, x)) - float(q)) for p, q in zip(P, pvals_q)), flush=True)
    # 3a. Gauss-Newton at dps0
    mp.mp.dps = args.dps0
    ctx.dps = args.dps0
    x = np.array([mp.mpf(v) for v in load(args.point)], dtype=object)
    D = Design(x, "full", mp.mpf("1e-35"))
    E = Evaluator(S, 11, dtype=object, one=mp.mpf(1))
    pvals = [mp.mpf(q.numerator) / q.denominator for q in pvals_q]
    for it in range(12):
        r, J = full_system(x, D, E, P, pvals)
        rn = max(abs(v) for v in r)
        print(f"GN {it}: max|res| {mp.nstr(rn, 3)} ({time.time() - t0:.0f} s)", flush=True)
        Ja = arb_mat(J.tolist())
        H = (Ja.transpose() * Ja).mid()
        g = (Ja.transpose() * arb_mat([[v] for v in r])).mid()
        if rn < mp.mpf(10) ** (-(args.dps0 - 15)):
            break
        dx = H.solve(g, algorithm="approx")
        x = np.array([x[j] - to_mpf(dx[j, 0]) for j in range(len(x))], dtype=object)
    # 3b. chord iterations at full precision with K0 = (J^T J)^{-1} J^T fixed (dps0 digits)
    Hinv = H.inv()
    K0 = (Hinv * Ja.transpose()).mid()
    K0m = [[to_mpf(K0[i, j]) for j in range(K0.ncols())] for i in range(K0.nrows())]
    mp.mp.dps = args.dps
    pvals = [mp.mpf(q.numerator) / q.denominator for q in pvals_q]
    D = Design(x, "full", mp.mpf("1e-35"))        # design constants (Lobatto) recomputed at full precision
    E = Evaluator(S, 11, dtype=object, one=mp.mpf(1))
    x = np.array([mp.mpf(v) for v in x], dtype=object)
    for it in range(200):
        r = residual_only(x, D, E, P, pvals)
        rn = max(abs(v) for v in r)
        print(f"chord {it}: max|res| {mp.nstr(rn, 3)} ({time.time() - t0:.0f} s)", flush=True)
        if rn < mp.mpf(10) ** (-(args.dps - 20)):
            break
        nz = [k for k in range(len(r)) if r[k] != 0]
        dx = [mp.fsum(K0m[i][k] * r[k] for k in nz) for i in range(len(x))]
        x = np.array([x[j] - dx[j] for j in range(len(x))], dtype=object)
    with open(args.out, "w") as f:
        f.write(f"# lob19 tableau at rational chart parameters {[(name_of(p), str(q)) for p, q in zip(P, pvals_q)]}"
                f", {args.dps} digits, max|res| {mp.nstr(rn, 3)}; rkjit layout\n")
        for v in x:
            f.write(mp.nstr(v, args.dps - 10) + "\n")
    # 4. PSLQ over the basis of K
    s = mp.sqrt((15 + 2 * mp.sqrt(15)) / 33)
    t = mp.sqrt((15 - 2 * mp.sqrt(15)) / 33)
    basis = [mp.mpf(1), s, s ** 2, s ** 3, t, s * t, s ** 2 * t, s ** 3 * t]
    found = 0
    order = list(range(M, M + S)) + list(range(M))
    for k in order:
        v = x[k]
        if v == 0:
            continue
        rel = mp.pslq([v] + basis, maxcoeff=mp.mpf(10) ** (args.dps // 10), maxsteps=10 ** 6)
        lab = f"b{k - M + 1}" if k >= M else f"a{IL[k][0] + 1},{IL[k][1] + 1}"
        if rel is None or rel[0] == 0:
            print(f"PSLQ: no relation for {lab} (coefficients up to 10^{args.dps // 10})", flush=True)
            if not args.all:
                break
        else:
            found += 1
            h = max(len(str(abs(q))) for q in rel)
            print(f"PSLQ: {lab} in K, largest coefficient {h} digits", flush=True)
    print(f"entries recognized in K: {found} ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
