"""Try to reach a 12-stage order-9 method from a known 13-stage one by driving one stage to disuse.

Stage j (1-based) is unused when b_j = 0 and a_ij = 0 for all i > j. Then deleting it leaves a
12-stage explicit method with the same order. We minimize
    || order residuals (486) ||^2 + w^2 * ( b_j^2 + sum_{i>j} a_ij^2 )
by Levenberg-Marquardt, raising w step by step, then polish the 12-stage tableau.

Usage: python3 remove_stage.py {khashin|moenius:K} [j ...]
"""
import os
import sys

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rkorder import make_residual, pack, unpack  # noqa: E402

DATA = os.path.join(HERE, "..", "data")
S, P = 13, 9


def load_khashin():
    A = np.zeros((S, S))
    b = np.zeros(S)
    for line in open(os.path.join(DATA, "khashin13_order9_refined_S1.txt")):
        f = line.split()
        if not f or f[0] == "#":
            continue
        if f[0] == "a":
            A[int(f[1]) - 1, int(f[2]) - 1] = float(f[3])
        elif f[0] == "b":
            b[int(f[1]) - 1] = float(f[2])
    return A, b


def load_moenius(k):
    import json
    d = json.load(open(os.path.join(DATA, "moenius13_order9_16_embeddings.json")))
    e = [e for e in d["embeddings"] if e["index"] == k]
    assert len(e) == 1
    co = e[0]["coefficients"]
    A = np.zeros((S, S))
    b = np.zeros(S)
    for name, v in co.items():
        if name[0] == "a":
            i, j = map(int, name[1:].split(","))
            A[i - 1, j - 1] = float(v)
        elif name[0] == "b":
            b[int(name[1:]) - 1] = float(v)
    return A, b


def stage_mask(j):
    """Indices in x of b_j and a_ij (i > j), j 1-based."""
    s = S
    m = s * (s - 1) // 2
    il = np.tril_indices(s, -1)
    idx = [k for k in range(m) if il[1][k] == j - 1]
    idx.append(m + j - 1)
    return np.array(idx)


def delete_stage(x, j):
    A, b = unpack(x, S)
    A, b = np.asarray(A), np.asarray(b)
    keep = [i for i in range(S) if i != j - 1]
    return pack(A[np.ix_(keep, keep)], b[keep])


def main():
    src = sys.argv[1]
    if src == "khashin":
        A, b = load_khashin()
    else:
        A, b = load_moenius(int(src.split(":")[1]))
    x0 = pack(A, b)
    f13, J13, _ = make_residual(S, P)
    f12, J12, _ = make_residual(S - 1, P)
    r0 = np.asarray(f13(x0))
    print(f"source {src}: max order-9 residual {np.max(np.abs(r0)):.2e}", flush=True)
    assert np.max(np.abs(r0)) < 1e-10
    js = [int(a) for a in sys.argv[2:]] or list(range(1, S + 1))
    for j in js:
        idx = stage_mask(j)
        x = x0.copy()
        for w in [1e-3, 1e-2, 1e-1, 1, 10, 100, 1e3, 1e4]:
            fun = lambda x: np.concatenate([np.asarray(f13(x)), w * x[idx]])

            def jac(x):
                Jm = np.zeros((len(r0) + len(idx), len(x)))
                Jm[:len(r0)] = np.asarray(J13(x))
                Jm[len(r0) + np.arange(len(idx)), idx] = w
                return Jm
            res = least_squares(fun, x, jac=jac, method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15,
                                max_nfev=3000)
            x = res.x
            orc = np.max(np.abs(np.asarray(f13(x))))
            col = np.max(np.abs(x[idx]))
            print(f"  j={j:2d} w={w:8.0e}  max order residual {orc:.2e}  max |stage-j entries| {col:.2e}"
                  f"  max|coef| {np.max(np.abs(x)):.1e}", flush=True)
        x12 = delete_stage(x, j)
        res = least_squares(lambda y: np.asarray(f12(y)), x12, jac=lambda y: np.asarray(J12(y)),
                            method="lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=5000)
        r12 = np.max(np.abs(np.asarray(f12(res.x))))
        print(f"  j={j:2d} RESULT 12-stage polish: max residual {r12:.3e}", flush=True)
        if r12 < 1e-10:
            np.save(os.path.join(HERE, f"CANDIDATE_s12_p9_from_{src.replace(':', '')}_j{j}.npy"), res.x)
            print("  *** candidate saved ***", flush=True)


if __name__ == "__main__":
    main()
