"""Attempt to find a method of full order in which trees and words do not span the same spaces: order 5 with 9 stages. INCONCLUSIVE.

The 17 order conditions are solved by Gauss-Newton steps of least length from a random start (double precision). Then the singular values of the
defects of all words of length <= 4, and of all forests with <= 4 vertices, are printed. Both dimensions are 7 (2026-12-08), which is the largest
dimension that the order conditions allow for 9 stages, s-p+k-1 with k = 4. So 9 stages are too few for this test; more stages were not tried."""
import numpy as np

s = 9
rng = np.random.default_rng(1)
L = np.tril_indices(s, -1)


def trees(A):
    """Stage vectors (product over the branches) of all trees with at most 5 vertices, with density gamma."""
    e = np.ones(s)
    c, T = A @ e, {}
    v = {"1": (e, 1), "c": (c, 2), "c2": (c**2, 3), "Ac": (A @ c, 6), "c3": (c**3, 4), "cAc": (c * (A @ c), 8), "Ac2": (A @ c**2, 12), "AAc": (A @ A @ c, 24),
         "c4": (c**4, 5), "c2Ac": (c**2 * (A @ c), 10), "cAc2": (c * (A @ c**2), 15), "cAAc": (c * (A @ A @ c), 30), "Ac Ac": ((A @ c)**2, 20),
         "Ac3": (A @ c**3, 20), "AcAc": (A @ (c * (A @ c)), 40), "AAc2": (A @ A @ c**2, 60), "AAAc": (A @ A @ A @ c, 120)}
    return v


def res(x):
    A = np.zeros((s, s))
    A[L] = x[:-s]
    return np.array([x[-s:] @ v - 1 / g for v, g in trees(A).values()])


x = np.concatenate([rng.uniform(-0.3, 0.6, len(L[0])), rng.uniform(0, 0.25, s)])
for _ in range(60):
    r = res(x)
    J = np.array([(res(x + 1e-6 * u) - res(x - 1e-6 * u)) / 2e-6 for u in np.eye(len(x))]).T
    x = x - np.linalg.lstsq(J, r, rcond=None)[0]
print("largest residual of the 17 order conditions", np.abs(res(x)).max())
assert np.abs(res(x)).max() < 1e-13
A = np.zeros((s, s))
A[L] = x[:-s]
c, v = A.sum(axis=1), trees(A)
deg = {"1": 0, "c": 1, "c2": 2, "Ac": 2, "c3": 3, "cAc": 3, "Ac2": 3, "AAc": 3}
for skip, what in ((["Ac Ac"], "words"), ([], "trees")):
    D = []
    for n, (z, g) in v.items():
        if n in skip:
            continue
        k = deg.get(n, 4)
        D.append(z - (k + 1) / g * c**k)  # the stage vector minus its polynomial: b.z = 1/g = (k+1)/g * integral of t^k
    sv = np.linalg.svd(np.array(D), compute_uv=False)
    print(what, "dimension", int((sv > 1e-9).sum()), "singular values", " ".join(f"{t:.1e}" for t in sv))
