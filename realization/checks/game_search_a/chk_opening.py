"""lem:opening in the systems found modulo P at k = 4, 5, 6 (checker A).

From (A, C, eta) alone: F_j = columns of E_j with polynomial zero (closure as in chk_modp.py). For j = 3, 4 the rows u_j
supported on stages 2..j+1 and orthogonal to F_j are computed. lem:opening (short_proofs.tex) says: c_4 = c_5 = xi != 0,
each u_j is unique up to a factor, u_4 C = xi u_4 (on stages 2..n), u_4 C^i eta = lam xi^i (i = 1..4) and
u_3 C^i eta = lam' xi^(i+1)/(i+1) (i = 1..3). Also compares with the chain move chain(y, 2, 3) of the log.
usage: python chk_opening.py s4_B20.json ...
"""
import sys
import json
from flint import nmod_mat
from chk_modp import opA, opC, rref_rows


def nullspace_rows(rows, ncols, p):
    """basis of {u : rows u = 0}"""
    if not rows:
        return [[int(i == j) for j in range(ncols)] for i in range(ncols)]
    M = nmod_mat(len(rows), ncols, [x for r in rows for x in r], p)
    R, r = M.rref()
    piv, out = [], []
    for i in range(r):
        piv.append(next(j for j in range(ncols) if int(R[i, j]) != 0))
    for f in range(ncols):
        if f in piv:
            continue
        v = [0] * ncols
        v[f] = 1
        for i, pc in enumerate(piv):
            v[pc] = (-int(R[i, f])) % p
        out.append(v)
    return out


def check(path):
    D = json.load(open(path))
    k, p = D["k"], D["P"]
    A = [[x % p for x in r] for r in D["A"]]
    c = [x % p for x in D["nodes"]]
    eta = [x % p for x in D["eta"]]
    n, L = len(eta), k + 1
    # closure, pairs ordered (pol, col) so that rref puts rows with zero polynomial last
    V = [[e for e in eta] + [1] + [0] * k]
    Fs = {}
    for j in range(k + 1):
        W = rref_rows([v[n:] + v[:n] for v in V], L + n, p)
        Fs[j] = [w[L:] for w in W if not any(w[:L])]
        if j == k:
            break
        V = rref_rows(V + [opA(v, A, n, L, p) for v in V] + [opC(v, c, n, L, p) for v in V], n + L, p)
    dims = [len(Fs[j]) for j in range(1, 5)]
    assert dims == [0, 1, 2, 3], f"dim F_1..4 = {dims}, not j-1"
    xi = c[3]
    assert c[4] == xi and xi != 0, "c_4 != c_5"
    u = {}
    for j in (3, 4):
        sup = list(range(1, j + 1))          # stages 2..j+1 (0-based 1..j)
        rows = [[f[s] for s in sup] for f in Fs[j]]   # u . f = 0 for f in F_j
        N = nullspace_rows(rows, len(sup), p)
        assert len(N) == 1, f"rows on stages 2..{j+1} orthogonal to F_{j}: dim {len(N)}"
        uu = [0] * n
        for a, s in enumerate(sup):
            uu[s] = N[0][a]
        u[j] = uu

    def apply_row(r, i):  # r C^i eta
        return sum(r[s] * pow(c[s], i, p) * eta[s] for s in range(n)) % p
    u4, u3 = u[4], u[3]
    assert all(u4[s] * (c[s] - xi) % p == 0 for s in range(1, n)), "u_4 C != xi u_4"
    lam = apply_row(u4, 1) * pow(xi, p - 2, p) % p
    assert lam != 0
    assert all(apply_row(u4, i) == lam * pow(xi, i, p) % p for i in range(1, 5))
    lam3 = apply_row(u3, 1) * 2 * pow(xi * xi % p, p - 2, p) % p
    assert lam3 != 0
    assert all(apply_row(u3, i) == lam3 * pow(xi, i + 1, p) * pow(i + 1, p - 2, p) % p for i in range(1, 4))
    chains = [m for m in D["log"] if m[0] == "chain" and m[2] == 2 and m[3] == 3]
    # stage positions of the logged chain(y, 2, 3)
    pos, where = 1, None
    for m in D["log"][1:]:
        if m[0] == "chain" and m[2] == 2 and m[3] == 3:
            where = pos
        pos += m[2]
    print(f"{path}: dim F_1..4 = {dims}; c_4 = c_5 = xi = {xi}; u_4 C = xi u_4; u_4 C^i eta = lam xi^i (i=1..4); "
          f"u_3 C^i eta = lam' xi^(i+1)/(i+1) (i=1..3); support u_4: stages {[s+1 for s in range(n) if u4[s]]}, "
          f"u_3: {[s+1 for s in range(n) if u3[s]]}; logged chain(y,2,3): {chains}, at stages {where+1},{where+2}; "
          f"y == xi: {chains[0][1] % p == xi}")


if __name__ == "__main__":
    for f in sys.argv[1:]:
        check(f)
    print("ALL PASSED")
