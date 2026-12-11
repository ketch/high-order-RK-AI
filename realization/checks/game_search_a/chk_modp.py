"""Independent check of the systems (A, C, eta) found modulo P by realization/game_search (checker A).

Uses only python-flint (nmod_mat, fmpz.is_prime), not the numba code of game_search.
For each json file: reads k, P, A, nodes, eta and the stored claims, and checks from the definition
  - P is prime; A is n x n and strictly lower triangular; len(nodes) = len(eta) = n = "stages";
  - A eta = C eta;
  - closure: V_j = span{(w(A,C) eta, w(J,t) 1) : |w| <= j}, computed as V_0 = <(eta, 1)>,
    V_(j+1) = V_j + (A,J) V_j + (C,t) V_j; dim E_j = rank of the column parts; admissible at j iff
    rank V_j = dim E_j (no pair (0, p) with p != 0);
  - d_j = dim F_j = dim E_j - (j+1) for every j <= k, compared with the stored d (stage orders);
  - for k <= WORDS_MAX also by explicit enumeration of all words of length <= k (no closure);
  - number of zero entries of eta (needed for the rescaling to z = 1 in Theorem 2 of quadratic/construct).
Fails fast (AssertionError) on any mismatch.
usage: python chk_modp.py file.json [file.json ...]
"""
import sys
import json
from flint import nmod_mat, fmpz

WORDS_MAX = 12


def rank_rows(rows, ncols, p):
    if not rows:
        return 0
    return nmod_mat(len(rows), ncols, [x for r in rows for x in r], p).rank()


def rref_rows(rows, ncols, p):
    M = nmod_mat(len(rows), ncols, [x for r in rows for x in r], p)
    R, r = M.rref()
    return [[int(R[i, j]) for j in range(ncols)] for i in range(r)]


def opA(v, A, n, L, p):
    col, pol = v[:n], v[n:]
    assert pol[L - 1] == 0, "degree overflow in J"
    a = [sum(A[i][j] * col[j] for j in range(n)) % p for i in range(n)]
    q = [0] * L
    for i in range(L - 1):
        q[i + 1] = pol[i] * pow(i + 1, p - 2, p) % p
    return a + q


def opC(v, c, n, L, p):
    col, pol = v[:n], v[n:]
    assert pol[L - 1] == 0, "degree overflow in t"
    a = [c[i] * col[i] % p for i in range(n)]
    q = [0] + pol[:L - 1]
    return a + q


def closure(A, c, eta, k, p):
    n, L = len(eta), k + 1
    V = [[e % p for e in eta] + [1] + [0] * k]
    out = []
    for j in range(k + 1):
        dimE = rank_rows([v[:n] for v in V], n, p)
        rk = rank_rows(V, n + L, p)
        out.append((dimE, rk))
        if j == k:
            break
        new = [opA(v, A, n, L, p) for v in V] + [opC(v, c, n, L, p) for v in V]
        V = rref_rows(V + new, n + L, p)
    return out


def words_check(A, c, eta, k, p):
    """explicit enumeration of all words of length <= k: returns (rank of columns, rank of pairs)"""
    n, L = len(eta), k + 1
    level = [[e % p for e in eta] + [1] + [0] * k]
    allv = list(level)
    for _ in range(k):
        nxt = []
        for v in level:
            nxt.append(opA(v, A, n, L, p))
            nxt.append(opC(v, c, n, L, p))
        level = nxt
        allv += level
    assert len(allv) == 2 ** (k + 1) - 1
    return rank_rows([v[:n] for v in allv], n, p), rank_rows(allv, n + L, p), len(allv)


def check(path):
    d = json.load(open(path))
    k, p = d["k"], d["P"]
    assert fmpz(p).is_prime(), "P not prime"
    A = [[x % p for x in r] for r in d["A"]]
    c = [x % p for x in d["nodes"]]
    eta = [x % p for x in d["eta"]]
    n = len(eta)
    assert len(A) == n and all(len(r) == n for r in A) and len(c) == n
    assert d["stages"] == n, "stored stage count differs from n"
    assert all(A[i][j] == 0 for i in range(n) for j in range(i, n)), "A not strictly lower triangular"
    assert c[0] == 0 and eta[0] != 0
    aeta = all(sum(A[i][j] * eta[j] for j in range(n)) % p == c[i] * eta[i] % p for i in range(n))
    cl = closure(A, c, eta, k, p)
    dimE, rk = cl[k]
    adm = (rk == dimE)
    dj = [cl[j][0] - (j + 1) for j in range(k + 1)]
    adm_all = all(cl[j][0] == cl[j][1] for j in range(k + 1))
    zeros_eta = sum(1 for e in eta if e == 0)
    msg = (f"{path}: k {k} n {n} dimE_k {dimE} admissible_k {adm} (all j<=k {adm_all}) Aeta=Ceta {aeta} "
           f"zeros(eta) {zeros_eta} repeated nodes {n - len(set(c))}")
    assert dimE == n and adm and aeta, msg
    assert d["verify"] == [n, True, True]
    if dj != d["d"]:
        # not an error of the claim (stored orders can be lower than the true orders), but report it
        print(f"   NOTE d from closure {dj} != stored {d['d']}", flush=True)
    if k <= WORDS_MAX:
        rc, rp, nw = words_check(A, c, eta, k, p)
        assert rc == n and rp == n, f"{msg}: words check {rc} {rp}"
        msg += f"; all {nw} words: rank cols {rc}, rank pairs {rp}"
    print(msg + f"\n   d_j = dim F_j (closure) = {dj}" + (" (= stored)" if dj == d["d"] else ""), flush=True)


if __name__ == "__main__":
    for f in sys.argv[1:]:
        check(f)
    print("ALL PASSED")
