"""Number of effective-order conditions per order: T_n - rank(L_n), with L_n the linear map
beta|order n-1 -> conditions at order n (independent of alpha; see effcheck.py).

Rank computed exactly over Q via fraction-free elimination mod two large primes (rank over Q >= rank mod q,
and the rank mod q equals the rank over Q unless q divides some minor; agreement of two primes and the
value T_{n-1} = number of columns (full column rank) settle it: full column rank mod q implies full
column rank over Q).  python3 count_conditions.py pmax [cat]
"""
import sys
from trees import trees_of_order, coproduct, order


def is_cat(t):
    return sum(1 for c in t if c != ()) <= 1 and all(is_cat(c) for c in t)


def Lmatrix(n, cat):
    rows = [t for t in trees_of_order(n) if not cat or is_cat(t)]
    cols = [t for t in trees_of_order(n - 1) if (not cat or is_cat(t))] if n - 1 >= 2 else []
    ci = {t: k for k, t in enumerate(cols)}
    L = [[0] * len(cols) for _ in rows]
    for r, t in enumerate(rows):
        for (f, tr), m in coproduct(t).items():
            if tr is not None and tr in ci and len(f) == 1 and f[0] == ():
                L[r][ci[tr]] += m          # alpha(leaf) * beta(trunk), alpha(leaf) = 1
            if tr == () and len(f) == 1 and f[0] in ci:
                L[r][ci[f[0]]] -= m        # beta(pruned subtree) * e(leaf), e(leaf) = 1
    return L, len(rows), len(cols)


def rank_mod(M, q):
    M = [[x % q for x in row] for row in M]
    r = 0
    ncols = len(M[0]) if M else 0
    for c in range(ncols):
        piv = next((i for i in range(r, len(M)) if M[i][c]), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], q - 2, q)
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c] * inv % q
                M[i] = [(a - f * b) % q for a, b in zip(M[i], M[r])]
        r += 1
    return r


if __name__ == "__main__":
    pmax = int(sys.argv[1]); cat = len(sys.argv) > 2 and sys.argv[2] == "cat"
    tot = 0
    print("n  rows  cols  rank(mod q1,q2)  conditions  cumulative")
    for n in range(1, pmax + 1):
        if n == 1:
            rows, cols, rk = 1, 0, 0
        else:
            L, rows, cols = Lmatrix(n, cat)
            rk1 = rank_mod(L, 2**61 - 1) if cols else 0
            rk2 = rank_mod(L, 1000000007) if cols else 0
            assert rk1 == rk2
            rk = rk1
        tot += rows - rk
        print(n, rows, cols, rk, rows - rk, tot)
