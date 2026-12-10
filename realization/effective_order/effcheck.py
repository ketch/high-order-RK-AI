"""Exact (rational) or high-precision check of effective order, by solving for beta order by order.

At order n the conditions (alpha*beta)(t) = (beta*e)(t), |t| = n, are linear in beta on trees of order n-1
(coefficient matrix L_n independent of alpha), with right-hand side depending on alpha and on beta of lower
orders; beta on order-n trees cancels.  We solve L_n x = rhs exactly; if it is inconsistent, the method does
not have effective order n (given the beta fixed so far, which is unique because L_n has full column rank
for n >= 3 -- checked here, see `conj_rank`).

Usage: python3 effcheck.py   (runs the checks on Butcher's 1969 / (388e)-type example)
"""
import sys
from fractions import Fraction
import sympy as sp
from trees import trees_of_order, all_trees, coproduct, order, rk_char, exact_char, gamma


def lin_system(n, alpha, beta, e):
    """Return (L, rhs, cols) for order n: L * beta_{n-1} = rhs."""
    rows = trees_of_order(n)
    cols = trees_of_order(n - 1) if n - 1 >= 2 else []
    ci = {t: k for k, t in enumerate(cols)}
    L = [[0] * len(cols) for _ in rows]
    rhs = []
    for r, t in enumerate(rows):
        const = 0
        for (f, tr), m in coproduct(t).items():
            # term alpha(f) beta(tr)
            if tr is None:
                const += m * prod(alpha[u] for u in f)
            elif order(tr) == n:  # beta(t) itself: cancels with the full-cut term on the other side
                pass
            elif tr in ci:
                L[r][ci[tr]] += m * prod(alpha[u] for u in f)
            else:
                const += m * prod(alpha[u] for u in f) * beta.get(tr, 0)
            # minus term beta(f) e(tr)
            if tr is None:
                pass  # beta(t): cancels
            else:
                fs = list(f)
                if len(fs) == 1 and fs[0] in ci:
                    L[r][ci[fs[0]]] -= m * e[tr]
                else:
                    const -= m * prod(beta.get(u, 0) for u in fs) * e[tr]
        rhs.append(-const)
    return L, rhs, cols


def prod(it):
    v = 1
    for x in it:
        v = v * x
    return v


def check_effective(A, b, p, verbose=True):
    T = all_trees(p)
    alpha = rk_char(A, b, T)
    e = exact_char(T)
    beta = {(): 0}
    if alpha[()] != 1:
        return 0, beta
    eff = 1
    for n in range(2, p + 1):
        L, rhs, cols = lin_system(n, alpha, beta, e)
        if cols:
            M = sp.Matrix(L)
            aug = M.row_join(sp.Matrix(rhs))
            if aug.rank() > M.rank():
                if verbose:
                    print(f"order {n}: inconsistent (rank {M.rank()} vs {aug.rank()})")
                return eff, beta
            sol, params = M.gauss_jordan_solve(sp.Matrix(rhs))
            assert params.shape[0] == 0, "beta not unique"
            for k, t in enumerate(cols):
                beta[t] = sp.nsimplify(sol[k]) if not isinstance(sol[k], sp.Float) else sol[k]
        else:
            if any(r != 0 for r in rhs):
                if verbose:
                    print(f"order {n}: fails (no beta unknowns), rhs {rhs}")
                return eff, beta
        eff = n
    return eff, beta


def conj_rank(pmax):
    """rank of L_n (the linearized conjugation), and the number of effective-order conditions T_n - rank."""
    out = []
    for n in range(2, pmax + 1):
        T = all_trees(n)
        dummy = {t: sp.Symbol('a%d' % k) for k, t in enumerate(T)}
        dummy[()] = 1
        e = exact_char(T)
        L, _, cols = lin_system(n, dummy, {(): 0}, e)
        r = sp.Matrix(L).rank() if cols else 0
        out.append((n, len(trees_of_order(n)), len(cols), r, len(trees_of_order(n)) - r))
    return out


if __name__ == "__main__":
    F = Fraction
    # Butcher 1969, p. 137 example (lambda=1/5, mu=1/2), as recorded in LITERATURE.md
    A = [[0] * 5 for _ in range(5)]
    A[1][0] = F(1, 5); A[2][1] = F(2, 5); A[3][0] = F(3, 16); A[3][2] = F(5, 16)
    A[4][0] = F(1, 4); A[4][2] = F(-5, 4); A[4][3] = F(2)
    b = [F(1, 6), F(0), F(0), F(2, 3), F(1, 6)]
    eff, beta = check_effective(A, b, 6)
    print("Butcher 1969 example: effective order", eff)
    for t, v in beta.items():
        print("  beta", t, v)
    print("rank table (n, T_n, T_{n-1} cols, rank L_n, #conditions):")
    for row in conj_rank(int(sys.argv[1]) if len(sys.argv) > 1 else 6):
        print("  ", row)
