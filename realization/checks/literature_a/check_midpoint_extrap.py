"""Item 3: extrapolated explicit midpoint rule (Gragg, no smoothing step), step numbers 2, 4, ..., p,
written as one explicit RK tableau. Checks (exact rational arithmetic): number of stages, classical
order (all trees through order p, and how many trees of order p+1 hold), levels/depth, and a
schedule in p time units on floor(p/4)+1 processors (McNaughton-type wrap-around of the chains)."""
import sys
from fractions import Fraction as F
from rktrees import trees, order_report, levels, make_checker


def midpoint_extrap2(p):
    """Return (A, b, chains); chains[k] lists the stage indices of Gragg sequence k+1."""
    r = p // 2
    rows = [dict()]
    T = []
    chains = []
    for k in range(1, r + 1):
        n = 2 * k
        h = F(1, n)
        coef = [dict(), {0: h}]
        idx = [0]
        rows.append(coef[1])
        idx.append(len(rows) - 1)
        for j in range(2, n + 1):
            cj = dict(coef[j - 2])
            cj[idx[j - 1]] = cj.get(idx[j - 1], 0) + 2 * h
            coef.append(cj)
            if j <= n - 1:
                rows.append(cj)
                idx.append(len(rows) - 1)
        T.append(coef[n])
        chains.append(idx[1:])
    s = len(rows)
    A = [[F(0)] * s for _ in range(s)]
    for i, row in enumerate(rows):
        for j, v in row.items():
            assert j < i
            A[i][j] = F(v)
    # extrapolation weights: sum w_k = 1, sum w_k (1/n_k)^(2m) = 0, m = 1..r-1
    import sympy as sp
    M = sp.Matrix([[sp.Rational(1, (2 * k) ** (2 * m)) for k in range(1, r + 1)] for m in range(r)])
    rhs = sp.Matrix([1] + [0] * (r - 1))
    w = M.LUsolve(rhs)
    b = [F(0)] * s
    for k in range(r):
        wk = F(int(sp.fraction(w[k])[0]), int(sp.fraction(w[k])[1]))
        for j, v in T[k].items():
            b[j] += wk * v
    return A, b, chains


def schedule(chains, P, Tslots):
    """Wrap-around schedule of independent chains (unit tasks) into P processors x Tslots slots,
    each chain's earlier part placed at the start of the next processor, later part at the end of the
    current one (valid when every chain has length <= Tslots). Returns slot table or None."""
    total = sum(len(c) for c in chains)
    if total > P * Tslots or max(len(c) for c in chains) > Tslots:
        return None
    table = [[None] * Tslots for _ in range(P)]
    proc, t = 0, 0  # fill processor proc from slot t upward
    for c in chains:
        L = len(c)
        room = Tslots - t
        if L <= room:
            for m, task in enumerate(c):
                table[proc][t + m] = task
            t += L
            if t == Tslots:
                proc, t = proc + 1, 0
        else:
            first = L - room  # early tasks go to the start of processor proc+1
            for m in range(first):
                table[proc + 1][m] = c[m]
            for m in range(room):
                table[proc][t + m] = c[first + m]
            proc, t = proc + 1, first
    return table


def verify_schedule(A, table, Tslots):
    """Stage 0 is computed in time unit 1; table slot q is time unit q+2. Check each stage is computed
    exactly once and only after all stages it depends on."""
    s = len(A)
    when = {0: 1}
    for row in table:
        for q, task in enumerate(row):
            if task is not None:
                assert task not in when
                when[task] = q + 2
    assert sorted(when) == list(range(s)), "not every stage scheduled exactly once"
    for i in range(s):
        for j in range(i):
            if A[i][j] != 0:
                assert when[j] < when[i], (i, j)
    # at most P stages per time unit is implied by the table; time unit 1 has only stage 0
    return max(when.values())


if __name__ == "__main__":
    for p in (4, 6, 8):
        A, b, chains = midpoint_extrap2(p)
        rep, order = order_report(A, b, p + 1)
        lev = levels(A)
        print(f"p={p}: stages s={len(b)} ((p^2+4)/4={(p*p+4)//4}); (order n, #trees, #satisfied) = {rep}; "
              f"classical order {order}; depth {max(lev)+1}")
        print("   b =", [str(x) for x in b])
    print()
    for p in range(2, 41, 2):
        A, b, chains = midpoint_extrap2(p)
        s = len(b)
        P = p // 4 + 1
        lev = levels(A)
        cnt = -(-(s - 1) // (p - 1))
        table = schedule(chains, P, p - 1)
        ok = table is not None
        tmax = verify_schedule(A, table, p - 1) if ok else None
        table2 = schedule(chains, P - 1, p - 1) if P > 1 else None
        ceil_kbw = -(-(p + 2) // 4)
        print(f"p={p:2d} s={s:3d} depth={max(lev)+1:2d} floor(p/4)+1={P} ceil((p+2)/4)={ceil_kbw} "
              f"ceil((s-1)/(p-1))={cnt} schedule on {P} procs: {ok} (last time unit {tmax}); on {P-1} procs: {table2 is not None}")
