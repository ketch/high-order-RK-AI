"""Checker B of game_search2: verify a stored one-end system (A, C, eta) modulo P from the definitions.

Written from the definition in growth_measure/NOTES.md, Section 1, without the author's code.
Reads only k, A, nodes, eta (and, for comparison only, the stored 'orders' and 'stages').

usage: python verify_c.py file.json [file.json ...]

For each system:
  * A strictly lower triangular, A eta = C eta (C = diag(nodes)).
  * V_j = span{(w(A,C) eta, w(J,t) 1) : |w| <= j} in F^n x P_j, built level by level
    (V_j = V_(j-1) + (A x J) V_(j-1) + (C x t) V_(j-1)).  Polynomials in the monomial basis, J t^i = t^(i+1)/(i+1).
  * admissible at j  <=>  rank V_j = rank of its vector part (no pair (0, q), q != 0).
  * dim E_j = rank of the vector part; d_j = dim E_j - (j+1).
  * F_j = {x : (x, 0) in V_j}; stage m is a pivot of F_j if rank F_j[:, :m] > rank F_j[:, :m-1];
    order h_m = largest j <= k at which m is not a pivot (then check d_j = #{m : h_m < j}).
"""
import json, sys
import flint

P = 2147483579


def inv(a):
    return pow(a % P, P - 2, P)


def mat(rows, ncols):
    if not rows:
        return flint.nmod_mat(0, ncols, P)
    return flint.nmod_mat(rows, P)


def rows_of(m):
    return [[int(m[i, j]) for j in range(m.ncols())] for i in range(m.nrows())]


def echelon(rows, ncols):
    """reduced row echelon basis of the span of rows (list of lists)"""
    m = mat(rows, ncols)
    r, rk = m.rref()
    return rows_of(r)[:rk]


def pivots(rows):
    out = []
    for r in rows:
        for j, v in enumerate(r):
            if v:
                out.append(j)
                break
    return out


def check(fn):
    d = json.load(open(fn))
    assert int(d.get('P', P)) == P
    k = int(d['k'])
    A = [[int(v) % P for v in row] for row in d['A']]
    c = [int(v) % P for v in d['nodes']]
    eta = [int(v) % P for v in d['eta']]
    n = len(c)
    assert len(A) == n and all(len(r) == n for r in A) and len(eta) == n
    strict = all(A[i][j] == 0 for i in range(n) for j in range(i, n))
    Aeta = [sum(A[i][j] * eta[j] for j in range(n)) % P for i in range(n)]
    ok_aeta = all(Aeta[i] == (c[i] * eta[i]) % P for i in range(n))
    zero_eta = [i for i in range(n) if eta[i] == 0]
    D = k                                   # polynomial degree bound
    ncol = n + D + 1
    invs = [inv(i + 1) for i in range(D + 1)]

    def opA(r):
        x, q = r[:n], r[n:]
        y = [sum(A[i][j] * x[j] for j in range(i)) % P for i in range(n)]
        qq = [0] * (D + 1)
        for i in range(D):
            if q[i]:
                qq[i + 1] = q[i] * invs[i] % P
        assert q[D] == 0
        return y + qq

    def opC(r):
        x, q = r[:n], r[n:]
        y = [c[i] * x[i] % P for i in range(n)]
        qq = [0] * (D + 1)
        for i in range(D):
            qq[i + 1] = q[i]
        assert q[D] == 0
        return y + qq

    V = echelon([eta + [1] + [0] * D], ncol)
    dims, adm = [], []
    Fpiv = []
    for j in range(0, k + 1):
        if j > 0:
            V = echelon(V + [opA(r) for r in V] + [opC(r) for r in V], ncol)
        rv = mat([r[:n] for r in V], n).rank()
        dims.append(rv)
        adm.append(rv == len(V))
        # F_j: put the polynomial columns first, eliminate, keep rows with zero polynomial part
        W = echelon([r[n:] + r[:n] for r in V], ncol)
        F = [r[D + 1:] for r in W if not any(r[:D + 1])]
        Fe = echelon(F, n) if F else []
        Fpiv.append(set(pivots(Fe)))
    dvals = [dims[j] - (j + 1) for j in range(k + 1)]
    h = []
    for m in range(n):
        js = [j for j in range(k + 1) if m not in Fpiv[j]]
        h.append(max(js))
        # orders form an interval: m is a pivot exactly for j > h_m
        assert all((m in Fpiv[j]) == (j > h[-1]) for j in range(k + 1)), (fn, m)
    dcount = [sum(1 for x in h if x < j) for j in range(k + 1)]
    per_order = [sum(1 for x in h if x == j) for j in range(k + 1)]
    stored_orders = d.get('orders')
    same_orders = (stored_orders is not None and [min(int(x), k) for x in stored_orders] == h)
    res = dict(file=fn.split('/')[-1], k=k, n=n, strict=strict, Aeta=ok_aeta, admissible_all_j=all(adm),
               dimEk=dims[k], dimEk_eq_n=(dims[k] == n), d=dvals, d_from_orders=(dcount == dvals),
               per_order_1_to_km1=per_order[1:k], stored_orders_agree=same_orders,
               stored_stages=d.get('stages'), zero_eta=zero_eta, distinct_nodes=len(set(c)))
    return res


if __name__ == '__main__':
    for fn in sys.argv[1:]:
        r = check(fn)
        ok = r['strict'] and r['Aeta'] and r['admissible_all_j'] and r['dimEk_eq_n'] and r['d_from_orders']
        print(('PASS ' if ok else 'FAIL ') + json.dumps(r), flush=True)
