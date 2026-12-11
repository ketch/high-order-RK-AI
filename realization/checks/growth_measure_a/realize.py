"""Independent realization of a play as an actual system (A, C = diag(c), eta) modulo P, from the definitions only
(no code from growth_measure). Checker A, 2026-12-11.

For each stage in order, with node y, order h and functional nu on P_h (moments nu[i] = nu(t^i)):
  alpha = a row of order h-1 on the earlier stages with functional f -> nu(J f),
  sigma = a row of order h-1 on the earlier stages with functional f -> nu((t-y) f), zero at the earlier stages with node y,
both found by solving r x = mu(q) over a basis of the stacked pairs (x, q) = (w(A,C) eta, w(J,t) 1), |w| <= h-1
(random choice among the solutions). Then r_i = sigma_i/(c_i - y) (c_i != y), 0 (c_i = y), r_m = 1,
row m of A = alpha - sum_{i<m} r_i A_i, eta_m = nu(1) - sum_{i<m} r_i eta_i (Lemma A (iii)).
At the end: closure of (eta, 1) under (A, J) and (C, t) up to length k: dim E_j, admissibility at each j
(no pair (0, q) with q != 0), d_j = dim E_j - j - 1, compared with the play's d_j = #{stages of order < j}.
Also: if a stage's alpha or sigma does not exist, the play is wrong (Lemma A (ii)).

usage: python3 realize.py play.json [seed]
"""
import sys
import json
import random

d = json.load(open(sys.argv[1]))
P = d["P"]
rnd = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 12345)
k = d["k"]
inv = lambda a: pow(a % P, P - 2, P)
INV = [0] + [inv(i) for i in range(1, k + 3)]


class Echelon:
    def __init__(self, n):
        self.n = n
        self.rows = {}  # pivot -> normalized vector

    def reduce(self, v):
        v = [a % P for a in v]
        for p in sorted(self.rows):
            if v[p]:
                f = v[p]
                r = self.rows[p]
                v = [(a - f * b) % P for a, b in zip(v, r)]
        return v

    def insert(self, v):
        v = self.reduce(v)
        for i, a in enumerate(v):
            if a:
                ia = inv(a)
                v = [(b * ia) % P for b in v]
                # keep fully reduced
                for p in list(self.rows):
                    if self.rows[p][i]:
                        f = self.rows[p][i]
                        self.rows[p] = [(b - f * c) % P for b, c in zip(self.rows[p], v)]
                self.rows[i] = v
                return True
        return False

    def basis(self):
        return [self.rows[p] for p in sorted(self.rows)]


def rank(vecs, n):
    E = Echelon(n)
    return sum(1 for v in vecs if E.insert(v))


def closure(A, c, eta, jmax):
    """bases (lists of stacked vectors, length n + k + 1) of the pairs for |w| <= j, j = 0..jmax"""
    n = len(c)
    N = n + k + 1
    E = Echelon(N)
    E.insert(list(eta) + [1] + [0] * k)
    out = [E.basis()]
    for j in range(1, jmax + 1):
        cur = out[-1]
        for v in cur:
            x, q = v[:n], v[n:]
            Ax = [sum(A[i][l] * x[l] for l in range(i)) % P for i in range(n)]
            Jq = [0] + [(q[i] * INV[i + 1]) % P for i in range(k)]
            assert q[k] == 0
            E.insert(Ax + Jq)
            Cx = [(c[i] * x[i]) % P for i in range(n)]
            tq = [0] + q[:k]
            E.insert(Cx + tq)
        out.append(E.basis())
    return out


def solve(rows_, rhs, nvar):
    """random solution of rows_ . r = rhs modulo P, or None"""
    M = [list(r) + [b] for r, b in zip(rows_, rhs)]
    piv = []
    rr = 0
    for col in range(nvar):
        sel = next((i for i in range(rr, len(M)) if M[i][col] % P), None)
        if sel is None:
            continue
        M[rr], M[sel] = M[sel], M[rr]
        ia = inv(M[rr][col])
        M[rr] = [(a * ia) % P for a in M[rr]]
        for i in range(len(M)):
            if i != rr and M[i][col] % P:
                f = M[i][col]
                M[i] = [(a - f * b) % P for a, b in zip(M[i], M[rr])]
        piv.append(col)
        rr += 1
    for i in range(rr, len(M)):
        if M[i][nvar] % P:
            return None
    free = [cc for cc in range(nvar) if cc not in piv]
    r = [0] * nvar
    for f in free:
        r[f] = rnd.randrange(P)
    for i, col in enumerate(piv):
        r[col] = (M[i][nvar] - sum(M[i][f] * r[f] for f in free)) % P
    return r


def row_of_order(basisj, n, mu, zero_at):
    """row r on the n present stages with r x = mu(q) for all basis pairs (x, q), and r_i = 0 for i in zero_at"""
    eqs, rhs = [], []
    for v in basisj:
        x, q = v[:n], v[n:]
        eqs.append(x)
        rhs.append(sum(m * a for m, a in zip(mu, q)) % P)
    for i in zero_at:
        e = [0] * n
        e[i] = 1
        eqs.append(e)
        rhs.append(0)
    if n == 0:
        return [] if all(b == 0 for b in rhs) else None
    return solve(eqs, rhs, n)


A, c, eta = [], [], []
fails = []
for m, mv in enumerate(d["moves"]):
    y, h = mv["x"] % P, mv["h"]
    nu = mv["nus"][str(h)][: h + 1]
    nu = [a % P for a in nu] + [0] * (k + 1 - len(nu))
    n = m
    if h >= 1:
        bas = closure(A, c, eta, h - 1)[h - 1] if n else None
        muJ = [(nu[i + 1] * INV[i + 1]) % P for i in range(h)] + [0] * (k + 1 - h)
        muT = [(nu[i + 1] - y * nu[i]) % P for i in range(h)] + [0] * (k + 1 - h)
        if n == 0:
            alpha = [] if not any(muJ) else None
            sigma = [] if not any(muT) else None
        else:
            alpha = row_of_order(bas, n, muJ, [])
            sigma = row_of_order(bas, n, muT, [i for i in range(n) if c[i] == y])
        if alpha is None or sigma is None:
            fails.append((m, y, h, alpha is None, sigma is None))
            print("FAIL at stage", m + 1, "order", h, "alpha missing" if alpha is None else "", "sigma missing" if sigma is None else "")
            break
    else:
        alpha, sigma = [0] * n, [0] * n
    r = [((sigma[i] * inv(c[i] - y)) % P if c[i] != y else 0) for i in range(n)]
    Arow = [(alpha[j] - sum(r[i] * A[i][j] for i in range(n))) % P for j in range(n)] + [0]
    for row in A:
        row.append(0)
    A.append(Arow + [])
    A[-1] = A[-1][: n + 1]
    eta.append((nu[0] - sum(r[i] * eta[i] for i in range(n))) % P)
    c.append(y)

n = len(c)
res = {"file": sys.argv[1], "k": k, "stages": n, "fail": bool(fails)}
if not fails:
    for i in range(n):
        assert len(A[i]) == n and all(A[i][j] == 0 for j in range(i, n))
    cl = closure(A, c, eta, k)
    dims, adm = [], []
    for j in range(k + 1):
        B = cl[j]
        tops = [v[:n] for v in B]
        rt = rank(tops, n)
        dims.append(rt)
        adm.append(rt == len(B))
    dreal = [dims[j] - j - 1 for j in range(k + 1)]
    Aeta = [sum(A[i][l] * eta[l] for l in range(i)) % P for i in range(n)]
    Ceta = [(c[i] * eta[i]) % P for i in range(n)]
    res.update({"admissible_at_each_j": adm, "dimE": dims, "d_real": dreal, "d_play": d["d"],
                "agree": dreal == d["d"], "dimE_k_equals_stages": dims[k] == n, "A_eta_eq_C_eta": Aeta == Ceta,
                "eta_zero_entries": sum(1 for e in eta if e == 0),
                "repeated_nodes": n - len(set(c))})
print(json.dumps(res))
