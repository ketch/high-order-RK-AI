"""Independent exact check of the lifted systems of realization/game_search (checker A).

Input: the json files written by replay_q.py (entries of c, eta, A as strings: rationals, or "NF(poly in x)" for
elements of K = Q[x]/(g), g given in "field"). The check does not use nf.py or env_q.py: an element a of K is
replaced by the matrix of multiplication by a on the Q-basis 1, x, ..., x^(d-1) (regular representation), so
K^n becomes Q^(dn) and K-linear maps become Q-linear maps. The K-span of a set S of vectors is the Q-span of
{x^i s}; since A and C are K-linear, the Q-closure of {x^i (eta, 1)} under (A, J) and (C, t) is the K-closure,
and dim_K = dim_Q / d. Requires g irreducible over Q (checked here and in chk_cubic.py).
Checks: A strictly lower triangular, A eta = C eta, dim E_k = n, admissible at k (rank of pairs = rank of
columns), and that c_1 = 0. Exact arithmetic over Q (python-flint fmpq_mat).
usage: python chk_exact.py file.json [...]
"""
import sys
import json
import time
import sympy
from flint import fmpq, fmpq_mat, fmpq_poly

X = sympy.Symbol("x")
sys.set_int_max_str_digits(0)   # the rational-mode systems have entries with thousands of digits


def parse(s):
    """string -> list of d rationals (coefficients of 1, x, ..., x^(d-1)) as fmpq_poly"""
    s = s.strip()
    if not s.startswith("NF("):
        num, _, den = s.partition("/")          # a plain rational "a" or "a/b"
        return fmpq_poly([fmpq(int(num), int(den) if den else 1)])
    assert s.endswith(")")
    s = s[3:-1]
    e = sympy.sympify(s.replace("^", "**"), locals={"x": X})
    P = sympy.Poly(e, X, domain="QQ")
    co = P.all_coeffs()[::-1]
    return fmpq_poly([fmpq(int(sympy.Rational(c).p), int(sympy.Rational(c).q)) for c in co])


class Field:
    def __init__(self, gstr):
        if gstr in (None, "Q"):
            self.g = fmpq_poly([0, 1])
        else:
            self.g = parse("NF(" + gstr + ")")   # parse as a polynomial in x
            fac = self.g.factor()[1]
            assert len(fac) == 1 and fac[0][1] == 1 and fac[0][0].degree() == self.g.degree(), "g not irreducible"
        self.d = self.g.degree()

    def coords(self, a):
        r = a % self.g if a.degree() >= self.d else a
        return [r[i] for i in range(self.d)]

    def mulmat(self, a):
        """d x d rational matrix of multiplication by a (columns: images of 1, x, ..., x^(d-1))"""
        d = self.d
        cols = [self.coords(a * fmpq_poly([0] * i + [1])) for i in range(d)]
        return [[cols[j][i] for j in range(d)] for i in range(d)]


def rank(rows, ncols):
    if not rows:
        return 0
    return fmpq_mat(len(rows), ncols, [x for r in rows for x in r]).rank()


def rref(rows, ncols):
    R, r = fmpq_mat(len(rows), ncols, [x for r in rows for x in r]).rref()
    return [[R[i, j] for j in range(ncols)] for i in range(r)]


def check(path):
    t0 = time.time()
    D = json.load(open(path))
    k = D["k"]
    F = Field(D.get("field"))
    d = F.d
    c = [parse(s) for s in D["c"]]
    eta = [parse(s) for s in D["eta"]]
    A = [[parse(s) for s in r] for r in D["A"]]
    n, L = len(eta), k + 1
    assert D["stages"] == n and len(c) == n and len(A) == n and all(len(r) == n for r in A)
    assert all(A[i][j] == 0 for i in range(n) for j in range(i, n)), "A not strictly lower triangular"
    assert c[0] == 0 and eta[0] != 0
    # A eta = C eta in K
    g = F.g
    aeta = all((sum((A[i][j] * eta[j] for j in range(n)), fmpq_poly([0])) - c[i] * eta[i]) % g == 0 for i in range(n))
    MA = [[F.mulmat(A[i][j]) for j in range(n)] for i in range(n)]
    MC = [F.mulmat(ci) for ci in c]
    Z = fmpq(0)
    N = d * (n + L)

    def opA(v):
        out = [Z] * N
        for i in range(n):
            for j in range(i):
                M = MA[i][j]
                for a in range(d):
                    s = Z
                    for b in range(d):
                        if M[a][b] != 0 and v[d * j + b] != 0:
                            s += M[a][b] * v[d * j + b]
                    out[d * i + a] += s
        base = d * n
        for a in range(d):
            assert v[base + d * (L - 1) + a] == 0
        for i in range(L - 1):
            for a in range(d):
                out[base + d * (i + 1) + a] = v[base + d * i + a] / (i + 1)
        return out

    def opC(v):
        out = [Z] * N
        for i in range(n):
            M = MC[i]
            for a in range(d):
                out[d * i + a] = sum((M[a][b] * v[d * i + b] for b in range(d)), Z)
        base = d * n
        for i in range(L - 1):
            for a in range(d):
                out[base + d * (i + 1) + a] = v[base + d * i + a]
        return out

    V = []
    for j in range(d):
        xj = fmpq_poly([0] * j + [1])
        v = []
        for i in range(n):
            v += F.coords(eta[i] * xj)
        pol = [Z] * (d * L)
        pol[j] = fmpq(1)
        V.append(v + pol)
    for _ in range(k):
        V = rref(V + [opA(v) for v in V] + [opC(v) for v in V], N)
    rc = rank([v[:d * n] for v in V], d * n)
    rp = rank(V, N)
    assert rc % d == 0
    dimE = rc // d
    adm = (rp == rc)
    msg = (f"{path}: field degree {d} k {k} n {n} dimE_k {dimE} admissible {adm} Aeta=Ceta {aeta} "
           f"repeated nodes {n - len(set(str(x) for x in c))} zeros(eta) {sum(1 for e in eta if e == 0)} "
           f"time {time.time() - t0:.1f}s")
    assert dimE == n and adm and aeta, msg
    print(msg, flush=True)


if __name__ == "__main__":
    for f in sys.argv[1:]:
        check(f)
    print("ALL PASSED")
