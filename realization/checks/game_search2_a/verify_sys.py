"""Own verification of a system (A, C = diag(c), eta) at level k (checker A of game_search2).

Definitions (growth_measure/NOTES.md, Section 1, re-derived): words w in the letters (A, C) act on eta and the
same words in (J, t) on the polynomial 1 (J = integral from 0, t = multiplication by t). E_k = span of
x_w = w(A,C) eta over |w| <= k. The system is admissible at k if every linear relation among the x_w
(|w| <= k) also holds among the p_w = w(J,t) 1, i.e. the combined vectors (x_w, p_w) have the same rank as
the x_w.

verify_exact: exact over a number field F, with the help of a ring homomorphism to F_p:
 1. closure level by level: candidates at level j are (A x, J p), (C x, t p) for the basis words of level
    j-1; a candidate whose x-part is independent mod p of the current basis becomes a basis word;
 2. independence mod p implies independence over F (a nonzero minor mod p is nonzero over F), so
    dim E_k >= (number of basis words); we require it to be n;
 3. every other candidate (level j) is checked EXACTLY to lie in V_j = span of the combined vectors of the
    basis words of level <= j: alpha = B^-1 x exactly, alpha supported on levels <= j, p = sum alpha_i p_i.
    By induction on j every (x_w, p_w), |w| <= j, lies in V_j; so rank(combined) = n = rank(x): admissible.
"""
import time
from flint import fmpq
from fields import red


def Jp(p):
    """integral from 0 of a polynomial given by its coefficient list (length k+1, last coefficient must be 0)."""
    assert p[-1] == 0
    return [fmpq(0)] + [p[i] / (i + 1) for i in range(len(p) - 1)]


def tp(p):
    assert p[-1] == 0
    return [fmpq(0)] + list(p[:-1])


class ModEchelon:
    """incremental row echelon form modulo p (for independence tests)."""
    def __init__(self, p, ncols):
        self.p = p; self.rows = {}   # pivot col -> row (normalized pivot 1)
        self.ncols = ncols

    def reduce(self, v):
        p = self.p
        v = [x % p for x in v]
        for j in range(self.ncols):
            if v[j] and j in self.rows:
                f = v[j]; r = self.rows[j]
                v = [(a - f * b) % p for a, b in zip(v, r)]
        return v

    def add(self, v):
        v = self.reduce(v)
        piv = next((j for j in range(self.ncols) if v[j]), None)
        if piv is None:
            return False
        inv = pow(v[piv], -1, self.p)
        v = [x * inv % self.p for x in v]
        # keep the other rows reduced at this pivot (not needed for correctness of reduce, since reduce goes left to right)
        self.rows[piv] = v
        return True

    def rank(self): return len(self.rows)


def check_basic(A, c, eta):
    n = len(c)
    slt = all(A[i][j].iszero() for i in range(n) for j in range(i, n))
    Aeta = [sum((A[i][j] * eta[j] for j in range(i)), A[i][0] * 0) for i in range(n)]
    aeq = all((Aeta[i] - c[i] * eta[i]).iszero() for i in range(n))
    return slt, aeq


def matvec_lower(A, x):
    n = len(x)
    out = []
    for i in range(n):
        s = None
        for j in range(i):
            if not A[i][j].iszero() and not x[j].iszero():
                t = A[i][j] * x[j]
                s = t if s is None else s + t
        out.append(s if s is not None else x[0] * 0)
    return out


def verify_exact(A, c, eta, k, p, roots, log=print):
    t0 = time.time()
    n = len(c)
    slt, aeq = check_basic(A, c, eta)
    log(f"  strictly lower triangular: {slt}; A eta = C eta: {aeq}")
    Am = [[red(A[i][j], p, roots) for j in range(n)] for i in range(n)]
    ech = ModEchelon(p, n)
    one = [fmpq(1)] + [fmpq(0)] * k
    basis = []      # (level, word, x exact, poly)
    dep = []        # (level, word, x exact, poly)
    assert ech.add([red(x, p, roots) for x in eta])
    basis.append((0, "", list(eta), one))
    prev = [basis[0]]
    for j in range(1, k + 1):
        cur = []
        for (lev, w, x, pol) in prev:
            for letter in "AC":
                if letter == "A":
                    xn = matvec_lower(A, x); pn = Jp(pol)
                else:
                    xn = [ci * xi for ci, xi in zip(c, x)]; pn = tp(pol)
                item = (j, letter + w, xn, pn)
                if ech.add([red(v, p, roots) for v in xn]):
                    basis.append(item); cur.append(item)
                else:
                    dep.append(item)
        prev = cur
        log(f"  level {j}: basis words so far {len(basis)}, new {len(cur)} ({time.time()-t0:.1f}s)")
    nb = len(basis)
    log(f"  basis words (independent mod p, hence over the field): {nb}; stages {n}; dependent candidates: {len(dep)}")
    if nb != n:
        log("  FAIL: rank modulo p below n (inconclusive)")
        return dict(n=n, dimE_lower=nb, slt=slt, aeq=aeq, ok=False)
    # exact solve B alpha = X_dep (Gauss-Jordan on the augmented matrix)
    m = len(dep)
    M = [[basis[col][2][i] for col in range(n)] + [dep[col][2][i] for col in range(m)] for i in range(n)]
    zero = eta[0] * 0
    for col in range(n):
        piv = next((r for r in range(col, n) if not M[r][col].iszero()), None)
        assert piv is not None, "B singular over the field although independent mod p (impossible)"
        M[col], M[piv] = M[piv], M[col]
        iv = M[col][col].inv()
        M[col] = [x * iv if not x.iszero() else x for x in M[col]]
        for r in range(n):
            if r != col and not M[r][col].iszero():
                f = M[r][col]
                M[r] = [a - f * b if not b.iszero() else a for a, b in zip(M[r], M[col])]
        if col % 5 == 0:
            log(f"    elimination column {col} ({time.time()-t0:.1f}s)")
    ok_support = True; ok_poly = True
    for d in range(m):
        lev = dep[d][0]
        alpha = [M[i][n + d] for i in range(n)]
        for i in range(n):
            if basis[i][0] > lev and not alpha[i].iszero():
                ok_support = False
        for deg in range(k + 1):
            s = zero
            for i in range(n):
                if basis[i][3][deg] != 0 and not alpha[i].iszero():
                    s = s + alpha[i] * basis[i][3][deg]
            if not (s - dep[d][3][deg]).iszero():
                ok_poly = False
    # control: B * alpha = x for the dependent candidates (exact), checks the elimination itself
    ok_back = True
    for d in range(m):
        alpha = [M[i][n + d] for i in range(n)]
        for r in range(n):
            s = zero
            for i in range(n):
                if not alpha[i].iszero() and not basis[i][2][r].iszero():
                    s = s + basis[i][2][r] * alpha[i]
            if not (s - dep[d][2][r]).iszero():
                ok_back = False
    ok = slt and aeq and ok_support and ok_poly and ok_back
    log(f"  exact: dependencies within their level: {ok_support}; polynomial parts follow: {ok_poly}; "
        f"B alpha = x re-multiplied: {ok_back}; time {time.time()-t0:.1f}s")
    log(f"  RESULT: dim E_{k} = {n} = stages, admissible at {k}: {ok_support and ok_poly and ok_back}, A eta = C eta: {aeq}")
    return dict(n=n, dimE=n, slt=slt, aeq=aeq, admissible=ok_support and ok_poly and ok_back, ok=ok,
                levels=[b[0] for b in basis])


# ---------- purely modular check (for [M] systems) ----------

def verify_mod(A, c, eta, k, p, log=print):
    """dim E_k, rank of combined vectors, admissibility at k, A eta = C eta, all modulo p."""
    n = len(c)
    A = [[x % p for x in r] for r in A]; c = [x % p for x in c]; eta = [x % p for x in eta]
    slt = all(A[i][j] == 0 for i in range(n) for j in range(i, n))
    aeq = all((sum(A[i][j] * eta[j] for j in range(n)) - c[i] * eta[i]) % p == 0 for i in range(n))
    # polynomial coefficients mod p (need p > k)
    invs = [0] + [pow(i, -1, p) for i in range(1, k + 2)]
    ex = ModEchelon(p, n)
    ec = ModEchelon(p, n + k + 1)
    one = [1] + [0] * k
    ex.add(eta); ec.add(eta + one)
    prev = [(eta, one)]
    dims = [ex.rank()]; us = [ec.rank() - ex.rank()]
    for j in range(1, k + 1):
        cur = []
        for x, pol in prev:
            xa = [sum(A[i][l] * x[l] for l in range(i)) % p for i in range(n)]
            pa = [0] + [pol[i] * invs[i + 1] % p for i in range(k)]
            assert pol[k] == 0
            xc = [ci * xi % p for ci, xi in zip(c, x)]
            pc = [0] + pol[:k]
            for xn, pn in ((xa, pa), (xc, pc)):
                a1 = ec.add(xn + pn)
                a2 = ex.add(xn)
                if a1:
                    cur.append((xn, pn))   # combined vector new: needed to generate the next level
        prev = cur
        dims.append(ex.rank()); us.append(ec.rank() - ex.rank())
    log(f"  mod {p}: strictly lower triangular {slt}; A eta = C eta {aeq}; dim E_j = {dims}; "
        f"u_j = rank(comb) - dim E_j = {us}")
    return dict(slt=slt, aeq=aeq, dimE=dims, u=us, admissible=(us[-1] == 0), n=n)
