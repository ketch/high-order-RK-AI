"""Small exact polynomial toolkit for p2e certificates (pure Python integers).

Polynomials in ZZ[nu][x] are dicts {(i, j): c} meaning sum c * nu^i * x^j. Univariate polys mod p are
lists (low degree first). Bezout cofactors are computed by evaluation at nu = nu0 mod primes,
Sylvester-adjugate normalization, interpolation in nu and CRT, and then checked exactly.
"""
import random
from functools import reduce
from math import gcd

# ---------------- bivariate dict polynomials over ZZ ----------------

def from_sympy(expr, nu, x):
    import sympy as sp
    P = sp.Poly(sp.expand(expr), nu, x)
    return {k: int(v) for k, v in P.terms()}


def to_sympy(D, nu, x):
    import sympy as sp
    return sp.Add(*[c*nu**i*x**j for (i, j), c in D.items()])


def padd(A, B, s=1):
    C = dict(A)
    for k, v in B.items():
        C[k] = C.get(k, 0) + s*v
        if C[k] == 0:
            del C[k]
    return C


def pmul(A, B):
    C = {}
    for (i1, j1), a in A.items():
        for (i2, j2), b in B.items():
            k = (i1+i2, j1+j2)
            C[k] = C.get(k, 0) + a*b
    return {k: v for k, v in C.items() if v}


def degx(A):
    return max((j for (_, j) in A), default=-1)


def degnu(A):
    return max((i for (i, _) in A), default=-1)


def xcoeffs(A):
    """list over j of univariate nu-polys (dict i->c)."""
    d = degx(A)
    L = [dict() for _ in range(d+1)]
    for (i, j), c in A.items():
        L[j][i] = c
    return L


def stats(A):
    return dict(terms=len(A), maxbits=max((abs(c).bit_length() for c in A.values()), default=0),
                deg_nu=degnu(A), deg_x=degx(A), totalbits=sum(abs(c).bit_length() for c in A.values()))

# ---------------- modular univariate ----------------

def ev_nu(A, nu0, p):
    """A(nu0, x) mod p as list in x."""
    d = degx(A)
    L = [0]*(d+1)
    pw = {}
    for (i, j), c in A.items():
        if i not in pw:
            pw[i] = pow(nu0, i, p)
        L[j] = (L[j] + c*pw[i]) % p
    return L


def sylvester_det_and_adj(a, b, p):
    """a, b: coefficient lists (low first) of formal degrees m, n (lc nonzero mod p).
    Returns (det, u, v) with u*a + v*b = det, deg u < n, deg v < m, from the Sylvester matrix
    (adjugate column), computed mod p by solving S^T w = det * e0."""
    m, n = len(a)-1, len(b)-1
    N = m + n
    # unknown u (n coeffs), v (m coeffs): u*a + v*b = r (constant). Build linear system over x^0..x^{N-1}
    M = [[0]*(N) for _ in range(N)]  # rows: power x^k; cols: unknowns
    for c in range(n):
        for i, ai in enumerate(a):
            M[c+i][c] = ai % p
    for c in range(m):
        for i, bi in enumerate(b):
            M[c+i][n+c] = bi % p
    # det of M and solve M w = e0 * det  (=> w = adj(M) e0)
    A = [row[:] + [1 if r == 0 else 0] for r, row in enumerate(M)]
    det = 1
    for col in range(N):
        piv = next((r for r in range(col, N) if A[r][col] % p), None)
        if piv is None:
            return 0, None, None
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        det = det * A[col][col] % p
        inv = pow(A[col][col], p-2, p)
        for r in range(N):
            if r != col and A[r][col]:
                f = A[r][col]*inv % p
                A[r] = [(x - f*y) % p for x, y in zip(A[r], A[col])]
    w = [A[r][N]*pow(A[r][r], p-2, p) % p for r in range(N)]
    w = [wi*det % p for wi in w]
    return det % p, w[:n], w[n:]


def interp_mod(xs, ys, p):
    """Newton interpolation mod p -> coefficient list (low first)."""
    n = len(xs)
    c = list(ys)
    for j in range(1, n):
        for i in range(n-1, j-1, -1):
            c[i] = (c[i]-c[i-1]) * pow((xs[i]-xs[i-j]) % p, p-2, p) % p
    # convert Newton form to monomial
    poly = [0]
    for i in range(n-1, -1, -1):
        # poly = poly*(x - xs[i]) + c[i]
        new = [0]*(len(poly)+1)
        for k, a in enumerate(poly):
            new[k+1] = (new[k+1] + a) % p
            new[k] = (new[k] - a*xs[i]) % p
        new[0] = (new[0] + c[i]) % p
        poly = new
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def crt_pair(r1, m1, r2, m2):
    inv = pow(m1, -1, m2)
    t = ((r2 - r1) * inv) % m2
    return r1 + m1*t, m1*m2


def sym(r, m):
    return r - m if r > m//2 else r


def next_primes(start, k):
    from sympy import nextprime
    out, p = [], start
    for _ in range(k):
        p = nextprime(p)
        out.append(p)
    return out


def bezout_adjugate(A, B, nu_deg_bound, verbose=True):
    """Sylvester-adjugate cofactors U, V in ZZ[nu][x] and R in ZZ[nu] with U A + V B = R,
    deg_x U < deg_x B, deg_x V < deg_x A. Computed modularly (interpolation in nu, CRT), verified exactly."""
    m, n = degx(A), degx(B)
    npts = nu_deg_bound + 1
    primes = next_primes(2**61, 400)
    acc = None
    mod = 1
    stable = 0
    for pi, p in enumerate(primes):
        xs, Us, Vs, Rs = [], [], [], []
        nu0 = 0
        while len(xs) < npts:
            nu0 += 1
            if nu0 > 4*npts + 50:
                raise ZeroDivisionError("Sylvester matrix singular at almost all points: resultant identically zero?")
            a = ev_nu(A, nu0, p); b = ev_nu(B, nu0, p)
            if a[-1] == 0 or b[-1] == 0 or len(a)-1 != m or len(b)-1 != n:
                continue
            det, u, v = sylvester_det_and_adj(a, b, p)
            if u is None:
                # singular: det = 0, adjugate still defined but skip the point
                continue
            xs.append(nu0); Us.append(u); Vs.append(v); Rs.append(det)
        Ui = [interp_mod(xs, [U[k] for U in Us], p) for k in range(n)]
        Vi = [interp_mod(xs, [V[k] for V in Vs], p) for k in range(m)]
        Ri = interp_mod(xs, Rs, p)
        flat = [Ui, Vi, [Ri]]
        if acc is None:
            acc = flat
            mod = p
            continue
        changed = False
        def merge(old, new):
            nonlocal changed
            L = max(len(old), len(new))
            old = old + [0]*(L-len(old)); new = new + [0]*(L-len(new))
            out = []
            for o, nw in zip(old, new):
                r, _ = crt_pair(o % mod, mod, nw, p)
                if sym(r, mod*p) != sym(o % mod, mod):
                    changed = True
                out.append(r)
            return out
        acc = [[merge(o, nw) for o, nw in zip(accg, newg)] for accg, newg in zip(acc, flat)]
        mod *= p
        stable = 0 if changed else stable + 1
        if stable >= 2:
            break
    if verbose:
        print(f"    bezout_adjugate: {pi+1} primes, {npts} points", flush=True)
    Ui, Vi, (Ri,) = acc
    U = {(i, k): sym(c % mod, mod) for k, col in enumerate(Ui) for i, c in enumerate(col) if sym(c % mod, mod)}
    V = {(i, k): sym(c % mod, mod) for k, col in enumerate(Vi) for i, c in enumerate(col) if sym(c % mod, mod)}
    R = {(i, 0): sym(c % mod, mod) for i, c in enumerate(Ri) if sym(c % mod, mod)}
    lhs = padd(pmul(U, A), pmul(V, B))
    assert lhs == R, "Bezout identity check failed"
    return U, V, R


def content_nu(U, V, R):
    """gcd in ZZ[nu] of all nu-coefficient polynomials of U, V and R (sympy)."""
    import sympy as sp
    nu = sp.Symbol("nu")
    polys = []
    for D in (U, V, R):
        for col in xcoeffs(D):
            if col:
                polys.append(sp.Poly({(i,): c for i, c in col.items()}, nu))
    g = reduce(lambda a, b: sp.gcd(a, b), polys)
    return g


def divide_nu(D, g):
    """Exact division of every x-coefficient of D by g (sympy Poly in nu)."""
    import sympy as sp
    nu = g.gens[0]
    out = {}
    for j, col in enumerate(xcoeffs(D)):
        if not col:
            continue
        P = sp.Poly({(i,): c for i, c in col.items()}, nu)
        q, r = sp.div(P, g)
        assert r.is_zero
        for (i,), c in q.terms():
            out[(i, j)] = int(c)
    return out
